"""Generate and independently validate the accepted fine-mesh DC sweep bundle."""

from __future__ import annotations

import argparse
import copy
import hashlib
import math
import os
import platform
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator
from referencing import Registry, Resource

from .benchmark import load_benchmark
from .dc_study import (
    _bias_key,
    _edge_probe,
    _effective_benchmark,
    _node_probe,
    _relative_difference,
    _rms,
    load_study_spec,
)
from .devsim_adapter import run_devsim
from .io import load_json, sha256_bytes, sha256_json, write_json
from .validation import EXPECTED_FIELDS

ROOT = Path(__file__).resolve().parents[2]
SPEC_SCHEMA = ROOT / "schemas" / "dc-sweep-spec.schema.json"
BUNDLE_SCHEMA = ROOT / "schemas" / "dc-sweep-field-bundle.schema.json"
BASE_BUNDLE_SCHEMA = ROOT / "schemas" / "field-bundle.schema.json"
REPORT_SCHEMA = ROOT / "schemas" / "validation-report.schema.json"


class SweepContractError(RuntimeError):
    """Raised when source artifacts or execution violate the sweep contract."""


class SweepValidationFailure(RuntimeError):
    """Raised when a sweep field bundle fails a named acceptance gate."""


def _bundle_schema_validator() -> Draft202012Validator:
    base_schema = load_json(BASE_BUNDLE_SCHEMA)
    registry = Registry().with_resource(
        base_schema["$id"], Resource.from_contents(base_schema)
    )
    return Draft202012Validator(load_json(BUNDLE_SCHEMA), registry=registry)


def load_sweep_spec(path: Path) -> tuple[dict[str, Any], str]:
    """Load the sweep spec and verify every content-addressed source."""
    spec = load_json(path)
    Draft202012Validator(load_json(SPEC_SCHEMA)).validate(spec)
    base_path = ROOT / spec["base_benchmark"]["path"]
    base, base_sha256 = load_benchmark(base_path)
    if base["id"] != spec["base_benchmark"]["id"]:
        raise SweepContractError("base-benchmark-identity")
    if base_sha256 != spec["base_benchmark"]["sha256"]:
        raise SweepContractError("base-benchmark-hash")

    study_source = spec["accepted_study"]
    study_path = ROOT / study_source["path"]
    study, study_sha256 = load_study_spec(study_path)
    if study["id"] != study_source["id"] or study_sha256 != study_source["sha256"]:
        raise SweepContractError("accepted-study-identity-or-hash")
    result_path = ROOT / study_source["result_path"]
    report_path = ROOT / study_source["report_path"]
    study_result = load_json(result_path)
    study_report = load_json(report_path)
    if sha256_json(study_result) != study_source["result_sha256"]:
        raise SweepContractError("accepted-study-result-hash")
    if sha256_bytes(report_path.read_bytes()) != study_source["report_sha256"]:
        raise SweepContractError("accepted-study-report-hash")
    if study_result["validation"]["status"] != "accepted":
        raise SweepContractError("accepted-study-result-status")
    if study_report["status"] != "accepted" or any(
        not gate["passed"] for gate in study_report["gates"]
    ):
        raise SweepContractError("accepted-study-report-status")
    if study_result["validation"]["report_sha256"] != study_source["report_sha256"]:
        raise SweepContractError("accepted-study-report-link")
    _validate_spec_semantics(spec, base, study, study_result)
    return spec, sha256_json(spec)


def _validate_spec_semantics(
    spec: dict[str, Any],
    base: dict[str, Any],
    study: dict[str, Any],
    study_result: dict[str, Any],
) -> None:
    states = spec["states"]
    biases = [state["anode_bias_v"] - state["cathode_bias_v"] for state in states]
    if biases != study["bias_sweep"]["accepted_biases_v"]:
        raise SweepContractError("sweep-state-biases-differ-from-study")
    if len({state["id"] for state in states}) != len(states):
        raise SweepContractError("sweep-state-identities-not-unique")
    if states[5]["id"] != "equilibrium" or biases[5] != 0.0:
        raise SweepContractError("equilibrium-state-contract")
    diagnostic_biases = {
        bias
        for path in study["bias_sweep"]["diagnostic_paths"]
        for bias in path["report_biases_v"]
    }
    if diagnostic_biases & set(biases):
        raise SweepContractError("diagnostic-bias-entered-accepted-sweep")

    fine_spec = next(
        level
        for level in study["mesh_refinement"]["levels"]
        if level["id"] == spec["mesh"]["study_level"]
    )
    fine_result = next(
        run
        for run in study_result["mesh_runs"]
        if run["id"] == spec["mesh"]["study_level"]
    )
    if spec["mesh"]["contact_spacing_m"] != fine_spec["contact_spacing_m"]:
        raise SweepContractError("fine-contact-spacing")
    if spec["mesh"]["junction_spacing_m"] != fine_spec["junction_spacing_m"]:
        raise SweepContractError("fine-junction-spacing")
    if spec["mesh"]["expected_node_count"] != fine_result["node_count"]:
        raise SweepContractError("fine-node-count")
    if spec["mesh"]["expected_mesh_sha256"] != fine_result["mesh_sha256"]:
        raise SweepContractError("fine-mesh-hash")
    if spec["solver"]["required_version"] != base["solver"]["required_version"]:
        raise SweepContractError("solver-version-contract")


def _solver_input(spec_path: Path, spec: dict[str, Any]) -> dict[str, Any]:
    return {
        "schema_version": "dc-sweep-solver-input/v0",
        "spec_path": str(spec_path.resolve().relative_to(ROOT)),
        "thread_count": spec["execution"]["thread_count"],
        "process_timeout_s": spec["execution"]["solver_process_timeout_s"],
    }


def _source_effective_benchmark(
    spec: dict[str, Any], study: dict[str, Any], base: dict[str, Any]
) -> dict[str, Any]:
    baseline = study["nonlinear_tolerance_refinement"]["levels"][0]
    solver_input = {
        "mesh": {
            "contact_spacing_m": spec["mesh"]["contact_spacing_m"],
            "junction_spacing_m": spec["mesh"]["junction_spacing_m"],
        },
        "nonlinear_tolerance": {
            "absolute_error": baseline["absolute_error"],
            "relative_error": baseline["relative_error"],
            "maximum_iterations": baseline["maximum_iterations"],
        },
        "solve_order_v": study["bias_sweep"]["accepted_solve_order_v"],
        "cathode_bias_v": study["bias_sweep"]["cathode_bias_v"],
    }
    return _effective_benchmark(base, solver_input)


def _worker(spec_path: Path, raw_source_path: Path, log_path: Path) -> None:
    spec, _ = load_sweep_spec(spec_path)
    study, _ = load_study_spec(ROOT / spec["accepted_study"]["path"])
    base, _ = load_benchmark(ROOT / spec["base_benchmark"]["path"])
    effective = _source_effective_benchmark(spec, study, base)
    source = run_devsim(effective, sha256_json(effective), log_path)
    write_json(raw_source_path, source)


def _select_source_states(source: dict[str, Any]) -> dict[str, dict[str, Any]]:
    selected: dict[str, dict[str, Any]] = {}
    for state in source["states"]:
        selected[_bias_key(state["bias"]["anode_minus_cathode_v"])] = state
    return selected


def _package_pending_bundle(
    source: dict[str, Any],
    source_sha256: str,
    spec: dict[str, Any],
    spec_sha256: str,
) -> dict[str, Any]:
    selected = _select_source_states(source)
    states = []
    for state_spec in spec["states"]:
        bias = state_spec["anode_bias_v"] - state_spec["cathode_bias_v"]
        state = copy.deepcopy(selected[_bias_key(bias)])
        state["id"] = state_spec["id"]
        states.append(state)
    bundle = copy.deepcopy(source)
    bundle["$schema"] = "../../schemas/dc-sweep-field-bundle.schema.json"
    bundle["schema_version"] = "field-bundle-sweep/v0"
    bundle["benchmark"] = {
        "id": spec["id"],
        "schema_version": spec["schema_version"],
        "sha256": spec_sha256,
    }
    bundle["provenance"]["canonical_command"] = spec["execution"]["canonical_command"]
    bundle["provenance"]["accepted_study"] = {
        "id": spec["accepted_study"]["id"],
        "sha256": spec["accepted_study"]["sha256"],
        "result_sha256": spec["accepted_study"]["result_sha256"],
        "report_sha256": spec["accepted_study"]["report_sha256"],
        "mesh_level": spec["mesh"]["study_level"],
        "mesh_sha256": spec["mesh"]["expected_mesh_sha256"],
    }
    bundle["provenance"]["source_solver_output_sha256"] = source_sha256
    bundle["model"]["validity_envelope"] = {
        "allowed_state_ids": [state["id"] for state in spec["states"]],
        "allowed_anode_minus_cathode_v": [
            spec["states"][0]["anode_bias_v"],
            spec["states"][-1]["anode_bias_v"],
        ],
        "dimension": "one-dimensional",
        "claim": spec["validity_claim"],
    }
    bundle["states"] = states
    bundle["validation"] = {
        "status": "pending",
        "report_sha256": None,
        "gates": [],
        "warnings": [],
    }
    bundle["display"] = {
        "geometry": spec["display"]["geometry"],
        "label": spec["display"]["label"],
        "default_state": spec["display"]["default_state"],
        "default_field": spec["display"]["default_field"],
        "extrusion_size_m": source["display"]["extrusion_size_m"],
    }
    bundle["hashes"] = {
        "mesh_sha256": sha256_json(bundle["mesh"]),
        "state_data_sha256": sha256_json(states),
    }
    _bundle_schema_validator().validate(bundle)
    return bundle


def _gate(gate_id: str, observed: float, threshold: float, unit: str) -> dict[str, Any]:
    return {
        "id": gate_id,
        "passed": bool(observed <= threshold),
        "observed": float(observed),
        "threshold": float(threshold),
        "comparison": "<=",
        "unit": unit,
    }


def _state_by_bias(bundle: dict[str, Any], bias: float) -> dict[str, Any]:
    matches = [
        state
        for state in bundle["states"]
        if _bias_key(state["bias"]["anode_minus_cathode_v"]) == _bias_key(bias)
    ]
    if len(matches) != 1:
        raise SweepValidationFailure(f"state-contract:{bias:+.1f}V")
    return matches[0]


def _study_state_by_bias(run: dict[str, Any], bias: float) -> dict[str, Any]:
    matches = [
        state
        for state in run["states"]
        if _bias_key(state["bias_v"]) == _bias_key(bias)
    ]
    if len(matches) != 1:
        raise SweepValidationFailure(f"study-state-contract:{bias:+.1f}V")
    return matches[0]


def _field_structure(bundle: dict[str, Any], state: dict[str, Any]) -> None:
    node_count = len(bundle["mesh"]["nodes"])
    edge_count = len(bundle["mesh"]["elements"])
    for field_name, (association, unit) in EXPECTED_FIELDS.items():
        if field_name not in state["fields"]:
            raise SweepValidationFailure(f"field-presence:{state['id']}:{field_name}")
        field = state["fields"][field_name]
        if field["association"] != association or field["unit"] != unit:
            raise SweepValidationFailure(f"field-contract:{state['id']}:{field_name}")
        expected_count = node_count if association == "node" else edge_count
        if len(field["values"]) != expected_count:
            raise SweepValidationFailure(f"field-length:{state['id']}:{field_name}")
        if not all(math.isfinite(value) for value in field["values"]):
            raise SweepValidationFailure(f"finite-fields:{state['id']}:{field_name}")
        if field["min"] != min(field["values"]) or field["max"] != max(field["values"]):
            raise SweepValidationFailure(f"field-extrema:{state['id']}:{field_name}")


def _low_injection_ratio(
    bundle: dict[str, Any],
    state: dict[str, Any],
    equilibrium: dict[str, Any],
    study: dict[str, Any],
    base: dict[str, Any],
) -> float:
    positions = study["observable_definitions"]["low_injection_bulk_probes_m"]
    n_excess = max(
        _node_probe(
            bundle["mesh"],
            state["fields"]["electron_density"]["values"],
            positions["p_region_electron_density"],
        )
        - _node_probe(
            bundle["mesh"],
            equilibrium["fields"]["electron_density"]["values"],
            positions["p_region_electron_density"],
        ),
        0.0,
    )
    p_excess = max(
        _node_probe(
            bundle["mesh"],
            state["fields"]["hole_density"]["values"],
            positions["n_region_hole_density"],
        )
        - _node_probe(
            bundle["mesh"],
            equilibrium["fields"]["hole_density"]["values"],
            positions["n_region_hole_density"],
        ),
        0.0,
    )
    return max(
        n_excess / base["doping"]["acceptor_density_per_m3"],
        p_excess / base["doping"]["donor_density_per_m3"],
    )


def validate_sweep_bundle(
    bundle: dict[str, Any], spec: dict[str, Any]
) -> dict[str, Any]:
    """Recompute sweep physics and accepted-study reproduction gates."""
    _bundle_schema_validator().validate(bundle)
    spec_sha256 = sha256_json(spec)
    if bundle["benchmark"] != {
        "id": spec["id"],
        "schema_version": spec["schema_version"],
        "sha256": spec_sha256,
    }:
        raise SweepValidationFailure("sweep-spec-identity-or-hash")
    if bundle["hashes"]["mesh_sha256"] != sha256_json(bundle["mesh"]):
        raise SweepValidationFailure("mesh-hash")
    if bundle["hashes"]["state_data_sha256"] != sha256_json(bundle["states"]):
        raise SweepValidationFailure("state-hash")

    study, _ = load_study_spec(ROOT / spec["accepted_study"]["path"])
    study_result = load_json(ROOT / spec["accepted_study"]["result_path"])
    base, _ = load_benchmark(ROOT / spec["base_benchmark"]["path"])
    study_fine = next(run for run in study_result["mesh_runs"] if run["id"] == "fine")
    mesh_x = [node[0] for node in bundle["mesh"]["nodes"]]
    if mesh_x != study_fine["edge_partition_x_m"]:
        raise SweepValidationFailure("accepted-study-mesh-partition")
    if len(mesh_x) != spec["mesh"]["expected_node_count"]:
        raise SweepValidationFailure("accepted-study-mesh-node-count")
    if bundle["hashes"]["mesh_sha256"] != spec["mesh"]["expected_mesh_sha256"]:
        raise SweepValidationFailure("accepted-study-mesh-hash")

    expected_states = spec["states"]
    observed_contract = [
        (
            state["id"],
            state["bias"]["anode_v"],
            state["bias"]["cathode_v"],
            state["bias"]["anode_minus_cathode_v"],
        )
        for state in bundle["states"]
    ]
    expected_contract = [
        (
            state["id"],
            state["anode_bias_v"],
            state["cathode_bias_v"],
            state["anode_bias_v"] - state["cathode_bias_v"],
        )
        for state in expected_states
    ]
    if observed_contract != expected_contract:
        raise SweepValidationFailure("state-contract")
    if bundle["display"]["default_state"] != spec["display"]["default_state"]:
        raise SweepValidationFailure("display-default-state")
    provenance_study = bundle["provenance"]["accepted_study"]
    for name in ("id", "sha256", "result_sha256", "report_sha256"):
        if provenance_study[name] != spec["accepted_study"][name]:
            raise SweepValidationFailure(f"accepted-study-provenance:{name}")
    if provenance_study["mesh_sha256"] != spec["mesh"]["expected_mesh_sha256"]:
        raise SweepValidationFailure("accepted-study-provenance:mesh")

    thresholds = spec["reproduction_acceptance"]
    study_definitions = study["observable_definitions"]
    current_floor = study_definitions["current_relative_difference"]["floor_a_per_m2"]
    carrier_floor = study_definitions["carrier_log_difference"]["positive_floor_per_m3"]
    field_floor = 1e-30
    equilibrium = _state_by_bias(bundle, 0.0)
    gates: list[dict[str, Any]] = []
    for state_spec, state in zip(expected_states, bundle["states"], strict=True):
        _field_structure(bundle, state)
        bias = state_spec["anode_bias_v"] - state_spec["cathode_bias_v"]
        label = f"{state['id']}:{bias:+.1f}V"
        gates.append(
            _gate(
                f"solver-converged:{label}",
                0.0 if state["solver"]["converged"] else 1.0,
                0.0,
                "boolean-failure-count",
            )
        )
        gates.append(
            _gate(
                f"solver-final-relative-error:{label}",
                abs(state["solver"]["final_relative_error"]),
                thresholds["solver_final_relative_error"],
                "dimensionless",
            )
        )
        n = state["fields"]["electron_density"]["values"]
        p = state["fields"]["hole_density"]["values"]
        minimum_carrier = min(min(n), min(p))
        gates.append(
            {
                "id": f"positive-carriers:{label}",
                "passed": bool(
                    minimum_carrier > thresholds["positive_carrier_minimum_per_m3"]
                ),
                "observed": float(minimum_carrier),
                "threshold": thresholds["positive_carrier_minimum_per_m3"],
                "comparison": ">=",
                "unit": "m^-3",
            }
        )
        low_injection = _low_injection_ratio(bundle, state, equilibrium, study, base)
        gates.append(
            _gate(
                f"low-injection:{label}",
                low_injection,
                thresholds["low_injection_ratio"],
                "minority-excess/dopant-density",
            )
        )

        current = state["fields"]["total_current_density"]["values"]
        current_max_abs = max(abs(value) for value in current)
        if bias == 0.0:
            gates.append(
                _gate(
                    f"equilibrium-zero-current:{label}",
                    current_max_abs,
                    thresholds["equilibrium_current_density_abs_a_per_m2"],
                    "A/m^2",
                )
            )
        else:
            anode = state["terminals"]["anode"]["total_current_density_a_per_m2"]
            cathode = state["terminals"]["cathode"]["total_current_density_a_per_m2"]
            terminal_balance = abs(anode + cathode) / max(
                abs(anode), abs(cathode), current_floor
            )
            gates.append(
                _gate(
                    f"terminal-balance:{label}",
                    terminal_balance,
                    thresholds["terminal_balance_relative_error"],
                    "relative",
                )
            )
            uniformity = (max(current) - min(current)) / max(
                current_max_abs, current_floor
            )
            gates.append(
                _gate(
                    f"current-uniformity:{label}",
                    uniformity,
                    thresholds["current_uniformity_relative_error"],
                    "relative",
                )
            )

        study_state = _study_state_by_bias(study_fine, bias)
        through_current = 0.5 * (
            state["terminals"]["anode"]["total_current_density_a_per_m2"]
            - state["terminals"]["cathode"]["total_current_density_a_per_m2"]
        )
        if bias == 0.0:
            gates.append(
                _gate(
                    f"study-current-reproduction:{label}",
                    abs(
                        through_current
                        - study_state["through_current_density_a_per_m2"]
                    ),
                    thresholds["study_equilibrium_current_abs_error_a_per_m2"],
                    "A/m^2",
                )
            )
        else:
            gates.append(
                _gate(
                    f"study-current-reproduction:{label}",
                    _relative_difference(
                        through_current,
                        study_state["through_current_density_a_per_m2"],
                        current_floor,
                    ),
                    thresholds["study_current_relative_error"],
                    "relative",
                )
            )

        positions = study_state["probes"]["positions_m"]
        potential = [
            _node_probe(bundle["mesh"], state["fields"]["potential"]["values"], x)
            for x in positions
        ]
        electron = [_node_probe(bundle["mesh"], n, x) for x in positions]
        hole = [_node_probe(bundle["mesh"], p, x) for x in positions]
        electric_field = [
            _edge_probe(
                bundle["mesh"],
                state["fields"]["electric_field"]["values"],
                x,
            )
            for x in positions
        ]
        potential_error = max(
            abs(a - b)
            for a, b in zip(
                potential, study_state["probes"]["potential_v"], strict=True
            )
        )
        carrier_error = max(
            max(
                abs(
                    math.log10(max(a, carrier_floor))
                    - math.log10(max(b, carrier_floor))
                )
                for a, b in zip(
                    electron,
                    study_state["probes"]["electron_density_per_m3"],
                    strict=True,
                )
            ),
            max(
                abs(
                    math.log10(max(a, carrier_floor))
                    - math.log10(max(b, carrier_floor))
                )
                for a, b in zip(
                    hole,
                    study_state["probes"]["hole_density_per_m3"],
                    strict=True,
                )
            ),
        )
        study_electric_field = study_state["probes"]["electric_field_v_per_m"]
        field_difference = [
            a - b for a, b in zip(electric_field, study_electric_field, strict=True)
        ]
        field_error = _rms(field_difference) / max(
            _rms(electric_field), _rms(study_electric_field), field_floor
        )
        gates.extend(
            [
                _gate(
                    f"study-potential-reproduction:{label}",
                    potential_error,
                    thresholds["study_potential_probe_max_abs_error_v"],
                    "V",
                ),
                _gate(
                    f"study-carrier-reproduction:{label}",
                    carrier_error,
                    thresholds["study_carrier_probe_max_abs_error_decades"],
                    "decades",
                ),
                _gate(
                    f"study-electric-field-reproduction:{label}",
                    field_error,
                    thresholds["study_electric_field_probe_relative_rms_error"],
                    "relative-rms",
                ),
            ]
        )

    failures = [gate["id"] for gate in gates if not gate["passed"]]
    if failures:
        raise SweepValidationFailure("; ".join(failures))
    report = {
        "$schema": "../../schemas/validation-report.schema.json",
        "schema_version": "validation-report/v0",
        "benchmark_id": spec["id"],
        "input_bundle_sha256": sha256_json(bundle),
        "status": "accepted",
        "gates": gates,
        "warnings": [
            "This bundle reproduces the accepted local DEVSIM study; "
            "independent-solver evidence is recorded separately."
        ],
    }
    Draft202012Validator(load_json(REPORT_SCHEMA)).validate(report)
    return report


def _run_source_solver(
    spec_path: Path,
    spec: dict[str, Any],
    output_dir: Path,
    raw_source_path: Path,
    log_path: Path,
) -> None:
    command = [
        sys.executable,
        "-m",
        "physics_visualisations.dc_sweep",
        "_solve",
        "--spec",
        str(spec_path),
        "--raw-source",
        str(raw_source_path),
        "--log",
        str(log_path),
    ]
    environment = os.environ.copy()
    for name in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
    ):
        environment[name] = "1"
    try:
        completed = subprocess.run(
            command,
            cwd=ROOT,
            env=environment,
            check=False,
            capture_output=True,
            text=True,
            timeout=spec["execution"]["solver_process_timeout_s"],
        )
    except subprocess.TimeoutExpired as error:
        raise SweepContractError(
            f"solver-timeout:{spec['execution']['solver_process_timeout_s']}s:"
            f"{log_path}"
        ) from error
    if completed.returncode != 0:
        raise SweepContractError(
            f"solver-failed:exit={completed.returncode}:log={log_path}:"
            f"stderr={completed.stderr[-1000:]}"
        )
    if not raw_source_path.exists():
        raise SweepContractError("solver-output-missing")


def generate_sweep(spec_path: Path, output_dir: Path, fixture: Path | None) -> None:
    """Generate, validate, and package the immutable sweep field bundle."""
    spec, spec_sha256 = load_sweep_spec(spec_path)
    output_dir.mkdir(parents=True, exist_ok=True)
    solver_input_path = output_dir / "solver-input.json"
    log_path = output_dir / "solver.log"
    raw_path = output_dir / "raw-field-bundle.json"
    report_path = output_dir / "validation-report.json"
    final_path = output_dir / "field-bundle.json"
    environment_path = output_dir / "environment.json"
    write_json(solver_input_path, _solver_input(spec_path, spec))

    with tempfile.TemporaryDirectory(prefix="dc-sweep-source-", dir=output_dir) as raw:
        raw_source_path = Path(raw) / "source-field-bundle.json"
        _run_source_solver(spec_path, spec, output_dir, raw_source_path, log_path)
        source_bytes = raw_source_path.read_bytes()
        source = load_json(raw_source_path)
        pending = _package_pending_bundle(
            source, sha256_bytes(source_bytes), spec, spec_sha256
        )
    write_json(raw_path, pending)
    report = validate_sweep_bundle(pending, spec)
    write_json(report_path, report)
    final = copy.deepcopy(pending)
    final["validation"] = {
        "status": "accepted",
        "report_sha256": sha256_bytes(report_path.read_bytes()),
        "gates": report["gates"],
        "warnings": report["warnings"],
    }
    _bundle_schema_validator().validate(final)
    write_json(final_path, final)

    solver = final["provenance"]["solver"]
    environment = {
        "schema_version": "sweep-environment/v0",
        "python_version": platform.python_version(),
        "python_implementation": platform.python_implementation(),
        "platform": platform.platform(),
        "thread_count": spec["execution"]["thread_count"],
        "solver_process_timeout_s": spec["execution"]["solver_process_timeout_s"],
        "devsim": {
            "version": solver["version"],
            "numeric_precision": solver["numeric_precision"],
            "export_value_type": solver["export_value_type"],
            "direct_solver": solver["direct_solver"],
            "math_libraries": solver["math_libraries"],
        },
        "lockfiles": {"uv.lock": sha256_bytes((ROOT / "uv.lock").read_bytes())},
        "canonical_command": spec["execution"]["canonical_command"],
    }
    write_json(environment_path, environment)
    artifacts = [
        solver_input_path,
        log_path,
        raw_path,
        report_path,
        final_path,
        environment_path,
    ]
    checksum_lines = [
        f"{hashlib.sha256(path.read_bytes()).hexdigest()}  {path.name}"
        for path in artifacts
    ]
    (output_dir / "SHA256SUMS").write_text(
        "\n".join(checksum_lines) + "\n", encoding="utf-8"
    )
    if fixture is not None:
        fixture.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(final_path, fixture)
    print(f"accepted: {final_path}")


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="physics-vis-dc-sweep")
    commands = parser.add_subparsers(dest="command", required=True)
    generate = commands.add_parser("generate")
    generate.add_argument("--spec", type=Path, required=True)
    generate.add_argument("--output-dir", type=Path, required=True)
    generate.add_argument("--fixture", type=Path)
    worker = commands.add_parser("_solve")
    worker.add_argument("--spec", type=Path, required=True)
    worker.add_argument("--raw-source", type=Path, required=True)
    worker.add_argument("--log", type=Path, required=True)
    validate = commands.add_parser("validate")
    validate.add_argument("--spec", type=Path, required=True)
    validate.add_argument("--input", type=Path, required=True)
    return parser


def main() -> None:
    args = _parser().parse_args()
    if args.command == "generate":
        generate_sweep(args.spec, args.output_dir, args.fixture)
        return
    if args.command == "_solve":
        _worker(args.spec, args.raw_source, args.log)
        return
    if args.command == "validate":
        spec, _ = load_sweep_spec(args.spec)
        report = validate_sweep_bundle(load_json(args.input), spec)
        print(f"{report['status']}: {len(report['gates'])} gates")
        return
    raise AssertionError(f"unhandled command {args.command}")


if __name__ == "__main__":
    main()
