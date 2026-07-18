"""Content-addressed mesh-refined 2D symmetry acceptance pipeline."""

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
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator

from .devsim_2d_adapter import (
    ROOT,
    Symmetry2DContractError,
    create_solver_native_mesh,
    load_2d_benchmark,
    run_devsim_2d,
)
from .gmsh_mesh import _topology_hash, parse_msh22
from .io import load_json, sha256_bytes, sha256_json, write_json
from .symmetry_2d import (
    FIELD_BUNDLE_SCHEMA_PATH,
    _edge_metrics,
    _field_contract_mismatches,
    _gate,
    _identity_gate,
    _linear_probe,
    _transverse_node_metrics,
)
from .symmetry_2d_study import _overlap_error, _voltage_drop

BENCHMARK_SCHEMA_PATH = ROOT / "schemas" / "benchmark-2d-symmetry-v2.schema.json"
REPORT_SCHEMA_PATH = ROOT / "schemas" / "validation-report-2d-symmetry-v2.schema.json"
DEFAULT_BENCHMARK_PATH = ROOT / "benchmarks" / "pn-junction-2d-symmetry-v2.json"
DEFAULT_OUTPUT_DIR = ROOT / "runs" / "2026-07-16-pn-junction-2d-symmetry-v2"


def _root_path(relative: str) -> Path:
    path = (ROOT / relative).resolve()
    if not path.is_relative_to(ROOT):
        raise Symmetry2DContractError("v2 contract path escapes repository root")
    return path


def _hashed_json(
    path_text: str, expected_json: str, expected_file: str | None = None
) -> dict:
    path = _root_path(path_text)
    value = load_json(path)
    if sha256_json(value) != expected_json:
        raise Symmetry2DContractError(f"stale JSON content hash for {path_text}")
    if expected_file is not None and sha256_bytes(path.read_bytes()) != expected_file:
        raise Symmetry2DContractError(f"stale JSON file hash for {path_text}")
    return value


def load_v2_contract(
    path: Path,
) -> tuple[dict[str, Any], str, dict[str, Any], dict, dict, dict]:
    """Load v2 and verify every content-addressed predecessor before solving."""
    contract = load_json(path)
    Draft202012Validator(load_json(BENCHMARK_SCHEMA_PATH)).validate(contract)
    contract_hash = sha256_json(contract)

    inherited = contract["inherits"]
    _hashed_json(inherited["path"], inherited["sha256"])
    effective, observed_v1_hash, base, one_d = load_2d_benchmark(
        _root_path(inherited["path"])
    )
    if observed_v1_hash != inherited["sha256"]:
        raise Symmetry2DContractError("v2 inherited benchmark hash mismatch")

    evidence = contract["refinement_evidence"]
    _hashed_json(evidence["study_path"], evidence["study_sha256"])
    study_report = _hashed_json(
        evidence["report_path"],
        evidence["report_sha256"],
        evidence["report_file_sha256"],
    )
    raw_path = _root_path(evidence["raw_result_path"])
    if sha256_bytes(raw_path.read_bytes()) != evidence["raw_result_file_sha256"]:
        raise Symmetry2DContractError("stale refinement raw-result file hash")
    passed = sum(gate["passed"] for gate in study_report["gates"])
    if (
        study_report["status"] != evidence["required_status"]
        or study_report["claim_level"] != evidence["required_claim_level"]
        or len(study_report["gates"]) != evidence["required_gate_count"]
        or passed != evidence["required_passed_gate_count"]
    ):
        raise Symmetry2DContractError("refinement evidence does not satisfy v2")

    mesh_reference = contract["fine_mesh"]
    mesh_path = _root_path(mesh_reference["msh_path"])
    if sha256_bytes(mesh_path.read_bytes()) != mesh_reference["msh_sha256"]:
        raise Symmetry2DContractError("v2 fine SI mesh hash mismatch")
    if _topology_hash(parse_msh22(mesh_path)) != mesh_reference["topology_sha256"]:
        raise Symmetry2DContractError("v2 fine SI mesh topology hash mismatch")

    old_acceptance = copy.deepcopy(effective["acceptance"])
    effective["schema_version"] = contract["schema_version"]
    effective["id"] = contract["id"]
    effective["title"] = contract["title"]
    effective["purpose"] = contract["purpose"]
    effective["mesh_input"] = {
        "id": mesh_reference["id"],
        "spec_path": "benchmarks/pn-junction-2d-symmetry-mesh-v0.json",
        "spec_sha256": effective["mesh_input"]["spec_sha256"],
        "manifest_path": (
            "runs/2026-07-16-pn-junction-2d-refinement-study-v0/mesh-manifest.json"
        ),
        "manifest_sha256": study_report["input_hashes"]["mesh_manifest_sha256"],
        "msh_path": mesh_reference["msh_path"],
        "msh_sha256": mesh_reference["msh_sha256"],
        "topology_sha256": mesh_reference["topology_sha256"],
    }
    effective["acceptance"]["node_potential_transverse_range_v"] = contract[
        "numerical_floor_decision"
    ]["accepted_bound_v"]
    del effective["acceptance"][
        "one_dimensional_electric_field_probe_relative_rms_error"
    ]
    effective["acceptance"]["one_dimensional_electric_field_overlap_relative_l2"] = (
        contract["observable_revision"]["overlap_relative_l2_threshold"]
    )
    effective["acceptance"][
        "one_dimensional_electric_field_voltage_drop_relative_error"
    ] = contract["observable_revision"]["voltage_drop_relative_threshold"]
    effective["observable_definitions"]["one_dimensional_comparison"][
        "electric_field_metric"
    ] = contract["observable_revision"]["replacement"]
    effective["observable_definitions"]["one_dimensional_comparison"][
        "voltage_drop_intervals"
    ] = contract["observable_revision"]["voltage_drop_intervals"]
    effective["execution"] = {
        **effective["execution"],
        "canonical_command": contract["execution"]["canonical_command"],
        "output_dir": contract["execution"]["output_dir"],
    }
    effective["validity_claim"] = contract["validity_claim"]
    effective["limitations"] = contract["limitations"]
    effective["revision_provenance"] = {
        "revision_sha256": contract_hash,
        "inherits": inherited,
        "refinement_evidence": evidence,
        "numerical_floor_decision": contract["numerical_floor_decision"],
        "observable_revision": contract["observable_revision"],
    }

    permitted_changes = {
        "node_potential_transverse_range_v",
        "one_dimensional_electric_field_probe_relative_rms_error",
        "one_dimensional_electric_field_overlap_relative_l2",
        "one_dimensional_electric_field_voltage_drop_relative_error",
    }
    common = set(old_acceptance) & set(effective["acceptance"])
    changed = {
        key for key in common if old_acceptance[key] != effective["acceptance"][key]
    }
    if changed != {"node_potential_transverse_range_v"}:
        raise Symmetry2DContractError("v2 changed an undeclared inherited threshold")
    if set(old_acceptance) ^ set(effective["acceptance"]) != (
        permitted_changes - {"node_potential_transverse_range_v"}
    ):
        raise Symmetry2DContractError("v2 electric-field metric revision is incomplete")
    if contract["fresh_solve"]["state_ids"] != [
        state["id"] for state in effective["bias_sweep"]["states"]
    ]:
        raise Symmetry2DContractError("v2 fresh-solve state order differs from v1")
    if contract["fresh_solve"]["precision"] != "extended":
        raise Symmetry2DContractError("v2 fresh solve requires extended precision")
    return contract, contract_hash, effective, base, one_d, study_report


def _solver_contract_gates(
    bundle: dict[str, Any], acceptance: dict[str, Any]
) -> list[dict[str, Any]]:
    provenance = bundle["provenance"]["solver"]
    gates = [
        _identity_gate(
            "fresh-solve-extended-precision",
            provenance.get("numeric_precision") == "extended",
        ),
        _identity_gate(
            "fresh-potential-solve-converged",
            bool(provenance["potential_solve"].get("converged")),
        ),
        _gate(
            "fresh-potential-solve-final-relative-error",
            provenance["potential_solve"]["final_relative_error"],
            acceptance["solver_final_relative_error"],
            "<=",
            "relative",
        ),
    ]
    for state in bundle["states"]:
        gates.extend(
            [
                _identity_gate(
                    f"{state['id']}:fresh-solver-converged",
                    bool(state["solver"].get("converged")),
                ),
                _gate(
                    f"{state['id']}:fresh-solver-final-relative-error",
                    state["solver"]["final_relative_error"],
                    acceptance["solver_final_relative_error"],
                    "<=",
                    "relative",
                ),
            ]
        )
    return gates


def _mesh_contract_gates(
    bundle: dict[str, Any], contract: dict[str, Any]
) -> list[dict[str, Any]]:
    mesh = bundle["mesh"]
    expected = contract["fine_mesh"]
    triangles = mesh["topology"]["triangles"]
    minimum_area = math.inf
    invalid_indices = 0
    for triangle in triangles:
        invalid_indices += any(index >= len(mesh["nodes"]) for index in triangle)
        if any(index >= len(mesh["nodes"]) for index in triangle):
            continue
        first, second, third = (mesh["nodes"][index] for index in triangle)
        area = (second[0] - first[0]) * (third[1] - first[1]) - (
            third[0] - first[0]
        ) * (second[1] - first[1])
        minimum_area = min(minimum_area, area)
    boundaries = {item["name"]: len(item["indices"]) for item in mesh["boundaries"]}
    return [
        _gate(
            "fine-mesh-node-count",
            len(mesh["nodes"]),
            expected["node_count"],
            "==",
            "count",
        ),
        _gate(
            "fine-mesh-edge-count",
            len(mesh["topology"]["edges"]),
            expected["edge_count"],
            "==",
            "count",
        ),
        _gate(
            "fine-mesh-triangle-count",
            len(triangles),
            expected["triangle_count"],
            "==",
            "count",
        ),
        _gate(
            "fine-mesh-orientation",
            minimum_area,
            5e-324,
            ">=",
            "m^2-signed-double-area",
        ),
        _gate("fine-mesh-index-bounds", invalid_indices, 0, "==", "count"),
        _identity_gate(
            "fine-mesh-boundary-groups",
            boundaries == expected["boundary_element_counts"],
        ),
        _identity_gate(
            "fine-mesh-source-hash",
            bundle["hashes"]["source_mesh_si_sha256"] == expected["msh_sha256"],
        ),
    ]


def _line_indices(
    mesh: dict[str, Any], centreline: float, tolerance: float
) -> list[int]:
    indices = [
        index
        for index, node in enumerate(mesh["nodes"])
        if abs(node[1] - centreline) <= tolerance
    ]
    indices.sort(key=lambda index: mesh["nodes"][index][0])
    return indices


def _node_probes(
    state: dict[str, Any],
    mesh: dict[str, Any],
    field: str,
    positions: list[float],
    centreline: float | None,
    tolerance: float,
) -> list[float]:
    if centreline is None:
        indices = list(range(len(mesh["nodes"])))
    else:
        indices = _line_indices(mesh, centreline, tolerance)
    xs = [mesh["nodes"][index][0] for index in indices]
    values = [state["fields"][field]["values"][index] for index in indices]
    return [_linear_probe(xs, values, position) for position in positions]


def _centreline_segments(
    state: dict[str, Any], mesh: dict[str, Any], centreline: float, tolerance: float
) -> list[list[float]]:
    raw = state["fields"]["electric_field_edge_projection"]["values"]
    unitx = [value[0] for value in state["diagnostics"]["edge_unit_vectors"]]
    segments = []
    for index, (first_index, second_index) in enumerate(mesh["topology"]["edges"]):
        first = mesh["nodes"][first_index]
        second = mesh["nodes"][second_index]
        if (
            abs(second[1] - first[1]) <= tolerance
            and abs(first[1] - centreline) <= tolerance
            and abs(second[1] - centreline) <= tolerance
        ):
            segments.append(
                [
                    min(first[0], second[0]),
                    max(first[0], second[0]),
                    raw[index] * unitx[index],
                ]
            )
    segments.sort(key=lambda value: value[0])
    if (
        not segments
        or abs(segments[0][0]) > tolerance
        or abs(segments[-1][1] - 4e-6) > tolerance
    ):
        raise Symmetry2DContractError("v2 centreline edge partition is incomplete")
    return segments


def _one_d_segments(state: dict[str, Any], mesh: dict[str, Any]) -> list[list[float]]:
    values = state["fields"]["electric_field"]["values"]
    return [
        [mesh["nodes"][first][0], mesh["nodes"][second][0], values[index]]
        for index, (first, second) in enumerate(mesh["elements"])
    ]


def _cross_dimensional_metrics_v2(
    state: dict[str, Any],
    reference: dict[str, Any],
    mesh: dict[str, Any],
    reference_mesh: dict[str, Any],
    benchmark: dict[str, Any],
    contract: dict[str, Any],
) -> tuple[dict[str, float], list[dict[str, Any]]]:
    definitions = benchmark["observable_definitions"]
    acceptance = benchmark["acceptance"]
    positions = definitions["comparison_probe_positions_m"]
    centreline = definitions["centreline_y_m"]
    tolerance = definitions["coordinate_identity_tolerance_m"]
    potential = max(
        abs(first - second)
        for first, second in zip(
            _node_probes(state, mesh, "potential", positions, centreline, tolerance),
            _node_probes(
                reference, reference_mesh, "potential", positions, None, tolerance
            ),
            strict=True,
        )
    )
    carrier = 0.0
    for field in ("electron_density", "hole_density"):
        carrier = max(
            carrier,
            max(
                abs(math.log10(first) - math.log10(second))
                for first, second in zip(
                    _node_probes(state, mesh, field, positions, centreline, tolerance),
                    _node_probes(
                        reference, reference_mesh, field, positions, None, tolerance
                    ),
                    strict=True,
                )
            ),
        )
    segments = _centreline_segments(state, mesh, centreline, tolerance)
    reference_segments = _one_d_segments(reference, reference_mesh)
    electric = _overlap_error(segments, reference_segments)
    drop_errors = []
    for interval in contract["observable_revision"]["voltage_drop_intervals"]:
        first = _voltage_drop(segments, interval["x_min_m"], interval["x_max_m"])
        second = _voltage_drop(
            reference_segments, interval["x_min_m"], interval["x_max_m"]
        )
        drop_errors.append(abs(first - second) / max(abs(first), abs(second), 1e-12))
    drop = max(drop_errors)
    current_2d = state["terminals"]["anode"]["total_current_density_a_per_m2"]
    current_1d = reference["terminals"]["anode"]["total_current_density_a_per_m2"]
    if state["id"] == "equilibrium":
        current = abs(current_2d - current_1d)
        current_threshold = acceptance[
            "one_dimensional_equilibrium_current_abs_error_a_per_m2"
        ]
        current_unit = "A/m^2"
    else:
        current = abs(current_2d - current_1d) / max(
            abs(current_2d), abs(current_1d), 1e-30
        )
        current_threshold = acceptance["one_dimensional_nonzero_current_relative_error"]
        current_unit = "relative"
    metrics = {
        "one_dimensional_potential_probe_max_abs_error_v": potential,
        "one_dimensional_carrier_probe_max_abs_error_decades": carrier,
        "one_dimensional_electric_field_overlap_relative_l2": electric,
        "one_dimensional_electric_field_voltage_drop_relative_error": drop,
        "one_dimensional_current_error": current,
    }
    prefix = state["id"]
    gates = [
        _gate(
            f"{prefix}:one-dimensional-potential",
            potential,
            acceptance["one_dimensional_potential_probe_max_abs_error_v"],
            "<=",
            "V",
        ),
        _gate(
            f"{prefix}:one-dimensional-carriers",
            carrier,
            acceptance["one_dimensional_carrier_probe_max_abs_error_decades"],
            "<=",
            "decades",
        ),
        _gate(
            f"{prefix}:one-dimensional-electric-field-overlap",
            electric,
            acceptance["one_dimensional_electric_field_overlap_relative_l2"],
            "<=",
            "relative",
        ),
        _gate(
            f"{prefix}:one-dimensional-electric-field-voltage-drop",
            drop,
            acceptance["one_dimensional_electric_field_voltage_drop_relative_error"],
            "<=",
            "relative",
        ),
        _gate(
            f"{prefix}:one-dimensional-current",
            current,
            current_threshold,
            "<=",
            current_unit,
        ),
    ]
    return metrics, gates


def validate_v2_bundle(
    bundle: dict[str, Any],
    contract: dict[str, Any],
    contract_hash: str,
    benchmark: dict[str, Any],
    base: dict,
    one_d: dict,
    study_report: dict,
) -> dict[str, Any]:
    """Recompute every fresh-solve gate and include all 132 evidence gates."""
    gates = [
        {**gate, "id": f"refinement-evidence:{gate['id']}"}
        for gate in study_report["gates"]
    ]
    schema_errors = list(
        Draft202012Validator(load_json(FIELD_BUNDLE_SCHEMA_PATH)).iter_errors(bundle)
    )
    gates.append(_gate("field-bundle-v1-schema", len(schema_errors), 0, "==", "count"))
    if schema_errors:
        return _report(
            bundle,
            contract,
            contract_hash,
            study_report,
            gates,
            {},
            f"field bundle schema failure: {schema_errors[0].message}",
        )

    gates.extend(
        [
            _identity_gate(
                "v2-benchmark-content-hash",
                bundle["benchmark"]["sha256"] == contract_hash,
            ),
            _identity_gate(
                "fresh-state-data-content-hash",
                bundle["hashes"]["state_data_sha256"] == sha256_json(bundle["states"]),
            ),
            _identity_gate(
                "exact-inherited-model",
                bundle["model"]["material"] == base["material"]
                and bundle["model"]["doping"] == base["doping"]
                and bundle["model"]["statistics"] == base["physics"]["statistics"]
                and bundle["model"]["transport"] == base["physics"]["transport"]
                and bundle["model"]["recombination"]
                == base["physics"]["recombination"],
            ),
            _identity_gate(
                "fresh-state-set-and-order",
                [state["id"] for state in bundle["states"]]
                == contract["fresh_solve"]["state_ids"],
            ),
        ]
    )
    gates.extend(_mesh_contract_gates(bundle, contract))
    association, units, components, values = _field_contract_mismatches(
        bundle, benchmark
    )
    gates.extend(
        [
            _gate("field-association-contract", association, 0, "==", "count"),
            _gate("field-unit-contract", units, 0, "==", "count"),
            _gate("field-component-contract", components, 0, "==", "count"),
            _gate(
                "field-value-count-finite-extrema-contract", values, 0, "==", "count"
            ),
        ]
    )
    gates.extend(_solver_contract_gates(bundle, benchmark["acceptance"]))

    specifications = {state["id"]: state for state in benchmark["bias_sweep"]["states"]}
    references = {state["id"]: state for state in one_d["states"]}
    terminal_definition = benchmark["observable_definitions"]["terminal_balance"]
    acceptance = benchmark["acceptance"]
    summaries: dict[str, Any] = {"states": {}}
    for state in bundle["states"]:
        state_id = state["id"]
        specification = specifications[state_id]
        gates.append(
            _identity_gate(
                f"{state_id}:bias-contract",
                state["bias"]["anode_v"] == specification["anode_bias_v"]
                and state["bias"]["cathode_v"] == specification["cathode_bias_v"],
            )
        )
        carrier_minimum = min(
            min(state["fields"]["electron_density"]["values"]),
            min(state["fields"]["hole_density"]["values"]),
        )
        gates.append(
            _gate(
                f"{state_id}:positive-carriers",
                carrier_minimum,
                5e-324,
                ">=",
                "m^-3",
            )
        )
        anode = state["terminals"]["anode"]["total_current_density_a_per_m2"]
        cathode = state["terminals"]["cathode"]["total_current_density_a_per_m2"]
        if state_id == "equilibrium":
            terminal = max(abs(anode), abs(cathode))
            terminal_threshold = acceptance["equilibrium_current_density_abs_a_per_m2"]
            terminal_unit = "A/m^2"
        else:
            terminal = abs(anode + cathode) / max(
                abs(anode), abs(cathode), terminal_definition["floor_a_per_m2"]
            )
            terminal_threshold = acceptance["terminal_balance_relative_error"]
            terminal_unit = "relative"
        gates.append(
            _gate(
                f"{state_id}:terminal-conservation",
                terminal,
                terminal_threshold,
                "<=",
                terminal_unit,
            )
        )
        node_metrics, node_gates = _transverse_node_metrics(
            state, bundle["mesh"], benchmark
        )
        edge_metrics, edge_gates = _edge_metrics(state, bundle["mesh"], benchmark)
        cross_metrics, cross_gates = _cross_dimensional_metrics_v2(
            state,
            references[state_id],
            bundle["mesh"],
            one_d["mesh"],
            benchmark,
            contract,
        )
        gates.extend(node_gates)
        gates.extend(edge_gates)
        gates.extend(cross_gates)
        summaries["states"][state_id] = {
            "minimum_carrier_density_per_m3": carrier_minimum,
            "terminal_metric": terminal,
            **node_metrics,
            **edge_metrics,
            **cross_metrics,
        }
    return _report(
        bundle,
        contract,
        contract_hash,
        study_report,
        gates,
        summaries,
    )


def _report(
    bundle: dict[str, Any],
    contract: dict[str, Any],
    contract_hash: str,
    study_report: dict,
    gates: list[dict[str, Any]],
    summaries: dict[str, Any],
    warning: str | None = None,
) -> dict[str, Any]:
    warnings = [] if warning is None else [warning]
    report = {
        "$schema": "../../schemas/validation-report-2d-symmetry-v2.schema.json",
        "schema_version": "validation-report-2d-symmetry/v2",
        "benchmark_id": contract["id"],
        "benchmark_sha256": contract_hash,
        "input_bundle_sha256": sha256_json(bundle),
        "status": "accepted" if all(gate["passed"] for gate in gates) else "rejected",
        "claim_level": "mesh-refined-2d-symmetry",
        "refinement_evidence": {
            "study_sha256": contract["refinement_evidence"]["study_sha256"],
            "report_sha256": contract["refinement_evidence"]["report_sha256"],
            "report_file_sha256": contract["refinement_evidence"]["report_file_sha256"],
            "required_gate_count": contract["refinement_evidence"][
                "required_gate_count"
            ],
            "included_gate_count": len(study_report["gates"]),
        },
        "gates": gates,
        "summaries": summaries,
        "warnings": warnings,
        "limitations": contract["limitations"],
    }
    Draft202012Validator(load_json(REPORT_SCHEMA_PATH)).validate(report)
    return report


def _solve_fresh(
    benchmark_path: Path,
    native_mesh: Path,
    output_path: Path,
    solver_log: Path,
) -> None:
    contract, contract_hash, benchmark, base, _, _ = load_v2_contract(benchmark_path)
    native_hash = sha256_bytes(native_mesh.read_bytes())
    bundle = run_devsim_2d(
        benchmark,
        contract_hash,
        base,
        native_mesh,
        native_hash,
        solver_log,
    )
    bundle["provenance"]["sources"]["v2_acceptance_contract"] = {
        "path": str(benchmark_path.resolve().relative_to(ROOT)),
        "sha256": contract_hash,
        "fresh_solve_required": contract["fresh_solve"],
    }
    write_json(output_path, bundle)


def _environment() -> dict[str, Any]:
    return {
        "python": platform.python_version(),
        "platform": platform.platform(),
        "thread_count": 1,
        "numeric_precision": "DEVSIM extended solver/model/equation; float64 export",
    }


def _readme(report: dict[str, Any], report_hash: str) -> str:
    passed = sum(gate["passed"] for gate in report["gates"])
    states = report["summaries"]["states"].values()
    worst_floor = max(state["potential_transverse_range_v"] for state in states)
    worst_overlap = max(
        state["one_dimensional_electric_field_overlap_relative_l2"] for state in states
    )
    return (
        "# Mesh-refined 2D p-n junction symmetry acceptance\n\n"
        f"Status: **{report['status']}**; {passed}/{len(report['gates'])} "
        "gates passed.\n\n"
        "The report includes all 132 content-addressed refinement-study gates and "
        "a fresh eleven-state extended-precision fine-mesh solve. The v0 selector "
        "contract and v1 tracer remain rejected historical artifacts.\n\n"
        f"Worst fresh transverse-potential range: {worst_floor:.17g} V against the "
        "pre-solve 1e-11 V numerical-floor budget. Worst exact-overlap electric-field "
        f"L2 difference from the accepted 1D sweep: {worst_overlap:.17g} relative.\n\n"
        f"Validation report byte hash: `{report_hash}`.\n\n"
        "This is acceptance only for the bounded full-face transverse-symmetry case; "
        "it is not evidence for general 2D finite-contact behavior.\n"
    )


def _write_sha256s(output_dir: Path) -> None:
    names = sorted(
        path.name
        for path in output_dir.iterdir()
        if path.is_file() and path.name != "SHA256SUMS"
    )
    (output_dir / "SHA256SUMS").write_text(
        "\n".join(
            f"{hashlib.sha256((output_dir / name).read_bytes()).hexdigest()}  {name}"
            for name in names
        )
        + "\n",
        encoding="utf-8",
    )


def build_v2_run(benchmark_path: Path, output_dir: Path) -> dict[str, Any]:
    contract, contract_hash, benchmark, base, one_d, study_report = load_v2_contract(
        benchmark_path
    )
    output_dir.mkdir(parents=True, exist_ok=True)
    accepted_path = output_dir / "field-bundle.json"
    accepted_path.unlink(missing_ok=True)
    shutil.copyfile(benchmark_path, output_dir / "benchmark.json")
    source_path = _root_path(contract["fine_mesh"]["msh_path"])
    copied_source = output_dir / "source-mesh-si.msh"
    shutil.copyfile(source_path, copied_source)
    native_mesh = output_dir / "solver-mesh-native-cm.msh"
    native_hash, mesh_log = create_solver_native_mesh(benchmark, native_mesh)
    (output_dir / "mesh-conversion.log").write_text(mesh_log, encoding="utf-8")

    raw_path = output_dir / "raw-field-bundle.json"
    runner_log = output_dir / "fresh-solve-runner.log"
    solver_log = output_dir / "solver.log"
    command = [
        sys.executable,
        "-m",
        "physics_visualisations.symmetry_2d_v2",
        "solve-fresh",
        "--benchmark",
        str(benchmark_path),
        "--native-mesh",
        str(native_mesh),
        "--output",
        str(raw_path),
        "--solver-log",
        str(solver_log),
    ]
    environment = os.environ.copy()
    environment.update({"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"})
    with runner_log.open("w", encoding="utf-8") as log:
        completed = subprocess.run(
            command,
            cwd=ROOT,
            env=environment,
            stdout=log,
            stderr=subprocess.STDOUT,
            check=False,
            timeout=contract["execution"]["solver_process_timeout_s"],
        )
    if completed.returncode != 0:
        raise Symmetry2DContractError(
            f"fresh v2 solve failed with return code {completed.returncode}"
        )

    bundle = load_json(raw_path)
    report = validate_v2_bundle(
        bundle, contract, contract_hash, benchmark, base, one_d, study_report
    )
    report_path = output_dir / "validation-report.json"
    report_hash = write_json(report_path, report)
    write_json(
        output_dir / "solver-input.json",
        {
            "benchmark_id": contract["id"],
            "benchmark_sha256": contract_hash,
            "source_mesh_si_sha256": sha256_bytes(copied_source.read_bytes()),
            "solver_mesh_native_sha256": native_hash,
            "fresh_solve": contract["fresh_solve"],
            "refinement_evidence": contract["refinement_evidence"],
        },
    )
    write_json(output_dir / "environment.json", _environment())
    if report["status"] == "accepted":
        bundle["validation"] = {
            "status": "valid",
            "claim_level": "mesh-refined-2d-symmetry",
            "report_sha256": report_hash,
            "gates": report["gates"],
            "warnings": report["warnings"],
        }
        Draft202012Validator(load_json(FIELD_BUNDLE_SCHEMA_PATH)).validate(bundle)
        write_json(accepted_path, bundle)
        (output_dir / "README.md").write_text(
            _readme(report, report_hash), encoding="utf-8"
        )
    else:
        (output_dir / "README.md").write_text(
            "# Rejected 2D v2 acceptance attempt\n\n"
            "No accepted field bundle was emitted.\n",
            encoding="utf-8",
        )
    _write_sha256s(output_dir)
    if report["status"] != "accepted":
        failed = [gate["id"] for gate in report["gates"] if not gate["passed"]]
        raise Symmetry2DContractError(
            "v2 acceptance rejected the fresh solve: " + ", ".join(failed[:12])
        )
    return report


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="python -m physics_visualisations.symmetry_2d_v2"
    )
    commands = parser.add_subparsers(dest="command", required=True)
    generate = commands.add_parser("generate")
    generate.add_argument("--benchmark", type=Path, default=DEFAULT_BENCHMARK_PATH)
    generate.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    validate = commands.add_parser("validate")
    validate.add_argument("--benchmark", type=Path, default=DEFAULT_BENCHMARK_PATH)
    validate.add_argument("--input", type=Path, required=True)
    solve = commands.add_parser("solve-fresh")
    solve.add_argument("--benchmark", type=Path, required=True)
    solve.add_argument("--native-mesh", type=Path, required=True)
    solve.add_argument("--output", type=Path, required=True)
    solve.add_argument("--solver-log", type=Path, required=True)
    args = parser.parse_args(argv)
    if args.command == "generate":
        build_v2_run(args.benchmark, args.output_dir)
    elif args.command == "solve-fresh":
        _solve_fresh(args.benchmark, args.native_mesh, args.output, args.solver_log)
    else:
        contract, contract_hash, benchmark, base, one_d, study_report = (
            load_v2_contract(args.benchmark)
        )
        report = validate_v2_bundle(
            load_json(args.input),
            contract,
            contract_hash,
            benchmark,
            base,
            one_d,
            study_report,
        )
        print(
            f"{report['status']}: "
            f"{sum(gate['passed'] for gate in report['gates'])}/"
            f"{len(report['gates'])} gates"
        )
        return 0 if report["status"] == "accepted" else 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
