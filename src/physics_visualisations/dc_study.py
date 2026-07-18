"""Bounded DEVSIM DC sweep and refinement evidence.

DEVSIM continues to own the mesh, Scharfetter-Gummel discretisation, equations,
and nonlinear/direct solves. This module freezes study observables, runs each
configuration serially in a bounded isolated process, samples solver output on
the declared physical grid, and independently evaluates the study gates.
"""

from __future__ import annotations

import argparse
import copy
import hashlib
import math
import os
import platform
import subprocess
import sys
import tempfile
from bisect import bisect_right
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator

from .benchmark import load_benchmark
from .devsim_adapter import run_devsim
from .io import (
    load_json,
    sha256_bytes,
    sha256_json,
    write_json,
)

ROOT = Path(__file__).resolve().parents[2]
STUDY_SCHEMA = ROOT / "schemas" / "dc-study.schema.json"
RESULT_SCHEMA = ROOT / "schemas" / "dc-study-result.schema.json"
VALIDATION_SCHEMA = ROOT / "schemas" / "validation-report.schema.json"


class StudyContractError(RuntimeError):
    """Raised when a study specification or solver run violates its contract."""


class StudyValidationFailure(RuntimeError):
    """Raised when one or more named DC-study gates fail."""


def _bias_key(value: float) -> str:
    return f"{float(value):+.12g}"


def load_study_spec(path: Path) -> tuple[dict[str, Any], str]:
    """Load a study specification and validate cross-field semantics."""
    spec = load_json(path)
    Draft202012Validator(load_json(STUDY_SCHEMA)).validate(spec)
    base_path = ROOT / spec["base_benchmark"]["path"]
    base, base_sha256 = load_benchmark(base_path)
    if base["id"] != spec["base_benchmark"]["id"]:
        raise StudyContractError("base-benchmark-identity")
    if base_sha256 != spec["base_benchmark"]["sha256"]:
        raise StudyContractError("base-benchmark-hash")
    _validate_study_semantics(spec, base)
    return spec, sha256_json(spec)


def _validate_study_semantics(spec: dict[str, Any], base: dict[str, Any]) -> None:
    sweep = spec["bias_sweep"]
    accepted = sweep["accepted_biases_v"]
    if accepted != sorted(set(accepted)) or 0.0 not in accepted:
        raise StudyContractError(
            "accepted biases must be unique, sorted, and include 0 V"
        )
    if not set(accepted).issubset(sweep["accepted_solve_order_v"]):
        raise StudyContractError("accepted solve order must visit every accepted bias")
    _validate_continuation_path(
        sweep["accepted_solve_order_v"], sweep["maximum_continuation_step_v"]
    )
    accepted_keys = {_bias_key(value) for value in accepted}
    diagnostic_keys: set[str] = set()
    for path in sweep["diagnostic_paths"]:
        _validate_continuation_path(
            path["solve_order_v"], sweep["maximum_continuation_step_v"]
        )
        if not set(path["report_biases_v"]).issubset(path["solve_order_v"]):
            raise StudyContractError("diagnostic path does not visit every report bias")
        diagnostic_keys.update(_bias_key(value) for value in path["report_biases_v"])
    if accepted_keys & diagnostic_keys:
        raise StudyContractError("diagnostic and accepted bias sets must be disjoint")

    mesh = spec["mesh_refinement"]
    levels = mesh["levels"]
    if [level["id"] for level in levels] != ["coarse", "medium", "fine"]:
        raise StudyContractError("mesh levels must be coarse, medium, fine")
    ratio = mesh["refinement_ratio"]
    for coarser, finer in zip(levels, levels[1:], strict=False):
        for spacing in ("contact_spacing_m", "junction_spacing_m"):
            observed_ratio = coarser[spacing] / finer[spacing]
            if not math.isclose(observed_ratio, ratio, rel_tol=0.0, abs_tol=1e-14):
                raise StudyContractError("mesh spacings do not follow refinement ratio")
    if mesh["comparison_pairs"] != [["coarse", "medium"], ["medium", "fine"]]:
        raise StudyContractError("mesh comparison pairs must be adjacent levels")
    if spec["id"].endswith("-v0"):
        medium = levels[1]
        if medium["contact_spacing_m"] != base["mesh"]["contact_spacing_m"]:
            raise StudyContractError(
                "v0 medium contact spacing must match the base benchmark"
            )
        if medium["junction_spacing_m"] != base["mesh"]["junction_spacing_m"]:
            raise StudyContractError(
                "v0 medium junction spacing must match the base benchmark"
            )
    else:
        coarse = levels[0]
        if coarse["contact_spacing_m"] > base["mesh"]["contact_spacing_m"]:
            raise StudyContractError("successor coarse mesh cannot exceed base spacing")
        if coarse["junction_spacing_m"] > base["mesh"]["junction_spacing_m"]:
            raise StudyContractError("successor junction spacing cannot exceed base")

    tolerances = spec["nonlinear_tolerance_refinement"]["levels"]
    if [level["id"] for level in tolerances] != ["baseline", "tight"]:
        raise StudyContractError("nonlinear levels must be baseline then tight")
    baseline, tight = tolerances
    if not (
        tight["absolute_error"] < baseline["absolute_error"]
        and tight["relative_error"] < baseline["relative_error"]
    ):
        raise StudyContractError("tight nonlinear tolerances must be strictly smaller")
    base_solve = base["solver"]["drift_diffusion_solve"]
    for key in ("absolute_error", "relative_error", "maximum_iterations"):
        if baseline[key] != base_solve[key]:
            raise StudyContractError(
                "baseline nonlinear tolerance differs from benchmark"
            )

    definitions = spec["observable_definitions"]
    expected_formulas = {
        "current_relative_difference": "abs(a-b)/max(abs(a),abs(b),floor)",
        "terminal_balance": (
            "abs(J_anode_outward+J_cathode_outward)/"
            "max(abs(J_anode_outward),abs(J_cathode_outward),floor)"
        ),
        "carrier_log_difference": "max(abs(log10(a)-log10(b)))",
        "low_injection_ratio": (
            "max(max(n_bias_p_probe-n_eq_p_probe,0)/N_A,"
            "max(p_bias_n_probe-p_eq_n_probe,0)/N_D)"
        ),
    }
    for name, formula in expected_formulas.items():
        if definitions[name]["formula"] != formula:
            raise StudyContractError(f"observable formula changed: {name}")
    if "electric_field_overlap_relative_l2" in definitions:
        overlap_formula = (
            "sqrt(integral((E_a-E_b)^2 dx))/"
            "max(sqrt(integral(E_a^2 dx)),sqrt(integral(E_b^2 dx)),floor)"
        )
        if (
            definitions["electric_field_overlap_relative_l2"]["formula"]
            != overlap_formula
        ):
            raise StudyContractError("observable formula changed: field overlap L2")
        voltage_formula = "abs(drop_a-drop_b)/max(abs(drop_a),abs(drop_b),floor)"
        if definitions["electric_field_voltage_drop"]["formula"] != voltage_formula:
            raise StudyContractError("observable formula changed: field voltage drop")
    elif definitions["electric_field_relative_rms_difference"]["formula"] != (
        "rms(E_a-E_b)/max(rms(E_a),rms(E_b),floor)"
    ):
        raise StudyContractError("observable formula changed: field probe RMS")
    geometry = base["geometry"]
    singular_points = {
        0.0,
        geometry["junction_position_m"],
        geometry["length_m"],
    }
    for position in definitions["comparison_probe_positions_m"]:
        if not 0.0 < position < geometry["length_m"] or position in singular_points:
            raise StudyContractError(
                "comparison probes must avoid contacts and junction"
            )
    low_probes = definitions["low_injection_bulk_probes_m"]
    if not (
        0.0 < low_probes["p_region_electron_density"] < geometry["junction_position_m"]
    ):
        raise StudyContractError("p-region low-injection probe is outside p material")
    if not (
        geometry["junction_position_m"]
        < low_probes["n_region_hole_density"]
        < geometry["length_m"]
    ):
        raise StudyContractError("n-region low-injection probe is outside n material")

    thresholds = spec["acceptance"]
    quantities = [
        "terminal_current_relative_change",
        "potential_probe_max_abs_v",
        "carrier_probe_max_abs_decades",
    ]
    if "electric_field_overlap_relative_l2" in definitions:
        quantities.extend(
            [
                "electric_field_overlap_relative_l2",
                "electric_field_voltage_drop_relative_change",
            ]
        )
    else:
        quantities.append("electric_field_probe_relative_rms")
    for quantity in quantities:
        mesh_limit = thresholds[f"mesh_{quantity}"]
        tolerance_limit = thresholds[f"tolerance_{quantity}"]
        if not math.isclose(tolerance_limit, mesh_limit / 10.0):
            raise StudyContractError(
                "tolerance budget must be one tenth of mesh budget"
            )


def _validate_continuation_path(path: list[float], maximum_step: float) -> None:
    if not path or path[0] != 0.0:
        raise StudyContractError("every continuation path must start at equilibrium")
    if any(
        abs(right - left) > maximum_step + 1e-14
        for left, right in zip(path, path[1:], strict=False)
    ):
        raise StudyContractError("continuation path exceeds the frozen maximum step")


def _effective_benchmark(
    base: dict[str, Any], solver_input: dict[str, Any]
) -> dict[str, Any]:
    benchmark = copy.deepcopy(base)
    mesh = solver_input["mesh"]
    benchmark["mesh"]["contact_spacing_m"] = mesh["contact_spacing_m"]
    benchmark["mesh"]["junction_spacing_m"] = mesh["junction_spacing_m"]
    tolerance = solver_input["nonlinear_tolerance"]
    benchmark["solver"]["drift_diffusion_solve"] = copy.deepcopy(tolerance)
    cathode = solver_input["cathode_bias_v"]
    benchmark["states"] = [
        {
            "id": f"step-{index:03d}",
            "anode_bias_v": bias,
            "cathode_bias_v": cathode,
        }
        for index, bias in enumerate(solver_input["solve_order_v"])
    ]
    benchmark["validity_envelope"] = {
        "allowed_state_ids": [state["id"] for state in benchmark["states"]],
        "dimension": "one-dimensional",
        "temperature_k": [
            benchmark["material"]["temperature_k"],
            benchmark["material"]["temperature_k"],
        ],
        "claim": (
            "Effective DEVSIM study input; acceptance is owned by the DC study report."
        ),
    }
    return benchmark


def _worker(input_path: Path, raw_output_path: Path, log_path: Path) -> None:
    solver_input = load_json(input_path)
    spec_path = ROOT / solver_input["study_path"]
    spec, _ = load_study_spec(spec_path)
    base_path = ROOT / spec["base_benchmark"]["path"]
    base, _ = load_benchmark(base_path)
    effective = _effective_benchmark(base, solver_input)
    bundle = run_devsim(effective, sha256_json(effective), log_path)
    write_json(raw_output_path, bundle)


def _node_probe(mesh: dict[str, Any], values: list[float], position: float) -> float:
    x = [node[0] for node in mesh["nodes"]]
    index = max(0, min(len(x) - 2, bisect_right(x, position) - 1))
    fraction = (position - x[index]) / (x[index + 1] - x[index])
    return values[index] * (1.0 - fraction) + values[index + 1] * fraction


def _edge_probe(mesh: dict[str, Any], values: list[float], position: float) -> float:
    x = [node[0] for node in mesh["nodes"]]
    index = max(0, min(len(values) - 1, bisect_right(x, position) - 1))
    return values[index]


def _select_states(bundle: dict[str, Any]) -> dict[str, dict[str, Any]]:
    selected: dict[str, dict[str, Any]] = {}
    for state in bundle["states"]:
        selected[_bias_key(state["bias"]["anode_minus_cathode_v"])] = state
    return selected


def _low_injection_ratio(
    state: dict[str, Any],
    equilibrium: dict[str, Any],
    mesh: dict[str, Any],
    spec: dict[str, Any],
    base: dict[str, Any],
) -> float:
    positions = spec["observable_definitions"]["low_injection_bulk_probes_m"]
    p_position = positions["p_region_electron_density"]
    n_position = positions["n_region_hole_density"]
    n_state = state["fields"]["electron_density"]["values"]
    p_state = state["fields"]["hole_density"]["values"]
    n_equilibrium = equilibrium["fields"]["electron_density"]["values"]
    p_equilibrium = equilibrium["fields"]["hole_density"]["values"]
    n_excess = max(
        _node_probe(mesh, n_state, p_position)
        - _node_probe(mesh, n_equilibrium, p_position),
        0.0,
    )
    p_excess = max(
        _node_probe(mesh, p_state, n_position)
        - _node_probe(mesh, p_equilibrium, n_position),
        0.0,
    )
    return max(
        n_excess / base["doping"]["acceptor_density_per_m3"],
        p_excess / base["doping"]["donor_density_per_m3"],
    )


def _state_summary(
    state: dict[str, Any],
    equilibrium: dict[str, Any],
    mesh: dict[str, Any],
    spec: dict[str, Any],
    base: dict[str, Any],
) -> dict[str, Any]:
    probes = spec["observable_definitions"]["comparison_probe_positions_m"]
    fields = state["fields"]
    anode = state["terminals"]["anode"]["total_current_density_a_per_m2"]
    cathode = state["terminals"]["cathode"]["total_current_density_a_per_m2"]
    current_values = fields["total_current_density"]["values"]
    current_floor = spec["observable_definitions"]["current_relative_difference"][
        "floor_a_per_m2"
    ]
    current_scale = max(max(abs(value) for value in current_values), current_floor)
    current_uniformity = (max(current_values) - min(current_values)) / current_scale
    n_values = fields["electron_density"]["values"]
    p_values = fields["hole_density"]["values"]
    return {
        "bias_v": state["bias"]["anode_minus_cathode_v"],
        "solver": {
            "converged": state["solver"]["converged"],
            "iteration_count": state["solver"]["iteration_count"],
            "final_absolute_error": state["solver"]["final_absolute_error"],
            "final_relative_error": state["solver"]["final_relative_error"],
        },
        "terminals": {
            "anode_outward_current_density_a_per_m2": anode,
            "cathode_outward_current_density_a_per_m2": cathode,
        },
        "through_current_density_a_per_m2": 0.5 * (anode - cathode),
        "current_density_min_a_per_m2": min(current_values),
        "current_density_max_a_per_m2": max(current_values),
        "current_density_max_abs_a_per_m2": max(abs(value) for value in current_values),
        "current_uniformity_relative_error": current_uniformity,
        "total_current_density_edge_values_a_per_m2": current_values,
        "minimum_carrier_density_per_m3": min(min(n_values), min(p_values)),
        "low_injection_ratio": _low_injection_ratio(
            state, equilibrium, mesh, spec, base
        ),
        "peak_electric_field_abs_v_per_m": max(
            abs(value) for value in fields["electric_field"]["values"]
        ),
        "electric_field_edge_values_v_per_m": fields["electric_field"]["values"],
        "probes": {
            "positions_m": probes,
            "potential_v": [
                _node_probe(mesh, fields["potential"]["values"], position)
                for position in probes
            ],
            "electron_density_per_m3": [
                _node_probe(mesh, n_values, position) for position in probes
            ],
            "hole_density_per_m3": [
                _node_probe(mesh, p_values, position) for position in probes
            ],
            "electric_field_v_per_m": [
                _edge_probe(mesh, fields["electric_field"]["values"], position)
                for position in probes
            ],
        },
    }


def _summarise_run(
    run_id: str,
    bundle: dict[str, Any],
    report_biases: list[float],
    spec: dict[str, Any],
    base: dict[str, Any],
) -> dict[str, Any]:
    selected = _select_states(bundle)
    equilibrium = selected[_bias_key(0.0)]
    mesh = bundle["mesh"]
    x = [node[0] for node in mesh["nodes"]]
    return {
        "id": run_id,
        "node_count": len(x),
        "minimum_edge_length_m": min(
            right - left for left, right in zip(x, x[1:], strict=False)
        ),
        "maximum_edge_length_m": max(
            right - left for left, right in zip(x, x[1:], strict=False)
        ),
        "mesh_sha256": bundle["hashes"]["mesh_sha256"],
        "edge_partition_x_m": x,
        "states": [
            _state_summary(selected[_bias_key(bias)], equilibrium, mesh, spec, base)
            for bias in report_biases
        ],
    }


def _state_by_bias(run: dict[str, Any], bias: float) -> dict[str, Any]:
    matches = [
        state
        for state in run["states"]
        if _bias_key(state["bias_v"]) == _bias_key(bias)
    ]
    if len(matches) != 1:
        raise StudyValidationFailure(f"state-identity:{run['id']}:{bias:+.1f}V")
    return matches[0]


def _relative_difference(a: float, b: float, floor: float) -> float:
    return abs(a - b) / max(abs(a), abs(b), floor)


def _rms(values: list[float]) -> float:
    return math.sqrt(sum(value * value for value in values) / len(values))


def _piecewise_constant_value(
    partition: list[float], values: list[float], position: float
) -> float:
    index = max(
        0,
        min(len(values) - 1, bisect_right(partition, position) - 1),
    )
    return values[index]


def _overlap_relative_l2(
    partition_a: list[float],
    values_a: list[float],
    partition_b: list[float],
    values_b: list[float],
    floor: float,
) -> float:
    union = sorted(set([*partition_a, *partition_b]))
    difference_squared = 0.0
    norm_a_squared = 0.0
    norm_b_squared = 0.0
    for left, right in zip(union, union[1:], strict=False):
        midpoint = 0.5 * (left + right)
        a = _piecewise_constant_value(partition_a, values_a, midpoint)
        b = _piecewise_constant_value(partition_b, values_b, midpoint)
        width = right - left
        difference_squared += width * (a - b) ** 2
        norm_a_squared += width * a**2
        norm_b_squared += width * b**2
    return math.sqrt(difference_squared) / max(
        math.sqrt(norm_a_squared), math.sqrt(norm_b_squared), floor
    )


def _piecewise_integral(
    partition: list[float],
    values: list[float],
    lower: float,
    upper: float,
) -> float:
    clipped = [position for position in partition if lower < position < upper]
    integration_partition = [lower, *clipped, upper]
    integral = 0.0
    for left, right in zip(
        integration_partition, integration_partition[1:], strict=False
    ):
        midpoint = 0.5 * (left + right)
        integral += (right - left) * _piecewise_constant_value(
            partition, values, midpoint
        )
    return integral


def _compare_states(
    coarser_run: dict[str, Any],
    finer_run: dict[str, Any],
    coarser: dict[str, Any],
    finer: dict[str, Any],
    spec: dict[str, Any],
) -> dict[str, Any]:
    definitions = spec["observable_definitions"]
    current_floor = definitions["current_relative_difference"]["floor_a_per_m2"]
    carrier_floor = definitions["carrier_log_difference"]["positive_floor_per_m3"]
    a_probes = coarser["probes"]
    b_probes = finer["probes"]
    potential_error = max(
        abs(a - b)
        for a, b in zip(a_probes["potential_v"], b_probes["potential_v"], strict=True)
    )

    def log_error(field: str) -> float:
        return max(
            abs(math.log10(max(a, carrier_floor)) - math.log10(max(b, carrier_floor)))
            for a, b in zip(a_probes[field], b_probes[field], strict=True)
        )

    e_a = a_probes["electric_field_v_per_m"]
    e_b = b_probes["electric_field_v_per_m"]
    e_difference = [a - b for a, b in zip(e_a, e_b, strict=True)]
    comparison = {
        "coarser_id": coarser_run["id"],
        "finer_id": finer_run["id"],
        "bias_v": coarser["bias_v"],
        "terminal_current_relative_change": _relative_difference(
            coarser["through_current_density_a_per_m2"],
            finer["through_current_density_a_per_m2"],
            current_floor,
        ),
        "potential_probe_max_abs_v": potential_error,
        "electron_density_probe_max_abs_decades": log_error("electron_density_per_m3"),
        "hole_density_probe_max_abs_decades": log_error("hole_density_per_m3"),
    }
    if "electric_field_overlap_relative_l2" in definitions:
        overlap = definitions["electric_field_overlap_relative_l2"]
        comparison["electric_field_overlap_relative_l2"] = _overlap_relative_l2(
            coarser_run["edge_partition_x_m"],
            coarser["electric_field_edge_values_v_per_m"],
            finer_run["edge_partition_x_m"],
            finer["electric_field_edge_values_v_per_m"],
            overlap["floor_v_per_sqrt_m"],
        )
        voltage_drop = definitions["electric_field_voltage_drop"]
        changes = []
        for interval in voltage_drop["intervals"]:
            drop_a = _piecewise_integral(
                coarser_run["edge_partition_x_m"],
                coarser["electric_field_edge_values_v_per_m"],
                interval["x_min_m"],
                interval["x_max_m"],
            )
            drop_b = _piecewise_integral(
                finer_run["edge_partition_x_m"],
                finer["electric_field_edge_values_v_per_m"],
                interval["x_min_m"],
                interval["x_max_m"],
            )
            changes.append(
                _relative_difference(drop_a, drop_b, voltage_drop["floor_v"])
            )
        comparison["electric_field_voltage_drop_max_relative_change"] = max(changes)
    else:
        field_floor = definitions["electric_field_relative_rms_difference"][
            "floor_v_per_m"
        ]
        comparison["electric_field_probe_relative_rms"] = _rms(e_difference) / max(
            _rms(e_a), _rms(e_b), field_floor
        )
    return comparison


def _comparisons(
    coarser: dict[str, Any],
    finer: dict[str, Any],
    biases: list[float],
    spec: dict[str, Any],
) -> list[dict[str, Any]]:
    return [
        _compare_states(
            coarser,
            finer,
            _state_by_bias(coarser, bias),
            _state_by_bias(finer, bias),
            spec,
        )
        for bias in biases
    ]


def _asymptotic_indicators(
    mesh_runs: list[dict[str, Any]], biases: list[float], ratio: float
) -> list[dict[str, Any]]:
    coarse, medium, fine = mesh_runs
    indicators = []
    for bias in biases:
        values = [
            _state_by_bias(run, bias)["through_current_density_a_per_m2"]
            for run in mesh_runs
        ]
        coarse_medium = abs(values[0] - values[1])
        medium_fine = abs(values[1] - values[2])
        demonstrated = (
            coarse_medium > 0.0 and medium_fine > 0.0 and medium_fine < coarse_medium
        )
        estimated_order = (
            math.log(coarse_medium / medium_fine) / math.log(ratio)
            if demonstrated
            else None
        )
        indicators.append(
            {
                "observable": "through_terminal_current_density",
                "bias_v": bias,
                "coarse_medium_abs_difference_a_per_m2": coarse_medium,
                "medium_fine_abs_difference_a_per_m2": medium_fine,
                "estimated_order": estimated_order,
                "asymptotic_regime_demonstrated": demonstrated
                and estimated_order is not None
                and estimated_order > 0.0,
            }
        )
    return indicators


def _solver_input(
    spec_path: Path,
    config_id: str,
    mesh: dict[str, Any],
    tolerance: dict[str, Any],
    solve_order: list[float],
    cathode_bias: float,
) -> dict[str, Any]:
    return {
        "schema_version": "dc-solver-input/v0",
        "id": config_id,
        "study_path": str(spec_path.resolve().relative_to(ROOT)),
        "mesh": {
            "contact_spacing_m": mesh["contact_spacing_m"],
            "junction_spacing_m": mesh["junction_spacing_m"],
        },
        "nonlinear_tolerance": {
            "absolute_error": tolerance["absolute_error"],
            "relative_error": tolerance["relative_error"],
            "maximum_iterations": tolerance["maximum_iterations"],
        },
        "solve_order_v": solve_order,
        "cathode_bias_v": cathode_bias,
    }


def _run_solver(
    solver_input: dict[str, Any],
    output_dir: Path,
    raw_dir: Path,
    timeout_s: int,
) -> tuple[dict[str, Any], dict[str, Any], list[Path]]:
    config_id = solver_input["id"]
    input_path = output_dir / f"solver-input-{config_id}.json"
    log_path = output_dir / f"solver-{config_id}.log"
    raw_path = raw_dir / f"raw-{config_id}.json"
    write_json(input_path, solver_input)
    command = [
        sys.executable,
        "-m",
        "physics_visualisations.dc_study",
        "_solve",
        "--input",
        str(input_path),
        "--raw-output",
        str(raw_path),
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
            timeout=timeout_s,
        )
    except subprocess.TimeoutExpired as error:
        raise StudyContractError(
            f"solver-timeout:{config_id}:{timeout_s}s:{log_path}"
        ) from error
    if completed.returncode != 0:
        raise StudyContractError(
            f"solver-failed:{config_id}:exit={completed.returncode}:"
            f"log={log_path}:stderr={completed.stderr[-1000:]}"
        )
    if not raw_path.exists():
        raise StudyContractError(f"solver-output-missing:{config_id}")
    raw_bytes = raw_path.read_bytes()
    bundle = load_json(raw_path)
    solver = bundle["provenance"]["solver"]
    metadata = {
        "id": config_id,
        "input_sha256": sha256_bytes(input_path.read_bytes()),
        "raw_output_sha256": sha256_bytes(raw_bytes),
        "raw_output_bytes": len(raw_bytes),
        "solver_log_sha256": sha256_bytes(log_path.read_bytes()),
        "solver": {
            "name": solver["name"],
            "version": solver["version"],
            "numeric_precision": solver["numeric_precision"],
            "direct_solver": solver["direct_solver"],
            "math_libraries": solver["math_libraries"],
        },
        "process_timeout_s": timeout_s,
        "thread_count": 1,
    }
    return bundle, metadata, [input_path, log_path]


def _scientific_hash_payload(result: dict[str, Any]) -> dict[str, Any]:
    return {
        "mesh_runs": result["mesh_runs"],
        "tolerance_runs": result["tolerance_runs"],
        "diagnostic_states": result["diagnostic_states"],
    }


def _comparison_hash_payload(result: dict[str, Any]) -> dict[str, Any]:
    return {
        "mesh_comparisons": result["mesh_comparisons"],
        "tolerance_comparisons": result["tolerance_comparisons"],
        "asymptotic_indicators": result["asymptotic_indicators"],
    }


def generate_study(spec_path: Path, output_dir: Path) -> None:
    """Run and validate the frozen study, writing a reproducible run bundle."""
    spec, spec_sha256 = load_study_spec(spec_path)
    base_path = ROOT / spec["base_benchmark"]["path"]
    base, base_sha256 = load_benchmark(base_path)
    output_dir.mkdir(parents=True, exist_ok=True)
    created_paths: list[Path] = []
    solver_runs: list[dict[str, Any]] = []
    timeout_s = spec["execution"]["solver_process_timeout_s"]
    sweep = spec["bias_sweep"]
    baseline_tolerance, tight_tolerance = spec["nonlinear_tolerance_refinement"][
        "levels"
    ]
    mesh_levels = spec["mesh_refinement"]["levels"]

    with tempfile.TemporaryDirectory(prefix="dc-study-raw-", dir=output_dir) as raw:
        raw_dir = Path(raw)
        mesh_runs = []
        medium_bundle: dict[str, Any] | None = None
        for mesh in mesh_levels:
            config_id = f"mesh-{mesh['id']}-baseline"
            solver_input = _solver_input(
                spec_path,
                config_id,
                mesh,
                baseline_tolerance,
                sweep["accepted_solve_order_v"],
                sweep["cathode_bias_v"],
            )
            bundle, metadata, paths = _run_solver(
                solver_input, output_dir, raw_dir, timeout_s
            )
            created_paths.extend(paths)
            solver_runs.append(metadata)
            run = _summarise_run(
                mesh["id"], bundle, sweep["accepted_biases_v"], spec, base
            )
            run["contact_spacing_m"] = mesh["contact_spacing_m"]
            run["junction_spacing_m"] = mesh["junction_spacing_m"]
            mesh_runs.append(run)
            if mesh["id"] == spec["nonlinear_tolerance_refinement"]["mesh_level"]:
                medium_bundle = bundle
        if medium_bundle is None:
            raise StudyContractError("tolerance mesh level did not run")

        tolerance_runs = [
            _summarise_run(
                "baseline", medium_bundle, sweep["accepted_biases_v"], spec, base
            )
        ]
        tolerance_runs[0]["absolute_error"] = baseline_tolerance["absolute_error"]
        tolerance_runs[0]["relative_error"] = baseline_tolerance["relative_error"]
        tight_mesh = next(
            mesh
            for mesh in mesh_levels
            if mesh["id"] == spec["nonlinear_tolerance_refinement"]["mesh_level"]
        )
        tight_input = _solver_input(
            spec_path,
            "tolerance-medium-tight",
            tight_mesh,
            tight_tolerance,
            sweep["accepted_solve_order_v"],
            sweep["cathode_bias_v"],
        )
        tight_bundle, metadata, paths = _run_solver(
            tight_input, output_dir, raw_dir, timeout_s
        )
        created_paths.extend(paths)
        solver_runs.append(metadata)
        tight_run = _summarise_run(
            "tight", tight_bundle, sweep["accepted_biases_v"], spec, base
        )
        tight_run["absolute_error"] = tight_tolerance["absolute_error"]
        tight_run["relative_error"] = tight_tolerance["relative_error"]
        tolerance_runs.append(tight_run)

        diagnostic_states = []
        medium_mesh = tight_mesh
        for path_spec in sweep["diagnostic_paths"]:
            solver_input = _solver_input(
                spec_path,
                f"diagnostic-{path_spec['id']}",
                medium_mesh,
                baseline_tolerance,
                path_spec["solve_order_v"],
                sweep["cathode_bias_v"],
            )
            bundle, metadata, paths = _run_solver(
                solver_input, output_dir, raw_dir, timeout_s
            )
            created_paths.extend(paths)
            solver_runs.append(metadata)
            diagnostic_run = _summarise_run(
                path_spec["id"],
                bundle,
                path_spec["report_biases_v"],
                spec,
                base,
            )
            for state in diagnostic_run["states"]:
                state["disposition"] = "excluded"
                state["reason"] = path_spec["reason"]
                state["diagnostic_path"] = path_spec["id"]
                diagnostic_states.append(state)

    nonzero_biases = [bias for bias in sweep["accepted_biases_v"] if bias != 0.0]
    mesh_by_id = {run["id"]: run for run in mesh_runs}
    mesh_comparisons = []
    for coarser_id, finer_id in spec["mesh_refinement"]["comparison_pairs"]:
        mesh_comparisons.extend(
            _comparisons(
                mesh_by_id[coarser_id],
                mesh_by_id[finer_id],
                nonzero_biases,
                spec,
            )
        )
    tolerance_comparisons = _comparisons(
        tolerance_runs[0],
        tolerance_runs[1],
        spec["nonlinear_tolerance_refinement"]["comparison_biases_v"],
        spec,
    )
    result = {
        "$schema": "../../schemas/dc-study-result.schema.json",
        "schema_version": "dc-study-result/v0",
        "study": {"id": spec["id"], "sha256": spec_sha256},
        "base_benchmark": {"id": base["id"], "sha256": base_sha256},
        "provenance": {
            "producer": "physics-visualisations",
            "canonical_command": spec["execution"]["canonical_command"],
            "solver": "DEVSIM",
            "solver_version": base["solver"]["required_version"],
            "raw_outputs": (
                "content hashes retained in solver_runs; full temporary field "
                "bundles are regenerated from frozen solver inputs"
            ),
            "validity_claim": spec["validity_claim"],
        },
        "observable_definitions": spec["observable_definitions"],
        "mesh_runs": mesh_runs,
        "tolerance_runs": tolerance_runs,
        "diagnostic_states": diagnostic_states,
        "mesh_comparisons": mesh_comparisons,
        "tolerance_comparisons": tolerance_comparisons,
        "asymptotic_indicators": _asymptotic_indicators(
            mesh_runs, nonzero_biases, spec["mesh_refinement"]["refinement_ratio"]
        ),
        "solver_runs": solver_runs,
        "hashes": {
            "scientific_data_sha256": "",
            "comparison_data_sha256": "",
        },
        "validation": {
            "status": "pending",
            "report_sha256": None,
            "gates": [],
            "warnings": [],
        },
    }
    result["hashes"]["scientific_data_sha256"] = sha256_json(
        _scientific_hash_payload(result)
    )
    result["hashes"]["comparison_data_sha256"] = sha256_json(
        _comparison_hash_payload(result)
    )
    Draft202012Validator(load_json(RESULT_SCHEMA)).validate(result)
    raw_result_path = output_dir / "raw-study-result.json"
    write_json(raw_result_path, result)
    created_paths.append(raw_result_path)

    report = evaluate_study_result(result, spec)
    report_path = output_dir / "validation-report.json"
    write_json(report_path, report)
    created_paths.append(report_path)
    final = copy.deepcopy(result)
    final["validation"] = {
        "status": report["status"],
        "report_sha256": sha256_bytes(report_path.read_bytes()),
        "gates": report["gates"],
        "warnings": report["warnings"],
    }
    final_path = output_dir / "study-result.json"
    Draft202012Validator(load_json(RESULT_SCHEMA)).validate(final)
    write_json(final_path, final)
    created_paths.append(final_path)

    environment_path = output_dir / "environment.json"
    environment = {
        "schema_version": "study-environment/v0",
        "python_version": platform.python_version(),
        "python_implementation": platform.python_implementation(),
        "platform": platform.platform(),
        "thread_count": 1,
        "solver_process_timeout_s": timeout_s,
        "devsim": solver_runs[0]["solver"],
        "lockfiles": {"uv.lock": sha256_bytes((ROOT / "uv.lock").read_bytes())},
        "canonical_command": spec["execution"]["canonical_command"],
    }
    write_json(environment_path, environment)
    created_paths.append(environment_path)

    checksum_path = output_dir / "SHA256SUMS"
    checksum_lines = [
        f"{hashlib.sha256(path.read_bytes()).hexdigest()}  {path.name}"
        for path in sorted(created_paths, key=lambda item: item.name)
    ]
    checksum_path.write_text("\n".join(checksum_lines) + "\n", encoding="utf-8")
    print(f"{report['status']}: {final_path}")
    if report["status"] != "accepted":
        failed_ids = [gate["id"] for gate in report["gates"] if not gate["passed"]]
        raise StudyValidationFailure("; ".join(failed_ids))


def _gate(gate_id: str, observed: float, threshold: float, unit: str) -> dict[str, Any]:
    return {
        "id": gate_id,
        "passed": bool(observed <= threshold),
        "observed": float(observed),
        "threshold": float(threshold),
        "comparison": "<=",
        "unit": unit,
    }


def _pending_result(result: dict[str, Any]) -> dict[str, Any]:
    pending = copy.deepcopy(result)
    pending["validation"] = {
        "status": "pending",
        "report_sha256": None,
        "gates": [],
        "warnings": [],
    }
    return pending


def _assert_close(label: str, stored: float, recomputed: float) -> None:
    if not math.isclose(stored, recomputed, rel_tol=1e-14, abs_tol=1e-30):
        raise StudyValidationFailure(f"{label}: stored metric differs from probes")


def _recomputed_low_injection(
    state: dict[str, Any],
    equilibrium: dict[str, Any],
    base: dict[str, Any],
    spec: dict[str, Any],
) -> float:
    probes = state["probes"]
    eq_probes = equilibrium["probes"]
    positions = probes["positions_m"]
    low_positions = spec["observable_definitions"]["low_injection_bulk_probes_m"]

    def index_of(position: float) -> int:
        matches = [index for index, value in enumerate(positions) if value == position]
        if len(matches) != 1:
            raise StudyValidationFailure("low-injection-probe-grid")
        return matches[0]

    p_index = index_of(low_positions["p_region_electron_density"])
    n_index = index_of(low_positions["n_region_hole_density"])
    electron_excess = max(
        probes["electron_density_per_m3"][p_index]
        - eq_probes["electron_density_per_m3"][p_index],
        0.0,
    )
    hole_excess = max(
        probes["hole_density_per_m3"][n_index]
        - eq_probes["hole_density_per_m3"][n_index],
        0.0,
    )
    return max(
        electron_excess / base["doping"]["acceptor_density_per_m3"],
        hole_excess / base["doping"]["donor_density_per_m3"],
    )


def evaluate_study_result(
    result: dict[str, Any], spec: dict[str, Any]
) -> dict[str, Any]:
    """Independently recompute every frozen gate and return an honest report."""
    Draft202012Validator(load_json(RESULT_SCHEMA)).validate(result)
    base_path = ROOT / spec["base_benchmark"]["path"]
    base, base_sha256 = load_benchmark(base_path)
    if result["study"] != {"id": spec["id"], "sha256": sha256_json(spec)}:
        raise StudyValidationFailure("study-identity-or-hash")
    if result["base_benchmark"] != {"id": base["id"], "sha256": base_sha256}:
        raise StudyValidationFailure("base-benchmark-identity-or-hash")
    if result["observable_definitions"] != spec["observable_definitions"]:
        raise StudyValidationFailure("observable-definitions")
    if result["hashes"]["scientific_data_sha256"] != sha256_json(
        _scientific_hash_payload(result)
    ):
        raise StudyValidationFailure("scientific-data-hash")
    if result["hashes"]["comparison_data_sha256"] != sha256_json(
        _comparison_hash_payload(result)
    ):
        raise StudyValidationFailure("comparison-data-hash")

    expected_biases = spec["bias_sweep"]["accepted_biases_v"]
    if [run["id"] for run in result["mesh_runs"]] != ["coarse", "medium", "fine"]:
        raise StudyValidationFailure("mesh-level-identity")
    if [run["id"] for run in result["tolerance_runs"]] != ["baseline", "tight"]:
        raise StudyValidationFailure("tolerance-level-identity")
    for run in [*result["mesh_runs"], *result["tolerance_runs"]]:
        if [state["bias_v"] for state in run["states"]] != expected_biases:
            raise StudyValidationFailure(f"bias-grid:{run['id']}")
        partition = run["edge_partition_x_m"]
        if run["node_count"] != len(partition):
            raise StudyValidationFailure(f"edge-partition-node-count:{run['id']}")
        if not all(
            right > left for left, right in zip(partition, partition[1:], strict=False)
        ):
            raise StudyValidationFailure(f"edge-partition-orientation:{run['id']}")
        for state in run["states"]:
            expected_edge_count = len(partition) - 1
            if len(state["electric_field_edge_values_v_per_m"]) != expected_edge_count:
                raise StudyValidationFailure(f"electric-field-edge-count:{run['id']}")
            if (
                len(state["total_current_density_edge_values_a_per_m2"])
                != expected_edge_count
            ):
                raise StudyValidationFailure(f"total-current-edge-count:{run['id']}")
    diagnostic_contract = {
        _bias_key(bias): {
            "diagnostic_path": path["id"],
            "reason": path["reason"],
            "disposition": path["disposition"],
        }
        for path in spec["bias_sweep"]["diagnostic_paths"]
        for bias in path["report_biases_v"]
    }
    diagnostic_expected = set(diagnostic_contract)
    observed_diagnostics = {
        _bias_key(state["bias_v"]) for state in result["diagnostic_states"]
    }
    if observed_diagnostics != diagnostic_expected:
        raise StudyValidationFailure("diagnostic-bias-grid")
    if any(state["disposition"] != "excluded" for state in result["diagnostic_states"]):
        raise StudyValidationFailure("diagnostic-disposition")
    for state in result["diagnostic_states"]:
        contract = diagnostic_contract[_bias_key(state["bias_v"])]
        if any(state[name] != value for name, value in contract.items()):
            raise StudyValidationFailure("diagnostic-contract")

    expected_solver_ids = {
        "mesh-coarse-baseline",
        "mesh-medium-baseline",
        "mesh-fine-baseline",
        "tolerance-medium-tight",
        *{
            f"diagnostic-{path['id']}"
            for path in spec["bias_sweep"]["diagnostic_paths"]
        },
    }
    if {run["id"] for run in result["solver_runs"]} != expected_solver_ids:
        raise StudyValidationFailure("solver-run-identity")
    for solver_run in result["solver_runs"]:
        if solver_run["solver"]["version"] != base["solver"]["required_version"]:
            raise StudyValidationFailure("solver-version")
        if solver_run["solver"]["numeric_precision"] != "extended":
            raise StudyValidationFailure("solver-precision")
        if solver_run["thread_count"] != spec["execution"]["thread_count"]:
            raise StudyValidationFailure("solver-thread-count")
        if (
            solver_run["process_timeout_s"]
            != spec["execution"]["solver_process_timeout_s"]
        ):
            raise StudyValidationFailure("solver-process-timeout")

    thresholds = spec["acceptance"]
    definitions = spec["observable_definitions"]
    gates: list[dict[str, Any]] = []
    for run in [*result["mesh_runs"], *result["tolerance_runs"]]:
        equilibrium = _state_by_bias(run, 0.0)
        for state in run["states"]:
            label = f"{run['id']}:{state['bias_v']:+.1f}V"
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
            gates.append(
                {
                    "id": f"positive-carriers:{label}",
                    "passed": bool(
                        state["minimum_carrier_density_per_m3"]
                        > thresholds["positive_carrier_minimum_per_m3"]
                    ),
                    "observed": state["minimum_carrier_density_per_m3"],
                    "threshold": thresholds["positive_carrier_minimum_per_m3"],
                    "comparison": ">=",
                    "unit": "m^-3",
                }
            )
            low_injection = _recomputed_low_injection(state, equilibrium, base, spec)
            _assert_close(
                f"low-injection:{label}", state["low_injection_ratio"], low_injection
            )
            gates.append(
                _gate(
                    f"low-injection:{label}",
                    low_injection,
                    thresholds["low_injection_ratio"],
                    "minority-excess/dopant-density",
                )
            )
            anode = state["terminals"]["anode_outward_current_density_a_per_m2"]
            cathode = state["terminals"]["cathode_outward_current_density_a_per_m2"]
            terminal_floor = definitions["terminal_balance"]["floor_a_per_m2"]
            current_values = state["total_current_density_edge_values_a_per_m2"]
            current_minimum = min(current_values)
            current_maximum = max(current_values)
            current_max_abs = max(abs(value) for value in current_values)
            _assert_close(
                f"current-minimum:{label}",
                state["current_density_min_a_per_m2"],
                current_minimum,
            )
            _assert_close(
                f"current-maximum:{label}",
                state["current_density_max_a_per_m2"],
                current_maximum,
            )
            _assert_close(
                f"current-maximum-absolute:{label}",
                state["current_density_max_abs_a_per_m2"],
                current_max_abs,
            )
            if state["bias_v"] == 0.0:
                gates.append(
                    _gate(
                        f"equilibrium-zero-current:{label}",
                        current_max_abs,
                        thresholds["equilibrium_current_density_abs_a_per_m2"],
                        "A/m^2",
                    )
                )
            else:
                terminal_balance = abs(anode + cathode) / max(
                    abs(anode), abs(cathode), terminal_floor
                )
                gates.append(
                    _gate(
                        f"terminal-balance:{label}",
                        terminal_balance,
                        thresholds["terminal_balance_relative_error"],
                        "relative",
                    )
                )
                current_scale = max(
                    current_max_abs,
                    definitions["current_relative_difference"]["floor_a_per_m2"],
                )
                uniformity = (current_maximum - current_minimum) / current_scale
                _assert_close(
                    f"current-uniformity:{label}",
                    state["current_uniformity_relative_error"],
                    uniformity,
                )
                gates.append(
                    _gate(
                        f"current-uniformity:{label}",
                        uniformity,
                        thresholds["current_uniformity_relative_error"],
                        "relative",
                    )
                )

    mesh_by_id = {run["id"]: run for run in result["mesh_runs"]}
    expected_mesh_comparisons = []
    nonzero_biases = [bias for bias in expected_biases if bias != 0.0]
    for coarser_id, finer_id in spec["mesh_refinement"]["comparison_pairs"]:
        expected_mesh_comparisons.extend(
            _comparisons(
                mesh_by_id[coarser_id],
                mesh_by_id[finer_id],
                nonzero_biases,
                spec,
            )
        )
    if len(expected_mesh_comparisons) != len(result["mesh_comparisons"]):
        raise StudyValidationFailure("mesh-comparison-count")
    for stored, recomputed in zip(
        result["mesh_comparisons"], expected_mesh_comparisons, strict=True
    ):
        label = f"{stored['coarser_id']}-{stored['finer_id']}:{stored['bias_v']:+.1f}V"
        for metric in _comparison_metric_names(spec):
            metric_label = metric.replace("_", "-")
            _assert_close(
                f"mesh-{metric_label}:{label}", stored[metric], recomputed[metric]
            )
        gates.extend(_comparison_gates(stored, thresholds, "mesh", label, spec))

    tolerance_by_id = {run["id"]: run for run in result["tolerance_runs"]}
    expected_tolerance = _comparisons(
        tolerance_by_id["baseline"],
        tolerance_by_id["tight"],
        spec["nonlinear_tolerance_refinement"]["comparison_biases_v"],
        spec,
    )
    if len(expected_tolerance) != len(result["tolerance_comparisons"]):
        raise StudyValidationFailure("tolerance-comparison-count")
    for stored, recomputed in zip(
        result["tolerance_comparisons"], expected_tolerance, strict=True
    ):
        label = f"baseline-tight:{stored['bias_v']:+.1f}V"
        for metric in _comparison_metric_names(spec):
            metric_label = metric.replace("_", "-")
            _assert_close(
                f"tolerance-{metric_label}:{label}", stored[metric], recomputed[metric]
            )
        gates.extend(_comparison_gates(stored, thresholds, "tolerance", label, spec))

    expected_asymptotic = _asymptotic_indicators(
        result["mesh_runs"],
        nonzero_biases,
        spec["mesh_refinement"]["refinement_ratio"],
    )
    if result["asymptotic_indicators"] != expected_asymptotic:
        raise StudyValidationFailure("asymptotic-indicator-recomputation")

    failures = [gate["id"] for gate in gates if not gate["passed"]]
    non_asymptotic = [
        indicator
        for indicator in result["asymptotic_indicators"]
        if not indicator["asymptotic_regime_demonstrated"]
    ]
    warnings = [
        "Independent ChargeTransport.jl/VoronoiFVM.jl agreement is not part of "
        "this study and remains required for the full 1D milestone."
    ]
    if non_asymptotic:
        biases = ", ".join(f"{item['bias_v']:+.1f} V" for item in non_asymptotic)
        warnings.append(
            "Three-level terminal-current differences did not demonstrate a "
            "positive asymptotic indicator at "
            + biases
            + "; no convergence order is claimed."
        )
    report = {
        "$schema": "../../schemas/validation-report.schema.json",
        "schema_version": "validation-report/v0",
        "benchmark_id": spec["id"],
        "input_bundle_sha256": sha256_json(_pending_result(result)),
        "status": "rejected" if failures else "accepted",
        "gates": gates,
        "warnings": warnings,
    }
    Draft202012Validator(load_json(VALIDATION_SCHEMA)).validate(report)
    return report


def validate_study_result(
    result: dict[str, Any], spec: dict[str, Any]
) -> dict[str, Any]:
    """Return an accepted report or raise with every failed named gate."""
    report = evaluate_study_result(result, spec)
    failures = [gate["id"] for gate in report["gates"] if not gate["passed"]]
    if failures:
        raise StudyValidationFailure("; ".join(failures))
    return report


def _comparison_gates(
    comparison: dict[str, Any],
    thresholds: dict[str, Any],
    prefix: str,
    label: str,
    spec: dict[str, Any],
) -> list[dict[str, Any]]:
    carrier_error = max(
        comparison["electron_density_probe_max_abs_decades"],
        comparison["hole_density_probe_max_abs_decades"],
    )
    gates = [
        _gate(
            f"{prefix}-terminal-current:{label}",
            comparison["terminal_current_relative_change"],
            thresholds[f"{prefix}_terminal_current_relative_change"],
            "relative",
        ),
        _gate(
            f"{prefix}-potential-probes:{label}",
            comparison["potential_probe_max_abs_v"],
            thresholds[f"{prefix}_potential_probe_max_abs_v"],
            "V",
        ),
        _gate(
            f"{prefix}-carrier-probes:{label}",
            carrier_error,
            thresholds[f"{prefix}_carrier_probe_max_abs_decades"],
            "decades",
        ),
    ]
    if "electric_field_overlap_relative_l2" in spec["observable_definitions"]:
        gates.extend(
            [
                _gate(
                    f"{prefix}-electric-field-overlap-l2:{label}",
                    comparison["electric_field_overlap_relative_l2"],
                    thresholds[f"{prefix}_electric_field_overlap_relative_l2"],
                    "relative-l2",
                ),
                _gate(
                    f"{prefix}-electric-field-voltage-drop:{label}",
                    comparison["electric_field_voltage_drop_max_relative_change"],
                    thresholds[f"{prefix}_electric_field_voltage_drop_relative_change"],
                    "relative",
                ),
            ]
        )
    else:
        gates.append(
            _gate(
                f"{prefix}-electric-field-probes:{label}",
                comparison["electric_field_probe_relative_rms"],
                thresholds[f"{prefix}_electric_field_probe_relative_rms"],
                "relative-rms",
            )
        )
    return gates


def _comparison_metric_names(spec: dict[str, Any]) -> list[str]:
    names = [
        "terminal_current_relative_change",
        "potential_probe_max_abs_v",
        "electron_density_probe_max_abs_decades",
        "hole_density_probe_max_abs_decades",
    ]
    if "electric_field_overlap_relative_l2" in spec["observable_definitions"]:
        names.extend(
            [
                "electric_field_overlap_relative_l2",
                "electric_field_voltage_drop_max_relative_change",
            ]
        )
    else:
        names.append("electric_field_probe_relative_rms")
    return names


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="physics-vis-dc-study")
    commands = parser.add_subparsers(dest="command", required=True)
    generate = commands.add_parser("generate")
    generate.add_argument("--study", type=Path, required=True)
    generate.add_argument("--output-dir", type=Path, required=True)
    worker = commands.add_parser("_solve")
    worker.add_argument("--input", type=Path, required=True)
    worker.add_argument("--raw-output", type=Path, required=True)
    worker.add_argument("--log", type=Path, required=True)
    validate = commands.add_parser("validate")
    validate.add_argument("--study", type=Path, required=True)
    validate.add_argument("--input", type=Path, required=True)
    return parser


def main() -> None:
    args = _parser().parse_args()
    if args.command == "generate":
        generate_study(args.study, args.output_dir)
        return
    if args.command == "_solve":
        _worker(args.input, args.raw_output, args.log)
        return
    if args.command == "validate":
        spec, _ = load_study_spec(args.study)
        report = validate_study_result(load_json(args.input), spec)
        print(f"{report['status']}: {len(report['gates'])} gates")
        return
    raise AssertionError(f"unhandled command {args.command}")


if __name__ == "__main__":
    main()
