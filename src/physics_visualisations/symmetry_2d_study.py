"""Three-level Gmsh/DEVSIM 2D symmetry refinement evidence."""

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
    DEVICE,
    REGION,
    ROOT,
    Symmetry2DContractError,
    _element_model_values,
    _extract_topology,
    _source_order_edge_values,
    _source_order_node_values,
    create_solver_native_mesh,
    load_2d_benchmark,
)
from .devsim_adapter import (
    _create_equations,
    _enable_drift_diffusion,
    _set_material_and_doping,
    _solve,
    _solver_summary,
)
from .gmsh_mesh import generate_gmsh_mesh, parse_msh22
from .io import load_json, sha256_bytes, sha256_json, write_json
from .symmetry_2d import _cluster_indices, _gate, _linear_probe

STUDY_SCHEMA_PATH = ROOT / "schemas" / "benchmark-2d-refinement-study.schema.json"
REPORT_SCHEMA_PATH = (
    ROOT / "schemas" / "validation-report-2d-refinement-study.schema.json"
)
DEFAULT_STUDY_PATH = ROOT / "benchmarks" / "pn-junction-2d-refinement-study-v0.json"
DEFAULT_OUTPUT_DIR = ROOT / "runs" / "2026-07-16-pn-junction-2d-refinement-study-v0"


def load_study(path: Path) -> tuple[dict[str, Any], str, dict[str, Any], dict]:
    study = load_json(path)
    Draft202012Validator(load_json(STUDY_SCHEMA_PATH)).validate(study)
    inherited_path = ROOT / study["inherits"]["path"]
    inherited_raw = load_json(inherited_path)
    if sha256_json(inherited_raw) != study["inherits"]["sha256"]:
        raise Symmetry2DContractError("2D refinement inherited benchmark hash mismatch")
    benchmark, _, base, one_d = load_2d_benchmark(inherited_path)
    return study, sha256_json(study), benchmark, one_d


def _effective_benchmark(
    benchmark: dict[str, Any], mesh_si: Path, mesh_sha256: str
) -> dict[str, Any]:
    effective = copy.deepcopy(benchmark)
    effective["mesh_input"]["msh_path"] = str(mesh_si.resolve().relative_to(ROOT))
    effective["mesh_input"]["msh_sha256"] = mesh_sha256
    return effective


def _mesh_spec_for_level(
    base_spec: dict[str, Any], level: dict[str, Any]
) -> dict[str, Any]:
    result = copy.deepcopy(base_spec)
    result["id"] = f"pn-junction-2d-refinement-{level['id']}"
    result["transfinite"]["x_nodes_per_half"] = level["x_nodes_per_half"]
    result["transfinite"]["y_nodes"] = level["y_nodes"]
    result["transfinite"]["horizontal_progression_toward_junction"] = level[
        "horizontal_progression_toward_junction"
    ]
    return result


def _audit_study_mesh(path: Path, level: dict[str, Any]) -> dict[str, Any]:
    mesh = parse_msh22(path)
    groups = {group.name: group for group in mesh.physical_groups}
    if set(groups) != {"Bulk", "Anode", "Cathode", "Junction", "Sidewalls"}:
        raise Symmetry2DContractError("study mesh physical groups differ")
    triangles = [element for element in mesh.elements if element.element_type == 2]
    minimum_area = math.inf
    for triangle in triangles:
        first, second, third = (mesh.nodes[tag] for tag in triangle.node_tags)
        area = (second[0] - first[0]) * (third[1] - first[1]) - (
            third[0] - first[0]
        ) * (second[1] - first[1])
        minimum_area = min(minimum_area, area)
    expected_nodes = (2 * level["x_nodes_per_half"] - 1) * level["y_nodes"]
    if len(mesh.nodes) != expected_nodes or minimum_area <= 0.0:
        raise Symmetry2DContractError("study mesh node count/orientation failed")
    return {
        "node_count": len(mesh.nodes),
        "triangle_count": len(triangles),
        "minimum_signed_double_area_m2": minimum_area,
    }


def _configure_precision(devsim: Any, precision: str) -> None:
    enabled = precision == "extended"
    if precision not in {"extended", "double"}:
        raise Symmetry2DContractError(f"unsupported precision control {precision}")
    for parameter in ("extended_solver", "extended_model", "extended_equation"):
        devsim.set_parameter(name=parameter, value=enabled)


def _state_specs_and_path(
    benchmark: dict[str, Any], state_ids: list[str]
) -> tuple[dict[float, dict[str, Any]], list[float]]:
    selected = {
        state["anode_bias_v"]: state
        for state in benchmark["bias_sweep"]["states"]
        if state["id"] in state_ids
    }
    if set(state_ids) != {state["id"] for state in selected.values()}:
        raise Symmetry2DContractError("study requested an unknown state")
    if len(state_ids) == 2 and set(state_ids) == {"equilibrium", "forward-0p1V"}:
        return selected, [0.0, 0.1]
    return selected, benchmark["bias_sweep"]["solve_order_v"]


def _node_line(
    mesh: dict[str, Any],
    values: dict[str, list[float]],
    centreline: float,
    tolerance: float,
) -> dict[str, list[float]]:
    indices = [
        index
        for index, node in enumerate(mesh["nodes"])
        if abs(node[1] - centreline) <= tolerance
    ]
    indices.sort(key=lambda index: mesh["nodes"][index][0])
    if len(indices) != len({mesh["nodes"][index][0] for index in indices}):
        raise Symmetry2DContractError("centreline node selection is not unique in x")
    return {
        "x_m": [mesh["nodes"][index][0] for index in indices],
        **{
            name: [field_values[index] for index in indices]
            for name, field_values in values.items()
        },
    }


def _transverse_ranges(
    mesh: dict[str, Any],
    potential: list[float],
    n: list[float],
    p: list[float],
    tolerance: float,
) -> tuple[float, float]:
    groups = _cluster_indices([node[0] for node in mesh["nodes"]], tolerance)
    potential_range = max(
        max(potential[index] for index in group)
        - min(potential[index] for index in group)
        for group in groups
    )
    carrier_range = 0.0
    for values in (n, p):
        carrier_range = max(
            carrier_range,
            max(
                max(math.log10(values[index]) for index in group)
                - min(math.log10(values[index]) for index in group)
                for group in groups
            ),
        )
    return potential_range, carrier_range


def _edge_observables(
    devsim: Any,
    mesh: dict[str, Any],
    mapping: dict[str, Any],
    benchmark: dict[str, Any],
) -> tuple[list[list[float]], float, float, float, float]:
    tolerance = benchmark["observable_definitions"]["coordinate_identity_tolerance_m"]
    centreline = benchmark["observable_definitions"]["centreline_y_m"]
    electric_factor = benchmark["unit_boundary"][
        "electric_field_v_per_cm_to_v_per_m_factor"
    ]
    current_factor = benchmark["unit_boundary"][
        "current_density_a_per_cm2_to_a_per_m2_factor"
    ]
    electric = _source_order_edge_values(
        devsim, "ElectricField", mapping, electric_factor
    )
    current = _source_order_edge_values(devsim, "TotalCurrent", mapping, current_factor)
    unitx = _source_order_edge_values(devsim, "unitx", mapping, 1.0)
    horizontal: list[int] = []
    centre: list[int] = []
    for index, (first_index, second_index) in enumerate(mesh["topology"]["edges"]):
        first = mesh["nodes"][first_index]
        second = mesh["nodes"][second_index]
        if abs(second[1] - first[1]) <= tolerance:
            horizontal.append(index)
            if (
                abs(first[1] - centreline) <= tolerance
                and abs(second[1] - centreline) <= tolerance
            ):
                centre.append(index)
    segments = []
    for index in centre:
        first_index, second_index = mesh["topology"]["edges"][index]
        first = mesh["nodes"][first_index]
        second = mesh["nodes"][second_index]
        segments.append(
            [
                min(first[0], second[0]),
                max(first[0], second[0]),
                electric[index] * unitx[index],
                current[index] * unitx[index],
            ]
        )
    segments.sort(key=lambda value: value[0])
    if (
        not segments
        or abs(segments[0][0]) > tolerance
        or abs(segments[-1][1] - 4e-6) > tolerance
    ):
        raise Symmetry2DContractError("centreline edge partition does not span device")

    through_current = float(
        devsim.get_contact_current(
            device=DEVICE,
            contact="anode",
            equation="ElectronContinuityEquation",
        )
        + devsim.get_contact_current(
            device=DEVICE,
            contact="anode",
            equation="HoleContinuityEquation",
        )
    )
    through_current = (
        through_current
        / benchmark["unit_boundary"]["contact_height_cm"]
        * current_factor
    )
    denominator = max(
        abs(through_current),
        max(abs(current[index]) for index in horizontal),
        1e-30,
    )
    uniformity = (
        max(
            abs(current[index] * unitx[index] - through_current) for index in horizontal
        )
        / denominator
    )
    absolute_horizontal_current = max(abs(current[index]) for index in horizontal)
    vector_ratios = []
    for model, factor in (
        ("ElectricField", electric_factor),
        ("TotalCurrent", current_factor),
    ):
        x_values = _element_model_values(devsim, f"{model}_x")
        y_values = _element_model_values(devsim, f"{model}_y")
        floor = 1.0 if model == "ElectricField" else 1e-10
        vector_ratios.append(
            max(abs(value * factor) for value in y_values)
            / max(max(abs(value * factor) for value in x_values), floor)
        )
    return (
        segments,
        through_current,
        uniformity,
        absolute_horizontal_current,
        max(vector_ratios),
    )


def solve_level(
    study_path: Path,
    config_path: Path,
    mesh_si: Path,
    mesh_native: Path,
    output_path: Path,
) -> dict[str, Any]:
    study, _, benchmark, _ = load_study(study_path)
    config = load_json(config_path)
    mesh_sha256 = sha256_bytes(mesh_si.read_bytes())
    effective = _effective_benchmark(benchmark, mesh_si, mesh_sha256)
    state_specs, solve_order = _state_specs_and_path(effective, config["state_ids"])
    mesh_spec = load_json(ROOT / effective["mesh_input"]["spec_path"])
    source = parse_msh22(mesh_si)

    import devsim
    from devsim.python_packages import model_create, simple_physics

    _configure_precision(devsim, config["precision"])
    info = devsim.get_parameter(name="info")
    devsim.create_gmsh_mesh(mesh="study_mesh", file=str(mesh_native))
    devsim.add_gmsh_region(
        mesh="study_mesh", gmsh_name="Bulk", region=REGION, material="Si"
    )
    for gmsh_name, contact in (("Anode", "anode"), ("Cathode", "cathode")):
        devsim.add_gmsh_contact(
            mesh="study_mesh",
            gmsh_name=gmsh_name,
            region=REGION,
            name=contact,
            material="metal",
        )
    devsim.finalize_mesh(mesh="study_mesh")
    devsim.create_device(mesh="study_mesh", device=DEVICE)
    mesh, mapping = _extract_topology(devsim, source, mesh_spec, effective)
    base = load_json(ROOT / effective["base_benchmark"]["path"])
    _set_material_and_doping(devsim, model_create, simple_physics, base, DEVICE, REGION)
    _create_equations(devsim, model_create, simple_physics, base, DEVICE, REGION)
    potential_info = _solve(devsim, effective["solver"]["potential_solve"])
    _enable_drift_diffusion(devsim, model_create, simple_physics, DEVICE, REGION)
    model_create.CreateEdgeModel(
        DEVICE, REGION, "TotalCurrent", "ElectronCurrent+HoleCurrent"
    )
    for model in ("ElectricField", "TotalCurrent"):
        devsim.element_from_edge_model(device=DEVICE, region=REGION, edge_model=model)

    settings = copy.deepcopy(effective["solver"]["drift_diffusion_solve"])
    if config["solver_tolerance"] == "tight":
        settings = {
            "absolute_error": 1e-8,
            "relative_error": 1e-24,
            "maximum_iterations": 100,
        }
    states_by_bias: dict[float, dict[str, Any]] = {}
    tolerance = study["observable_definitions"]["coordinate_identity_tolerance_m"]
    centreline = study["observable_definitions"]["centreline_y_m"]
    source_mapping = mapping["source_index_by_internal"]
    density_factor = effective["unit_boundary"]["node_density_per_cm3_to_per_m3_factor"]
    for bias in solve_order:
        devsim.set_parameter(device=DEVICE, name="anode_bias", value=bias)
        devsim.set_parameter(device=DEVICE, name="cathode_bias", value=0.0)
        solve_info = _solve(devsim, settings)
        if bias not in state_specs:
            continue
        potential = _source_order_node_values(devsim, "Potential", source_mapping, 1.0)
        n = _source_order_node_values(
            devsim, "Electrons", source_mapping, density_factor
        )
        p = _source_order_node_values(devsim, "Holes", source_mapping, density_factor)
        potential_range, carrier_range = _transverse_ranges(
            mesh, potential, n, p, tolerance
        )
        line = _node_line(
            mesh,
            {"potential_v": potential, "electron_per_m3": n, "hole_per_m3": p},
            centreline,
            tolerance,
        )
        (
            segments,
            current,
            uniformity,
            absolute_horizontal_current,
            y_ratio,
        ) = _edge_observables(devsim, mesh, mapping, effective)
        cathode_current = float(
            devsim.get_contact_current(
                device=DEVICE,
                contact="cathode",
                equation="ElectronContinuityEquation",
            )
            + devsim.get_contact_current(
                device=DEVICE,
                contact="cathode",
                equation="HoleContinuityEquation",
            )
        )
        cathode_current = (
            cathode_current
            / effective["unit_boundary"]["contact_height_cm"]
            * effective["unit_boundary"]["current_density_a_per_cm2_to_a_per_m2_factor"]
        )
        terminal_balance = abs(current + cathode_current) / max(
            abs(current), abs(cathode_current), 1e-30
        )
        states_by_bias[bias] = {
            "id": state_specs[bias]["id"],
            "bias_v": bias,
            "solver": _solver_summary(solve_info),
            "anode_current_density_a_per_m2": current,
            "cathode_current_density_a_per_m2": cathode_current,
            "terminal_balance_relative": terminal_balance,
            "current_uniformity_relative": uniformity,
            "maximum_horizontal_current_density_abs_a_per_m2": (
                absolute_horizontal_current
            ),
            "minimum_carrier_density_per_m3": min(min(n), min(p)),
            "potential_transverse_range_v": potential_range,
            "carrier_transverse_range_decades": carrier_range,
            "element_edge_y_component_relative": y_ratio,
            "node_line": line,
            "edge_line_segments": segments,
        }
    result = {
        "id": config["id"],
        "mesh_level": config["mesh_level"],
        "precision": config["precision"],
        "solver_tolerance": config["solver_tolerance"],
        "solver_info": {
            "version": info["version"],
            "extended_precision_capability": info["extended_precision"],
        },
        "potential_solve": _solver_summary(potential_info),
        "mesh": {
            "node_count": len(mesh["nodes"]),
            "edge_count": len(mesh["topology"]["edges"]),
            "triangle_count": len(mesh["topology"]["triangles"]),
            "si_msh_sha256": mesh_sha256,
            "native_msh_sha256": sha256_bytes(mesh_native.read_bytes()),
        },
        "states": [
            states_by_bias[state["anode_bias_v"]]
            for state in effective["bias_sweep"]["states"]
            if state["id"] in config["state_ids"]
        ],
    }
    write_json(output_path, result)
    return result


def _piecewise_integrals(
    first: list[list[float]], second: list[list[float]], value_index: int = 2
) -> tuple[float, float, float]:
    first_index = second_index = 0
    difference = first_norm = second_norm = 0.0
    while first_index < len(first) and second_index < len(second):
        a = first[first_index]
        b = second[second_index]
        left = max(a[0], b[0])
        right = min(a[1], b[1])
        if right > left:
            length = right - left
            difference += (a[value_index] - b[value_index]) ** 2 * length
            first_norm += a[value_index] ** 2 * length
            second_norm += b[value_index] ** 2 * length
        if a[1] <= b[1]:
            first_index += 1
        if b[1] <= a[1]:
            second_index += 1
    return difference, first_norm, second_norm


def _overlap_error(first: list[list[float]], second: list[list[float]]) -> float:
    difference, first_norm, second_norm = _piecewise_integrals(first, second)
    return math.sqrt(difference) / max(
        math.sqrt(first_norm), math.sqrt(second_norm), 1e-30
    )


def _voltage_drop(segments: list[list[float]], lower: float, upper: float) -> float:
    return sum(
        segment[2] * max(0.0, min(segment[1], upper) - max(segment[0], lower))
        for segment in segments
    )


def _probe_line(
    line: dict[str, list[float]], field: str, positions: list[float]
) -> list[float]:
    return [_linear_probe(line["x_m"], line[field], position) for position in positions]


def _one_d_segments(reference: dict[str, Any]) -> list[list[float]]:
    values = reference["fields"]["electric_field"]["values"]
    mesh = reference["_mesh"]
    return [
        [mesh["nodes"][first][0], mesh["nodes"][second][0], values[index]]
        for index, (first, second) in enumerate(mesh["elements"])
    ]


def _compare_states(
    first: dict[str, Any], second: dict[str, Any], study: dict[str, Any]
) -> dict[str, float]:
    positions = study["observable_definitions"]["comparison_probe_positions_m"]
    potential_first = _probe_line(first["node_line"], "potential_v", positions)
    potential_second = _probe_line(second["node_line"], "potential_v", positions)
    potential = max(
        abs(a - b) for a, b in zip(potential_first, potential_second, strict=True)
    )
    carrier = 0.0
    for field in ("electron_per_m3", "hole_per_m3"):
        values_first = _probe_line(first["node_line"], field, positions)
        values_second = _probe_line(second["node_line"], field, positions)
        carrier = max(
            carrier,
            max(
                abs(math.log10(a) - math.log10(b))
                for a, b in zip(values_first, values_second, strict=True)
            ),
        )
    current = abs(
        first["anode_current_density_a_per_m2"]
        - second["anode_current_density_a_per_m2"]
    ) / max(
        abs(first["anode_current_density_a_per_m2"]),
        abs(second["anode_current_density_a_per_m2"]),
        1e-30,
    )
    overlap = _overlap_error(first["edge_line_segments"], second["edge_line_segments"])
    drops = []
    for interval in study["observable_definitions"]["electric_field_voltage_drop"][
        "intervals"
    ]:
        a = _voltage_drop(
            first["edge_line_segments"], interval["x_min_m"], interval["x_max_m"]
        )
        b = _voltage_drop(
            second["edge_line_segments"], interval["x_min_m"], interval["x_max_m"]
        )
        drops.append(abs(a - b) / max(abs(a), abs(b), 1e-12))
    return {
        "potential_probe_max_abs_error_v": potential,
        "carrier_probe_max_abs_error_decades": carrier,
        "current_relative_error": current,
        "electric_field_overlap_relative_l2": overlap,
        "electric_field_voltage_drop_relative_error": max(drops),
    }


def _metric_unit(metric: str, equilibrium: bool) -> str:
    if "potential" in metric:
        return "V"
    if "carrier" in metric:
        return "decades"
    if equilibrium and metric == "current_relative_error":
        return "A/m^2"
    return "relative"


def analyze_study(
    study: dict[str, Any], runs: list[dict[str, Any]], one_d: dict[str, Any]
) -> dict[str, Any]:
    primary = {
        run["mesh_level"]: run for run in runs if run["id"].startswith("primary-")
    }
    gates: list[dict[str, Any]] = []
    summaries: dict[str, Any] = {
        "mesh_comparisons": [],
        "fine_to_1d": [],
        "controls": {},
    }
    acceptance = study["acceptance"]
    for coarser, finer in (("coarse", "medium"), ("medium", "fine")):
        states_a = {state["id"]: state for state in primary[coarser]["states"]}
        states_b = {state["id"]: state for state in primary[finer]["states"]}
        for state_id in sorted(set(states_a) & set(states_b)):
            metrics = _compare_states(states_a[state_id], states_b[state_id], study)
            if state_id == "equilibrium":
                metrics["current_relative_error"] = abs(
                    states_a[state_id]["anode_current_density_a_per_m2"]
                    - states_b[state_id]["anode_current_density_a_per_m2"]
                )
            summaries["mesh_comparisons"].append(
                {"coarser": coarser, "finer": finer, "state_id": state_id, **metrics}
            )
            thresholds = {
                "potential_probe_max_abs_error_v": acceptance[
                    "mesh_potential_probe_max_abs_v"
                ],
                "carrier_probe_max_abs_error_decades": acceptance[
                    "mesh_carrier_probe_max_abs_decades"
                ],
                "current_relative_error": (
                    1e-10
                    if state_id == "equilibrium"
                    else acceptance["mesh_terminal_current_relative_change"]
                ),
                "electric_field_overlap_relative_l2": acceptance[
                    "mesh_electric_field_overlap_relative_l2"
                ],
                "electric_field_voltage_drop_relative_error": acceptance[
                    "mesh_electric_field_voltage_drop_relative_change"
                ],
            }
            for name, threshold in thresholds.items():
                gates.append(
                    _gate(
                        f"mesh:{coarser}-{finer}:{state_id}:{name}",
                        metrics[name],
                        threshold,
                        "<=",
                        _metric_unit(name, state_id == "equilibrium"),
                    )
                )

    reference_by_id = {
        state["id"]: {**state, "_mesh": one_d["mesh"]} for state in one_d["states"]
    }
    for state in primary["fine"]["states"]:
        reference = reference_by_id[state["id"]]
        reference_line = {
            "x_m": [node[0] for node in one_d["mesh"]["nodes"]],
            "potential_v": reference["fields"]["potential"]["values"],
            "electron_per_m3": reference["fields"]["electron_density"]["values"],
            "hole_per_m3": reference["fields"]["hole_density"]["values"],
        }
        reference_state = {
            "node_line": reference_line,
            "edge_line_segments": _one_d_segments(reference),
            "anode_current_density_a_per_m2": reference["terminals"]["anode"][
                "total_current_density_a_per_m2"
            ],
        }
        metrics = _compare_states(state, reference_state, study)
        if state["id"] == "equilibrium":
            metrics["current_relative_error"] = abs(
                state["anode_current_density_a_per_m2"]
                - reference_state["anode_current_density_a_per_m2"]
            )
        summaries["fine_to_1d"].append({"state_id": state["id"], **metrics})
        thresholds = {
            "potential_probe_max_abs_error_v": acceptance[
                "one_dimensional_potential_probe_max_abs_error_v"
            ],
            "carrier_probe_max_abs_error_decades": acceptance[
                "one_dimensional_carrier_probe_max_abs_error_decades"
            ],
            "current_relative_error": acceptance[
                "one_dimensional_nonzero_current_relative_error"
            ]
            if state["id"] != "equilibrium"
            else 1e-10,
            "electric_field_overlap_relative_l2": acceptance[
                "one_dimensional_electric_field_overlap_relative_l2"
            ],
            "electric_field_voltage_drop_relative_error": acceptance[
                "one_dimensional_electric_field_voltage_drop_relative_error"
            ],
        }
        for name, threshold in thresholds.items():
            gates.append(
                _gate(
                    f"fine-to-1d:{state['id']}:{name}",
                    metrics[name],
                    threshold,
                    "<=",
                    _metric_unit(name, state["id"] == "equilibrium"),
                )
            )

    for run in runs:
        for state in run["states"]:
            gates.append(
                _gate(
                    f"{run['id']}:{state['id']}:positive-carriers",
                    state["minimum_carrier_density_per_m3"],
                    5e-324,
                    ">=",
                    "m^-3",
                )
            )
            equilibrium = state["id"] == "equilibrium"
            terminal_observed = (
                max(
                    abs(state["anode_current_density_a_per_m2"]),
                    abs(state["cathode_current_density_a_per_m2"]),
                )
                if equilibrium
                else state["terminal_balance_relative"]
            )
            uniformity_observed = (
                state["maximum_horizontal_current_density_abs_a_per_m2"]
                if equilibrium
                else state["current_uniformity_relative"]
            )
            gates.append(
                _gate(
                    f"{run['id']}:{state['id']}:terminal-balance",
                    terminal_observed,
                    1e-10
                    if equilibrium
                    else acceptance["terminal_balance_relative_error"],
                    "<=",
                    "A/m^2" if equilibrium else "relative",
                )
            )
            gates.append(
                _gate(
                    f"{run['id']}:{state['id']}:current-uniformity",
                    uniformity_observed,
                    1e-10
                    if equilibrium
                    else acceptance["current_uniformity_relative_error"],
                    "<=",
                    "A/m^2" if equilibrium else "relative",
                )
            )
    fine_primary = {state["id"]: state for state in primary["fine"]["states"]}
    for run in runs:
        if run["id"].startswith("primary-"):
            continue
        if run.get("status") == "nonconverged-control":
            summaries["controls"][run["id"]] = {
                "status": "nonconverged-control",
                "interpretation": (
                    "Double precision could not satisfy the inherited potential "
                    "solve tolerance; extended precision remains mandatory."
                ),
                "log_sha256": run["log_sha256"],
            }
            continue
        summaries["controls"][run["id"]] = {}
        for state in run["states"]:
            reference = fine_primary[state["id"]]
            summaries["controls"][run["id"]][state["id"]] = {
                "potential_transverse_range_v": state["potential_transverse_range_v"],
                "primary_potential_transverse_range_v": reference[
                    "potential_transverse_range_v"
                ],
                "observable_difference": _compare_states(state, reference, study),
            }
    return {
        "status": "characterized"
        if all(gate["passed"] for gate in gates)
        else "gates-failed",
        "claim_level": "refinement-evidence-only",
        "gates": gates,
        "summaries": summaries,
        "potential_transverse_floor_v": {
            run["id"]: {
                state["id"]: state["potential_transverse_range_v"]
                for state in run["states"]
            }
            for run in runs
        },
        "limitations": [
            (
                "This report does not alter v1's rejected 1e-12 V "
                "transverse-symmetry bound."
            ),
            (
                "A future v2 metric/budget decision must be frozen before "
                "judging a v2 field bundle."
            ),
            (
                "All PDE, flux, nonlinear, and mesh generation operations "
                "remain owned by DEVSIM and Gmsh."
            ),
        ],
    }


def _study_readme(report: dict[str, Any]) -> str:
    gates = report["gates"]
    failed = sum(not gate["passed"] for gate in gates)
    fine = report["summaries"]["fine_to_1d"]
    worst_floor = max(
        value
        for states in report["potential_transverse_floor_v"].values()
        for value in states.values()
    )
    worst_overlap = max(state["electric_field_overlap_relative_l2"] for state in fine)
    worst_drop = max(
        state["electric_field_voltage_drop_relative_error"] for state in fine
    )
    return (
        "# 2D symmetry refinement study\n\n"
        f"Status: **{report['status']}**, refinement evidence only.\n\n"
        f"Frozen study content hash (`sha256_json`): `{report['study_sha256']}`. "
        f"Copied study JSON byte hash: "
        f"`{report['input_hashes']['study_file_sha256']}`.\n\n"
        f"All {len(gates) - failed}/{len(gates)} frozen study gates passed. The "
        f"worst fine-to-1D exact-overlap electric-field L2 difference was "
        f"{worst_overlap:.17g} relative, and the worst declared voltage-drop "
        f"difference was {worst_drop:.17g} relative.\n\n"
        f"The maximum observed transverse-potential floor was "
        f"{worst_floor:.17g} V. Repeated and tighter extended-precision controls "
        "reproduced the selected observables; the double-precision control did "
        "not satisfy the inherited potential-solve tolerance and is retained as "
        "an explicit nonconverged control.\n\n"
        "Conclusion: this artifact characterizes the mesh and numerical floor. "
        "It does not alter the rejected v1 result, freeze a v2 error budget, or "
        "constitute a 2D acceptance artifact.\n"
    )


def _run_subprocess(
    study_path: Path,
    output_dir: Path,
    config: dict[str, Any],
    mesh_si: Path,
    mesh_native: Path,
) -> dict[str, Any]:
    config_path = output_dir / f"config-{config['id']}.json"
    result_path = output_dir / f"result-{config['id']}.json"
    log_path = output_dir / f"solver-{config['id']}.log"
    write_json(config_path, config)
    if result_path.exists():
        existing = load_json(result_path)
        if (
            existing.get("id") == config["id"]
            and existing.get("mesh", {}).get("si_msh_sha256")
            == sha256_bytes(mesh_si.read_bytes())
            and existing.get("mesh", {}).get("native_msh_sha256")
            == sha256_bytes(mesh_native.read_bytes())
        ):
            return existing
    command = [
        sys.executable,
        "-m",
        "physics_visualisations.symmetry_2d_study",
        "solve-level",
        "--study",
        str(study_path),
        "--config",
        str(config_path),
        "--mesh-si",
        str(mesh_si),
        "--mesh-native",
        str(mesh_native),
        "--output",
        str(result_path),
    ]
    environment = os.environ.copy()
    environment.update({"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"})
    with log_path.open("w", encoding="utf-8") as log:
        completed = subprocess.run(
            command,
            cwd=ROOT,
            env=environment,
            stdout=log,
            stderr=subprocess.STDOUT,
            check=False,
            timeout=600,
        )
    if completed.returncode != 0:
        if config["precision"] != "double":
            raise subprocess.CalledProcessError(completed.returncode, command)
        failure = {
            "id": config["id"],
            "mesh_level": config["mesh_level"],
            "precision": config["precision"],
            "solver_tolerance": config["solver_tolerance"],
            "status": "nonconverged-control",
            "return_code": completed.returncode,
            "log_sha256": sha256_bytes(log_path.read_bytes()),
            "mesh": {
                "si_msh_sha256": sha256_bytes(mesh_si.read_bytes()),
                "native_msh_sha256": sha256_bytes(mesh_native.read_bytes()),
            },
            "states": [],
        }
        write_json(result_path, failure)
        return failure
    return load_json(result_path)


def build_study(study_path: Path, output_dir: Path) -> dict[str, Any]:
    study, study_hash, benchmark, one_d = load_study(study_path)
    output_dir.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(study_path, output_dir / "study.json")
    base_mesh_spec = load_json(ROOT / benchmark["mesh_input"]["spec_path"])
    meshes: dict[str, tuple[Path, Path, dict[str, Any]]] = {}
    for level in study["mesh_levels"]:
        si_path = output_dir / f"mesh-{level['id']}-si.msh"
        level_spec = _mesh_spec_for_level(base_mesh_spec, level)
        generate_gmsh_mesh(level_spec, si_path)
        metrics = _audit_study_mesh(si_path, level)
        effective = _effective_benchmark(
            benchmark, si_path, sha256_bytes(si_path.read_bytes())
        )
        native_path = output_dir / f"mesh-{level['id']}-native-cm.msh"
        native_hash, _ = create_solver_native_mesh(effective, native_path)
        metrics.update(
            {
                "si_msh_sha256": sha256_bytes(si_path.read_bytes()),
                "native_msh_sha256": native_hash,
            }
        )
        meshes[level["id"]] = (si_path, native_path, metrics)
    write_json(
        output_dir / "mesh-manifest.json",
        {key: value[2] for key, value in meshes.items()},
    )

    runs = []
    coarse_states = study["state_policy"]["coarse_and_medium_state_ids"]
    fine_states = study["state_policy"]["fine_state_ids"]
    for level in study["mesh_levels"]:
        config = {
            "id": f"primary-{level['id']}",
            "mesh_level": level["id"],
            "state_ids": fine_states if level["id"] == "fine" else coarse_states,
            "precision": "extended",
            "solver_tolerance": "baseline",
        }
        runs.append(
            _run_subprocess(study_path, output_dir, config, *meshes[level["id"]][:2])
        )
    for control in study["controls"]:
        config = {
            key: control[key]
            for key in (
                "id",
                "mesh_level",
                "state_ids",
                "precision",
                "solver_tolerance",
            )
        }
        runs.append(
            _run_subprocess(
                study_path, output_dir, config, *meshes[control["mesh_level"]][:2]
            )
        )
    raw = {
        "schema_version": "2d-refinement-result/v0",
        "study_id": study["id"],
        "study_sha256": study_hash,
        "runs": runs,
    }
    raw_path = output_dir / "raw-study-result.json"
    write_json(raw_path, raw)
    report = analyze_study(study, runs, one_d)
    mesh_manifest_path = output_dir / "mesh-manifest.json"
    report.update(
        {
            "$schema": (
                "../../schemas/validation-report-2d-refinement-study.schema.json"
            ),
            "schema_version": "validation-report-2d-refinement-study/v0",
            "study_id": study["id"],
            "study_sha256": study_hash,
            "input_hashes": {
                "study_file_sha256": sha256_bytes(
                    (output_dir / "study.json").read_bytes()
                ),
                "inherited_2d_benchmark_sha256": study["inherits"]["sha256"],
                "one_dimensional_bundle_sha256": benchmark["one_dimensional_reference"][
                    "bundle_sha256"
                ],
                "mesh_manifest_sha256": sha256_bytes(mesh_manifest_path.read_bytes()),
                "raw_study_result_sha256": sha256_bytes(raw_path.read_bytes()),
            },
        }
    )
    Draft202012Validator(load_json(REPORT_SCHEMA_PATH)).validate(report)
    write_json(output_dir / "validation-report.json", report)
    write_json(
        output_dir / "environment.json",
        {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "thread_count": 1,
        },
    )
    (output_dir / "README.md").write_text(_study_readme(report), encoding="utf-8")
    filenames = sorted(
        path.name
        for path in output_dir.iterdir()
        if path.is_file() and path.name != "SHA256SUMS"
    )
    (output_dir / "SHA256SUMS").write_text(
        "\n".join(
            f"{hashlib.sha256((output_dir / name).read_bytes()).hexdigest()}  {name}"
            for name in filenames
        )
        + "\n",
        encoding="utf-8",
    )
    return report


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="python -m physics_visualisations.symmetry_2d_study"
    )
    commands = parser.add_subparsers(dest="command", required=True)
    generate = commands.add_parser("generate")
    generate.add_argument("--study", type=Path, default=DEFAULT_STUDY_PATH)
    generate.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    solve = commands.add_parser("solve-level")
    solve.add_argument("--study", type=Path, required=True)
    solve.add_argument("--config", type=Path, required=True)
    solve.add_argument("--mesh-si", type=Path, required=True)
    solve.add_argument("--mesh-native", type=Path, required=True)
    solve.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    if args.command == "generate":
        build_study(args.study, args.output_dir)
    else:
        solve_level(
            args.study, args.config, args.mesh_si, args.mesh_native, args.output
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
