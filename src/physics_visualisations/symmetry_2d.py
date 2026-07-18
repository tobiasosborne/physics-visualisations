"""Generate and independently validate the frozen 2D symmetry tracer."""

from __future__ import annotations

import argparse
import bisect
import copy
import hashlib
import importlib.metadata
import math
import platform
import shutil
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
from .io import load_json, sha256_bytes, sha256_json, write_json

FIELD_BUNDLE_SCHEMA_PATH = ROOT / "schemas" / "field-bundle-v1.schema.json"
REPORT_SCHEMA_PATH = ROOT / "schemas" / "validation-report-2d-symmetry.schema.json"
DEFAULT_BENCHMARK_PATH = ROOT / "benchmarks" / "pn-junction-2d-symmetry-v1.json"
DEFAULT_OUTPUT_DIR = ROOT / "runs" / "2026-07-16-pn-junction-2d-symmetry-v1"


def _gate(
    gate_id: str,
    observed: float,
    threshold: float,
    comparison: str,
    unit: str,
) -> dict[str, Any]:
    if not math.isfinite(observed) or not math.isfinite(threshold):
        passed = False
    elif comparison == "<=":
        passed = observed <= threshold
    elif comparison == ">=":
        passed = observed >= threshold
    elif comparison == "==":
        passed = observed == threshold
    else:
        raise Symmetry2DContractError(f"unknown gate comparison {comparison}")
    return {
        "id": gate_id,
        "passed": passed,
        "observed": observed,
        "threshold": threshold,
        "comparison": comparison,
        "unit": unit,
    }


def _identity_gate(gate_id: str, matches: bool) -> dict[str, Any]:
    return _gate(gate_id, 1.0 if matches else 0.0, 1.0, "==", "boolean")


def _solver_gates(
    state: dict[str, Any], acceptance: dict[str, Any]
) -> list[dict[str, Any]]:
    """Return the fail-loud solver gates for one exported state."""
    state_id = state["id"]
    return [
        _identity_gate(
            f"{state_id}:solver-converged",
            bool(state["solver"]["converged"]),
        ),
        _gate(
            f"{state_id}:solver-final-relative-error",
            state["solver"]["final_relative_error"],
            acceptance["solver_final_relative_error"],
            "<=",
            "relative",
        ),
    ]


def _cluster_indices(values: list[float], tolerance: float) -> list[list[int]]:
    ordered = sorted(range(len(values)), key=values.__getitem__)
    groups: list[list[int]] = []
    group_reference = math.nan
    for index in ordered:
        if not groups or values[index] - group_reference > tolerance:
            groups.append([index])
            group_reference = values[index]
        else:
            groups[-1].append(index)
    return groups


def _node_row_groups(mesh: dict[str, Any], tolerance: float) -> list[list[int]]:
    return _cluster_indices([node[0] for node in mesh["nodes"]], tolerance)


def _edge_geometry(
    state: dict[str, Any], mesh: dict[str, Any]
) -> tuple[list[float], list[float], list[float], list[float]]:
    vectors = state["diagnostics"]["edge_unit_vectors"]
    unitx = [value[0] for value in vectors]
    unity = [value[1] for value in vectors]
    midpoint_x = []
    midpoint_y = []
    for first_index, second_index in mesh["topology"]["edges"]:
        first = mesh["nodes"][first_index]
        second = mesh["nodes"][second_index]
        midpoint_x.append(0.5 * (first[0] + second[0]))
        midpoint_y.append(0.5 * (first[1] + second[1]))
    return unitx, unity, midpoint_x, midpoint_y


def _field_contract_mismatches(
    bundle: dict[str, Any], benchmark: dict[str, Any]
) -> tuple[int, int, int, int]:
    expected = {
        "electron_density": ("node", "m^-3", ["value"]),
        "hole_density": ("node", "m^-3", ["value"]),
        "net_doping": ("node", "m^-3", ["value"]),
        "charge_density": ("node", "C/m^3", ["value"]),
        "potential": ("node", "V", ["value"]),
        "srh_recombination_rate": ("node", "m^-3*s^-1", ["value"]),
        "electric_field_edge_projection": ("edge", "V/m", ["tangent"]),
        "electron_current_density_edge_projection": (
            "edge",
            "A/m^2",
            ["tangent"],
        ),
        "hole_current_density_edge_projection": (
            "edge",
            "A/m^2",
            ["tangent"],
        ),
        "total_current_density_edge_projection": (
            "edge",
            "A/m^2",
            ["tangent"],
        ),
        "electric_field": ("element-edge", "V/m", ["x", "y"]),
        "electron_current_density": (
            "element-edge",
            "A/m^2",
            ["x", "y"],
        ),
        "hole_current_density": (
            "element-edge",
            "A/m^2",
            ["x", "y"],
        ),
        "total_current_density": (
            "element-edge",
            "A/m^2",
            ["x", "y"],
        ),
    }
    association_mismatches = 0
    unit_mismatches = 0
    component_mismatches = 0
    value_mismatches = 0
    node_count = len(bundle["mesh"]["nodes"])
    edge_count = len(bundle["mesh"]["topology"]["edges"])
    element_edge_count = sum(
        len(values) for values in bundle["mesh"]["topology"]["element_edges"]
    )
    expected_count = {
        "node": node_count,
        "edge": edge_count,
        "element-edge": element_edge_count,
    }
    for state in bundle["states"]:
        fields = state["fields"]
        if set(fields) != set(expected):
            value_mismatches += len(set(fields) ^ set(expected))
        for name, (association, unit, components) in expected.items():
            if name not in fields:
                continue
            field = fields[name]
            association_mismatches += field["association"] != association
            unit_mismatches += field["unit"] != unit
            component_mismatches += field["component_names"] != components
            values = field["values"]
            value_mismatches += field["value_count"] != len(values)
            value_mismatches += len(values) != expected_count[association]
            if components == ["x", "y"]:
                value_mismatches += any(
                    not isinstance(value, list) or len(value) != 2 for value in values
                )
                flattened = [component for value in values for component in value]
                mins = [min(value[index] for value in values) for index in range(2)]
                maxs = [max(value[index] for value in values) for index in range(2)]
            else:
                flattened = values
                mins = [min(values)]
                maxs = [max(values)]
            value_mismatches += any(
                not isinstance(value, (int, float)) or not math.isfinite(value)
                for value in flattened
            )
            value_mismatches += field["component_min"] != mins
            value_mismatches += field["component_max"] != maxs
    return (
        association_mismatches,
        unit_mismatches,
        component_mismatches,
        value_mismatches,
    )


def _topology_metrics(
    bundle: dict[str, Any], benchmark: dict[str, Any]
) -> tuple[dict[str, float], list[dict[str, Any]]]:
    mesh = bundle["mesh"]
    nodes = mesh["nodes"]
    triangles = mesh["topology"]["triangles"]
    minimum_area = math.inf
    invalid_indices = 0
    for triangle in triangles:
        invalid_indices += any(index >= len(nodes) for index in triangle)
        if any(index >= len(nodes) for index in triangle):
            continue
        first, second, third = (nodes[index] for index in triangle)
        double_area = (second[0] - first[0]) * (third[1] - first[1]) - (
            third[0] - first[0]
        ) * (second[1] - first[1])
        minimum_area = min(minimum_area, double_area)

    expected_boundaries = {
        "Anode": (2, 10),
        "Cathode": (3, 10),
        "Junction": (4, 10),
        "Sidewalls": (5, 536),
    }
    actual_boundaries = {
        boundary["name"]: (boundary["physical_tag"], len(boundary["indices"]))
        for boundary in mesh["boundaries"]
    }
    group_mismatches = int(actual_boundaries != expected_boundaries)
    group_mismatches += int(
        len(mesh["regions"]) != 1
        or mesh["regions"][0]["name"] != "Bulk"
        or mesh["regions"][0]["physical_tag"] != 1
        or len(mesh["regions"][0]["indices"]) != 5360
    )

    topology_hash = sha256_json(
        {
            "topology": mesh["topology"],
            "regions": mesh["regions"],
            "boundaries": mesh["boundaries"],
        }
    )
    gates = [
        _gate(
            "mesh-node-count",
            float(len(nodes)),
            2959.0,
            "==",
            "count",
        ),
        _gate(
            "mesh-edge-count",
            float(len(mesh["topology"]["edges"])),
            8318.0,
            "==",
            "count",
        ),
        _gate(
            "mesh-triangle-count",
            float(len(triangles)),
            5360.0,
            "==",
            "count",
        ),
        _gate(
            "mesh-triangle-orientation",
            minimum_area,
            5e-324,
            ">=",
            "m^2-signed-double-area",
        ),
        _gate(
            "mesh-index-bounds",
            float(invalid_indices),
            0.0,
            "==",
            "count",
        ),
        _gate(
            "mesh-physical-group-identity",
            float(group_mismatches),
            0.0,
            "==",
            "count",
        ),
        _identity_gate(
            "mesh-topology-content-hash",
            topology_hash == bundle["hashes"]["topology_sha256"],
        ),
        _identity_gate(
            "mesh-source-si-hash",
            bundle["hashes"]["source_mesh_si_sha256"]
            == benchmark["mesh_input"]["msh_sha256"],
        ),
    ]
    return {"minimum_signed_double_area_m2": minimum_area}, gates


def _transverse_node_metrics(
    state: dict[str, Any], mesh: dict[str, Any], benchmark: dict[str, Any]
) -> tuple[dict[str, float], list[dict[str, Any]]]:
    definitions = benchmark["observable_definitions"]
    acceptance = benchmark["acceptance"]
    groups = _node_row_groups(mesh, definitions["coordinate_identity_tolerance_m"])
    fields = state["fields"]

    potential_values = fields["potential"]["values"]
    potential_range = max(
        max(potential_values[index] for index in group)
        - min(potential_values[index] for index in group)
        for group in groups
    )
    carrier_range = 0.0
    for field_name in ("electron_density", "hole_density"):
        values = fields[field_name]["values"]
        carrier_range = max(
            carrier_range,
            max(
                max(math.log10(values[index]) for index in group)
                - min(math.log10(values[index]) for index in group)
                for group in groups
            ),
        )

    floor_by_field = {
        "net_doping": definitions["node_transverse_symmetry"]["field_floors"][
            "net_doping_per_m3"
        ],
        "charge_density": definitions["node_transverse_symmetry"]["field_floors"][
            "charge_density_c_per_m3"
        ],
        "srh_recombination_rate": definitions["node_transverse_symmetry"][
            "field_floors"
        ]["srh_rate_per_m3_s"],
    }
    signed_relative = 0.0
    for field_name, floor in floor_by_field.items():
        values = fields[field_name]["values"]
        denominator = max(max(abs(value) for value in values), floor)
        signed_relative = max(
            signed_relative,
            max(
                (
                    max(values[index] for index in group)
                    - min(values[index] for index in group)
                )
                / denominator
                for group in groups
            ),
        )
    metrics = {
        "potential_transverse_range_v": potential_range,
        "carrier_transverse_range_decades": carrier_range,
        "signed_node_field_transverse_relative_range": signed_relative,
    }
    prefix = state["id"]
    gates = [
        _gate(
            f"{prefix}:node-potential-transverse-symmetry",
            potential_range,
            acceptance["node_potential_transverse_range_v"],
            "<=",
            "V",
        ),
        _gate(
            f"{prefix}:node-carrier-transverse-symmetry",
            carrier_range,
            acceptance["node_carrier_transverse_range_decades"],
            "<=",
            "decades",
        ),
        _gate(
            f"{prefix}:node-signed-field-transverse-symmetry",
            signed_relative,
            acceptance["node_signed_field_transverse_relative_range"],
            "<=",
            "relative",
        ),
    ]
    return metrics, gates


def _edge_metrics(
    state: dict[str, Any], mesh: dict[str, Any], benchmark: dict[str, Any]
) -> tuple[dict[str, float], list[dict[str, Any]]]:
    definitions = benchmark["observable_definitions"]
    acceptance = benchmark["acceptance"]
    unitx, _, midpoint_x, _ = _edge_geometry(state, mesh)
    tolerance = definitions["coordinate_identity_tolerance_m"]
    horizontal = []
    for index, (first_index, second_index) in enumerate(mesh["topology"]["edges"]):
        first = mesh["nodes"][first_index]
        second = mesh["nodes"][second_index]
        if abs(second[1] - first[1]) <= tolerance:
            horizontal.append(index)
    x_groups_local = _cluster_indices(
        [midpoint_x[index] for index in horizontal],
        tolerance,
    )
    x_groups = [[horizontal[index] for index in group] for group in x_groups_local]
    floor_by_field = {
        "electric_field_edge_projection": definitions[
            "horizontal_edge_transverse_symmetry"
        ]["field_floors"]["electric_field_v_per_m"],
        "electron_current_density_edge_projection": definitions[
            "horizontal_edge_transverse_symmetry"
        ]["field_floors"]["current_density_a_per_m2"],
        "hole_current_density_edge_projection": definitions[
            "horizontal_edge_transverse_symmetry"
        ]["field_floors"]["current_density_a_per_m2"],
        "total_current_density_edge_projection": definitions[
            "horizontal_edge_transverse_symmetry"
        ]["field_floors"]["current_density_a_per_m2"],
    }
    horizontal_transverse = 0.0
    for field_name, floor in floor_by_field.items():
        raw = state["fields"][field_name]["values"]
        plus_x = [
            value * direction for value, direction in zip(raw, unitx, strict=True)
        ]
        denominator = max(max(abs(plus_x[index]) for index in horizontal), floor)
        horizontal_transverse = max(
            horizontal_transverse,
            max(
                (
                    max(plus_x[index] for index in group)
                    - min(plus_x[index] for index in group)
                )
                / denominator
                for group in x_groups
            ),
        )

    vector_floor = {
        "electric_field": definitions["element_edge_y_component"]["field_floors"][
            "electric_field_v_per_m"
        ],
        "electron_current_density": definitions["element_edge_y_component"][
            "field_floors"
        ]["current_density_a_per_m2"],
        "hole_current_density": definitions["element_edge_y_component"]["field_floors"][
            "current_density_a_per_m2"
        ],
        "total_current_density": definitions["element_edge_y_component"][
            "field_floors"
        ]["current_density_a_per_m2"],
    }
    y_component_relative = 0.0
    for field_name, floor in vector_floor.items():
        values = state["fields"][field_name]["values"]
        denominator = max(max(abs(value[0]) for value in values), floor)
        y_component_relative = max(
            y_component_relative,
            max(abs(value[1]) for value in values) / denominator,
        )

    current_raw = state["fields"]["total_current_density_edge_projection"]["values"]
    current_x = [current_raw[index] * unitx[index] for index in horizontal]
    through_current = state["terminals"]["anode"]["total_current_density_a_per_m2"]
    if state["id"] == "equilibrium":
        uniformity = max(abs(value) for value in current_x)
        uniformity_threshold = acceptance["equilibrium_current_density_abs_a_per_m2"]
        uniformity_unit = "A/m^2"
    else:
        floor = definitions["nonzero_current_uniformity"]["floor_a_per_m2"]
        denominator = max(
            abs(through_current), max(abs(value) for value in current_x), floor
        )
        uniformity = (
            max(abs(value - through_current) for value in current_x) / denominator
        )
        uniformity_threshold = acceptance["current_uniformity_relative_error"]
        uniformity_unit = "relative"

    metrics = {
        "horizontal_edge_transverse_relative_range": horizontal_transverse,
        "element_edge_y_component_relative": y_component_relative,
        "current_uniformity": uniformity,
    }
    prefix = state["id"]
    gates = [
        _gate(
            f"{prefix}:horizontal-edge-transverse-symmetry",
            horizontal_transverse,
            acceptance["horizontal_edge_transverse_relative_range"],
            "<=",
            "relative",
        ),
        _gate(
            f"{prefix}:element-edge-y-component",
            y_component_relative,
            acceptance["element_edge_y_component_relative"],
            "<=",
            "relative",
        ),
        _gate(
            f"{prefix}:current-uniformity",
            uniformity,
            uniformity_threshold,
            "<=",
            uniformity_unit,
        ),
    ]
    return metrics, gates


def _linear_probe(xs: list[float], values: list[float], position: float) -> float:
    upper = bisect.bisect_left(xs, position)
    if upper < len(xs) and xs[upper] == position:
        return values[upper]
    if upper == 0 or upper == len(xs):
        raise Symmetry2DContractError("node probe lies outside its mesh")
    lower = upper - 1
    weight = (position - xs[lower]) / (xs[upper] - xs[lower])
    return values[lower] * (1.0 - weight) + values[upper] * weight


def _node_probes_2d(
    state: dict[str, Any],
    mesh: dict[str, Any],
    field_name: str,
    positions: list[float],
    centreline: float,
    tolerance: float,
) -> list[float]:
    indices = [
        index
        for index, node in enumerate(mesh["nodes"])
        if abs(node[1] - centreline) <= tolerance
    ]
    indices.sort(key=lambda index: mesh["nodes"][index][0])
    xs = [mesh["nodes"][index][0] for index in indices]
    values = [state["fields"][field_name]["values"][index] for index in indices]
    return [_linear_probe(xs, values, position) for position in positions]


def _node_probes_1d(
    state: dict[str, Any],
    mesh: dict[str, Any],
    field_name: str,
    positions: list[float],
) -> list[float]:
    xs = [node[0] for node in mesh["nodes"]]
    values = state["fields"][field_name]["values"]
    return [_linear_probe(xs, values, position) for position in positions]


def _edge_probes_2d(
    state: dict[str, Any],
    mesh: dict[str, Any],
    field_name: str,
    positions: list[float],
    centreline: float,
    tolerance: float,
) -> list[float]:
    unitx, _, _, _ = _edge_geometry(state, mesh)
    candidates = []
    for index, (first_index, second_index) in enumerate(mesh["topology"]["edges"]):
        first = mesh["nodes"][first_index]
        second = mesh["nodes"][second_index]
        if (
            abs(second[1] - first[1]) <= tolerance
            and abs(first[1] - centreline) <= tolerance
            and abs(second[1] - centreline) <= tolerance
        ):
            candidates.append(
                (min(first[0], second[0]), max(first[0], second[0]), index)
            )
    raw = state["fields"][field_name]["values"]
    result = []
    for position in positions:
        containing = [
            item
            for item in candidates
            if item[0] - tolerance <= position <= item[1] + tolerance
        ]
        if not containing:
            raise Symmetry2DContractError("2D edge probe lies outside centreline edges")
        containing.sort(key=lambda item: (item[1] - item[0], item[0]))
        edge_index = containing[0][2]
        result.append(raw[edge_index] * unitx[edge_index])
    return result


def _edge_probes_1d(
    state: dict[str, Any],
    mesh: dict[str, Any],
    field_name: str,
    positions: list[float],
) -> list[float]:
    values = state["fields"][field_name]["values"]
    result = []
    for position in positions:
        containing = []
        for index, (first_index, second_index) in enumerate(mesh["elements"]):
            first = mesh["nodes"][first_index][0]
            second = mesh["nodes"][second_index][0]
            if first <= position <= second:
                containing.append((second - first, index))
        if not containing:
            raise Symmetry2DContractError("1D edge probe lies outside mesh")
        containing.sort()
        result.append(values[containing[0][1]])
    return result


def _cross_dimensional_metrics(
    state: dict[str, Any],
    reference_state: dict[str, Any],
    mesh: dict[str, Any],
    reference_mesh: dict[str, Any],
    benchmark: dict[str, Any],
) -> tuple[dict[str, float], list[dict[str, Any]]]:
    definitions = benchmark["observable_definitions"]
    acceptance = benchmark["acceptance"]
    positions = definitions["comparison_probe_positions_m"]
    centreline = definitions["centreline_y_m"]
    tolerance = definitions["coordinate_identity_tolerance_m"]

    potential_2d = _node_probes_2d(
        state, mesh, "potential", positions, centreline, tolerance
    )
    potential_1d = _node_probes_1d(
        reference_state, reference_mesh, "potential", positions
    )
    potential_error = max(
        abs(first - second)
        for first, second in zip(potential_2d, potential_1d, strict=True)
    )
    carrier_error = 0.0
    for field_name in ("electron_density", "hole_density"):
        values_2d = _node_probes_2d(
            state, mesh, field_name, positions, centreline, tolerance
        )
        values_1d = _node_probes_1d(
            reference_state, reference_mesh, field_name, positions
        )
        carrier_error = max(
            carrier_error,
            max(
                abs(math.log10(max(first, 1.0)) - math.log10(max(second, 1.0)))
                for first, second in zip(values_2d, values_1d, strict=True)
            ),
        )

    electric_2d = _edge_probes_2d(
        state,
        mesh,
        "electric_field_edge_projection",
        positions,
        centreline,
        tolerance,
    )
    electric_1d = _edge_probes_1d(
        reference_state, reference_mesh, "electric_field", positions
    )
    difference_rms = math.sqrt(
        sum(
            (first - second) ** 2
            for first, second in zip(electric_2d, electric_1d, strict=True)
        )
        / len(positions)
    )
    rms_2d = math.sqrt(sum(value**2 for value in electric_2d) / len(positions))
    rms_1d = math.sqrt(sum(value**2 for value in electric_1d) / len(positions))
    electric_error = difference_rms / max(rms_2d, rms_1d, 1e-30)

    current_2d = state["terminals"]["anode"]["total_current_density_a_per_m2"]
    current_1d = reference_state["terminals"]["anode"]["total_current_density_a_per_m2"]
    if state["id"] == "equilibrium":
        current_error = abs(current_2d - current_1d)
        current_threshold = acceptance[
            "one_dimensional_equilibrium_current_abs_error_a_per_m2"
        ]
        current_unit = "A/m^2"
    else:
        current_error = abs(current_2d - current_1d) / max(
            abs(current_2d), abs(current_1d), 1e-30
        )
        current_threshold = acceptance["one_dimensional_nonzero_current_relative_error"]
        current_unit = "relative"

    metrics = {
        "one_dimensional_potential_probe_max_abs_error_v": potential_error,
        "one_dimensional_carrier_probe_max_abs_error_decades": carrier_error,
        "one_dimensional_electric_field_probe_relative_rms_error": electric_error,
        "one_dimensional_current_error": current_error,
    }
    prefix = state["id"]
    gates = [
        _gate(
            f"{prefix}:one-dimensional-potential",
            potential_error,
            acceptance["one_dimensional_potential_probe_max_abs_error_v"],
            "<=",
            "V",
        ),
        _gate(
            f"{prefix}:one-dimensional-carriers",
            carrier_error,
            acceptance["one_dimensional_carrier_probe_max_abs_error_decades"],
            "<=",
            "decades",
        ),
        _gate(
            f"{prefix}:one-dimensional-electric-field",
            electric_error,
            acceptance["one_dimensional_electric_field_probe_relative_rms_error"],
            "<=",
            "relative",
        ),
        _gate(
            f"{prefix}:one-dimensional-current",
            current_error,
            current_threshold,
            "<=",
            current_unit,
        ),
    ]
    return metrics, gates


def validate_2d_bundle(
    bundle: dict[str, Any],
    benchmark: dict[str, Any],
    benchmark_sha256: str,
    base: dict[str, Any],
    one_d_bundle: dict[str, Any],
    solver_mesh_path: Path | None = None,
) -> dict[str, Any]:
    """Recompute contract, physics, symmetry, and 1D comparison gates."""
    gates: list[dict[str, Any]] = []
    schema_errors = list(
        Draft202012Validator(load_json(FIELD_BUNDLE_SCHEMA_PATH)).iter_errors(bundle)
    )
    gates.append(
        _gate(
            "field-bundle-v1-schema",
            float(len(schema_errors)),
            0.0,
            "==",
            "count",
        )
    )
    if schema_errors:
        return _report(bundle, gates, {}, benchmark, schema_errors[0].message)

    gates.extend(
        [
            _identity_gate(
                "benchmark-content-hash",
                bundle["benchmark"]["sha256"] == benchmark_sha256,
            ),
            _identity_gate(
                "state-data-content-hash",
                bundle["hashes"]["state_data_sha256"] == sha256_json(bundle["states"]),
            ),
            _identity_gate(
                "solver-native-mesh-content-hash",
                solver_mesh_path is None
                or bundle["hashes"]["solver_mesh_native_sha256"]
                == sha256_bytes(solver_mesh_path.read_bytes()),
            ),
            _identity_gate(
                "exact-base-material-model",
                bundle["model"]["material"] == base["material"]
                and bundle["model"]["doping"] == base["doping"]
                and bundle["model"]["statistics"] == base["physics"]["statistics"]
                and bundle["model"]["transport"] == base["physics"]["transport"]
                and bundle["model"]["recombination"]
                == base["physics"]["recombination"],
            ),
        ]
    )
    topology_summary, topology_gates = _topology_metrics(bundle, benchmark)
    gates.extend(topology_gates)
    association, units, components, values = _field_contract_mismatches(
        bundle, benchmark
    )
    gates.extend(
        [
            _gate(
                "field-association-contract",
                float(association),
                0.0,
                "==",
                "count",
            ),
            _gate("field-unit-contract", float(units), 0.0, "==", "count"),
            _gate(
                "field-component-contract",
                float(components),
                0.0,
                "==",
                "count",
            ),
            _gate(
                "field-finite-extrema-and-count-contract",
                float(values),
                0.0,
                "==",
                "count",
            ),
        ]
    )

    state_specs = {state["id"]: state for state in benchmark["bias_sweep"]["states"]}
    reference_states = {state["id"]: state for state in one_d_bundle["states"]}
    gates.append(
        _identity_gate(
            "state-set-and-order",
            [state["id"] for state in bundle["states"]]
            == [state["id"] for state in benchmark["bias_sweep"]["states"]],
        )
    )
    summaries: dict[str, Any] = {"mesh": topology_summary, "states": {}}
    acceptance = benchmark["acceptance"]
    terminal_definition = benchmark["observable_definitions"]["terminal_balance"]
    for state in bundle["states"]:
        state_id = state["id"]
        state_summary: dict[str, float] = {}
        spec = state_specs[state_id]
        gates.append(
            _identity_gate(
                f"{state_id}:bias-contract",
                state["bias"]["anode_v"] == spec["anode_bias_v"]
                and state["bias"]["cathode_v"] == spec["cathode_bias_v"],
            )
        )
        gates.extend(_solver_gates(state, acceptance))
        electron_min = min(state["fields"]["electron_density"]["values"])
        hole_min = min(state["fields"]["hole_density"]["values"])
        carrier_min = min(electron_min, hole_min)
        state_summary["minimum_carrier_density_per_m3"] = carrier_min
        gates.append(
            _gate(
                f"{state_id}:positive-carriers",
                carrier_min,
                5e-324,
                ">=",
                "m^-3",
            )
        )
        anode = state["terminals"]["anode"]["total_current_density_a_per_m2"]
        cathode = state["terminals"]["cathode"]["total_current_density_a_per_m2"]
        if state_id == "equilibrium":
            terminal_metric = max(abs(anode), abs(cathode))
            terminal_threshold = acceptance["equilibrium_current_density_abs_a_per_m2"]
            terminal_unit = "A/m^2"
            terminal_gate_id = f"{state_id}:absolute-terminal-current"
        else:
            terminal_metric = abs(anode + cathode) / max(
                abs(anode),
                abs(cathode),
                terminal_definition["floor_a_per_m2"],
            )
            terminal_threshold = acceptance["terminal_balance_relative_error"]
            terminal_unit = "relative"
            terminal_gate_id = f"{state_id}:terminal-balance"
        state_summary["terminal_metric"] = terminal_metric
        gates.append(
            _gate(
                terminal_gate_id,
                terminal_metric,
                terminal_threshold,
                "<=",
                terminal_unit,
            )
        )
        node_metrics, node_gates = _transverse_node_metrics(
            state, bundle["mesh"], benchmark
        )
        edge_metrics, edge_gates = _edge_metrics(state, bundle["mesh"], benchmark)
        cross_metrics, cross_gates = _cross_dimensional_metrics(
            state,
            reference_states[state_id],
            bundle["mesh"],
            one_d_bundle["mesh"],
            benchmark,
        )
        state_summary.update(node_metrics)
        state_summary.update(edge_metrics)
        state_summary.update(cross_metrics)
        summaries["states"][state_id] = state_summary
        gates.extend(node_gates)
        gates.extend(edge_gates)
        gates.extend(cross_gates)
    return _report(bundle, gates, summaries, benchmark)


def _report(
    bundle: dict[str, Any],
    gates: list[dict[str, Any]],
    summaries: dict[str, Any],
    benchmark: dict[str, Any],
    schema_warning: str | None = None,
) -> dict[str, Any]:
    warnings = [
        (
            "Passing this report establishes only a single-mesh 2D integration "
            "tracer; Milestone 3 still requires three-level 2D mesh refinement."
        ),
        (
            "The cross-dimensional reference uses DEVSIM and is not an "
            "independent-solver oracle."
        ),
    ]
    if schema_warning is not None:
        warnings.append(f"field-bundle schema failure: {schema_warning}")
    report = {
        "$schema": "../../schemas/validation-report-2d-symmetry.schema.json",
        "schema_version": "validation-report-2d-symmetry/v0",
        "benchmark_id": benchmark["id"],
        "input_bundle_sha256": sha256_json(bundle),
        "status": "valid" if all(gate["passed"] for gate in gates) else "rejected",
        "claim_level": "tracer-only",
        "gates": gates,
        "summaries": summaries,
        "warnings": warnings,
        "limitations": benchmark["limitations"],
    }
    Draft202012Validator(load_json(REPORT_SCHEMA_PATH)).validate(report)
    return report


def _environment() -> dict[str, Any]:
    return {
        "python": platform.python_version(),
        "platform": platform.platform(),
        "packages": {
            "devsim": importlib.metadata.version("devsim"),
            "gmsh": importlib.metadata.version("gmsh"),
            "jsonschema": importlib.metadata.version("jsonschema"),
            "physics-visualisations": importlib.metadata.version(
                "physics-visualisations"
            ),
        },
        "numeric_policy": {
            "devsim_extended_solver": True,
            "devsim_extended_model": True,
            "devsim_extended_equation": True,
            "bundle_value_type": "float64",
            "thread_count": 1,
        },
    }


def _write_sha256s(output_dir: Path) -> None:
    filenames = sorted(
        path.name
        for path in output_dir.iterdir()
        if path.is_file() and path.name != "SHA256SUMS"
    )
    lines = [
        f"{hashlib.sha256((output_dir / name).read_bytes()).hexdigest()}  {name}"
        for name in filenames
    ]
    (output_dir / "SHA256SUMS").write_text("\n".join(lines) + "\n", encoding="utf-8")


def _readme(report: dict[str, Any]) -> str:
    state_summaries = report["summaries"]["states"]
    worst_potential = max(
        state["one_dimensional_potential_probe_max_abs_error_v"]
        for state in state_summaries.values()
    )
    worst_carrier = max(
        state["one_dimensional_carrier_probe_max_abs_error_decades"]
        for state in state_summaries.values()
    )
    worst_nonzero_current = max(
        state["one_dimensional_current_error"]
        for state_id, state in state_summaries.items()
        if state_id != "equilibrium"
    )
    passed = sum(gate["passed"] for gate in report["gates"])
    total = len(report["gates"])
    status = (
        f"Status: **{report['status']} tracer-only**. This is not a mesh-refined "
        "Milestone 3 acceptance artifact."
    )
    question = (
        "Question: can DEVSIM 2.10.0 solve the exact frozen 1D numerical model "
        "on the accepted Gmsh 4.15.2 full-face 2D mesh while preserving "
        "conservation, transverse symmetry, units, topology, and agreement with "
        "the accepted fine 1D sweep?"
    )
    result = (
        f"Result: {passed}/{total} frozen gates passed over all eleven states from "
        "-0.5 V through +0.5 V. Worst centreline potential difference was "
        f"{worst_potential:.17g} V, worst carrier difference was "
        f"{worst_carrier:.17g} decades, and worst nonzero terminal-current "
        f"difference was {worst_nonzero_current:.17g} relative."
    )
    command = (
        "uv run --group geometry --frozen python -m "
        "physics_visualisations.symmetry_2d generate --benchmark "
        "benchmarks/pn-junction-2d-symmetry-v1.json --output-dir "
        "runs/2026-07-16-pn-junction-2d-symmetry-v1"
    )
    unit_note = (
        "The source mesh remains in metres. `solver-mesh-native-cm.msh` is a "
        "derived Gmsh affine transform used only at the explicit DEVSIM centimetre "
        "boundary. The field bundle is SI float64 and is not consumed by the "
        "current 1D symmetry-extrusion viewer."
    )
    lines = [
        "# 2D p-n junction full-face symmetry tracer",
        "",
        status,
        "",
        question,
        "",
        result,
        "",
        "Reproduce from the repository root:",
        "",
        "```sh",
        command,
        "```",
        "",
        unit_note,
        "",
        "Limitations:",
        "",
    ]
    lines.extend(f"- {limitation}" for limitation in report["limitations"])
    return "\n".join(lines) + "\n"


def build_run(benchmark_path: Path, output_dir: Path) -> dict[str, Any]:
    benchmark, benchmark_sha256, base, one_d_bundle = load_2d_benchmark(benchmark_path)
    output_dir.mkdir(parents=True, exist_ok=True)
    source_mesh = ROOT / benchmark["mesh_input"]["msh_path"]
    copied_source_mesh = output_dir / "source-mesh-si.msh"
    shutil.copyfile(source_mesh, copied_source_mesh)
    shutil.copyfile(benchmark_path, output_dir / "benchmark.json")

    native_mesh = output_dir / "solver-mesh-native-cm.msh"
    native_hash, mesh_log = create_solver_native_mesh(benchmark, native_mesh)
    (output_dir / "mesh-conversion.log").write_text(
        mesh_log
        + (
            "Gmsh affine m-to-cm transform completed; physical-group topology "
            "identity passed.\n"
        ),
        encoding="utf-8",
    )
    bundle = run_devsim_2d(
        benchmark,
        benchmark_sha256,
        base,
        native_mesh,
        native_hash,
        output_dir / "solver.log",
    )
    write_json(output_dir / "raw-field-bundle.json", bundle)
    report = validate_2d_bundle(
        bundle,
        benchmark,
        benchmark_sha256,
        base,
        one_d_bundle,
        native_mesh,
    )
    report_hash = write_json(output_dir / "validation-report.json", report)
    final_bundle = copy.deepcopy(bundle)
    final_bundle["validation"] = {
        "status": report["status"],
        "claim_level": "tracer-only",
        "report_sha256": report_hash,
        "gates": report["gates"],
        "warnings": report["warnings"],
    }
    Draft202012Validator(load_json(FIELD_BUNDLE_SCHEMA_PATH)).validate(final_bundle)
    write_json(output_dir / "field-bundle.json", final_bundle)
    write_json(
        output_dir / "solver-input.json",
        {
            "benchmark_id": benchmark["id"],
            "benchmark_sha256": benchmark_sha256,
            "source_mesh_si_sha256": sha256_bytes(copied_source_mesh.read_bytes()),
            "solver_mesh_native_sha256": native_hash,
            "one_dimensional_reference": benchmark["one_dimensional_reference"],
        },
    )
    write_json(output_dir / "environment.json", _environment())
    (output_dir / "README.md").write_text(_readme(report), encoding="utf-8")
    _write_sha256s(output_dir)
    if report["status"] != "valid":
        failed = [gate["id"] for gate in report["gates"] if not gate["passed"]]
        raise Symmetry2DContractError(
            "2D tracer validation rejected the run; failed gates: "
            + ", ".join(failed[:12])
        )
    return final_bundle


def _generate(args: argparse.Namespace) -> int:
    build_run(args.benchmark, args.output_dir)
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="python -m physics_visualisations.symmetry_2d"
    )
    subparsers = parser.add_subparsers(dest="command", required=True)
    generate = subparsers.add_parser("generate")
    generate.add_argument("--benchmark", type=Path, default=DEFAULT_BENCHMARK_PATH)
    generate.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    generate.set_defaults(function=_generate)
    args = parser.parse_args(argv)
    return int(args.function(args))


if __name__ == "__main__":
    sys.exit(main())
