"""Direct three-dimensional Gmsh/DEVSIM symmetry evidence and delivery."""

from __future__ import annotations

import argparse
import array
import copy
import itertools
import math
import os
import platform
import shutil
import subprocess
import sys
import traceback
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator

from .devsim_3d_adapter import (
    DEVICE,
    LEVEL_MESH_SCHEMA_PATH,
    LEVEL_MESH_SCHEMA_URI,
    MESH_NAME,
    REGION,
    ROOT,
    Symmetry3DContractError,
    _element_model_values,
    create_solver_native_mesh,
    delete_device_and_mesh,
    edge_lengths_m,
    explicit_unit_conversions,
    extract_topology,
    generate_level_mesh,
    load_3d_study,
    mesh_spec_for_level,
    sha256_file,
    source_order_edge_values,
    source_order_node_values,
    topology_hash,
)
from .devsim_adapter import (
    _create_equations,
    _enable_drift_diffusion,
    _jsonable,
    _set_material_and_doping,
    _solve,
    _solver_summary,
)
from .gmsh_mesh_3d import audit_mesh, parse_msh22
from .io import load_json, sha256_json, write_json
from .scalable_bundle import (
    FIELD_CONTRACT,
    StreamingBinaryChunkBuilder,
    compact_surface,
    conformal_cut_plane,
    encode_coordinates_float32,
    encode_float32,
    validate_bundle_index,
    write_bundle_index,
)

DEFAULT_STUDY_PATH = ROOT / "benchmarks" / "pn-junction-3d-symmetry-study-v1.json"
DEFAULT_OUTPUT_DIR = ROOT / "runs" / "2026-07-16-pn-junction-3d-symmetry-study-v1"
REPORT_SCHEMA_PATH = ROOT / "schemas" / "validation-report-3d-symmetry.schema.json"
REPORT_V1_SCHEMA_PATH = (
    ROOT / "schemas" / "validation-report-3d-symmetry-v1.schema.json"
)
LEVEL_AUDIT_SCHEMA_PATH = ROOT / "schemas" / "mesh-3d-level-audit.schema.json"
LEVEL_AUDIT_SCHEMA_URI = (
    "https://physics-visualisations.local/schemas/mesh-3d-level-audit.schema.json"
)
MESH_MANIFEST_SCHEMA_PATH = ROOT / "schemas" / "mesh-3d-study-manifest.schema.json"
MESH_MANIFEST_SCHEMA_URI = (
    "https://physics-visualisations.local/schemas/mesh-3d-study-manifest.schema.json"
)
MESH_MANIFEST_V1_SCHEMA_PATH = (
    ROOT / "schemas" / "mesh-3d-study-manifest-v1.schema.json"
)
MESH_MANIFEST_V1_SCHEMA_URI = (
    "https://physics-visualisations.local/schemas/mesh-3d-study-manifest-v1.schema.json"
)
SCREEN_DECISION_SCHEMA_PATH = (
    ROOT / "schemas" / "screen-decision-3d-symmetry.schema.json"
)
SCREEN_DECISION_SCHEMA_URI = (
    "https://physics-visualisations.local/schemas/"
    "screen-decision-3d-symmetry.schema.json"
)
SCREEN_DECISION_V1_SCHEMA_PATH = (
    ROOT / "schemas" / "screen-decision-3d-symmetry-v1.schema.json"
)
SCREEN_DECISION_V1_SCHEMA_URI = (
    "https://physics-visualisations.local/schemas/"
    "screen-decision-3d-symmetry-v1.schema.json"
)


def _is_v1(study: dict[str, Any]) -> bool:
    return study["schema_version"] == "benchmark-3d-symmetry-study/v1"


def _execution_policy(study: dict[str, Any]) -> dict[str, Any]:
    execution = study["execution"]
    if _is_v1(study):
        return {
            "serial": execution["serial"],
            "thread_count": execution["thread_count"],
            "process_timeouts_s": copy.deepcopy(execution["process_timeouts_s"]),
        }
    timeout_s = execution["solver_process_timeout_s"]
    return {
        "serial": execution.get("serial", True),
        "thread_count": execution.get("thread_count", 1),
        "process_timeouts_s": {"screen": timeout_s, "full": timeout_s},
    }


def _execution_policy_hash(study: dict[str, Any]) -> str:
    return sha256_json(_execution_policy(study))


def _decision_schema(study: dict[str, Any]) -> tuple[Path, str, str]:
    if _is_v1(study):
        return (
            SCREEN_DECISION_V1_SCHEMA_PATH,
            SCREEN_DECISION_V1_SCHEMA_URI,
            "screen-decision-3d-symmetry/v1",
        )
    return (
        SCREEN_DECISION_SCHEMA_PATH,
        SCREEN_DECISION_SCHEMA_URI,
        "screen-decision-3d-symmetry/v0",
    )


def _report_schema(study: dict[str, Any]) -> tuple[Path, str, str]:
    if _is_v1(study):
        return (
            REPORT_V1_SCHEMA_PATH,
            "../../schemas/validation-report-3d-symmetry-v1.schema.json",
            "validation-report-3d-symmetry/v1",
        )
    return (
        REPORT_SCHEMA_PATH,
        "../../schemas/validation-report-3d-symmetry.schema.json",
        "validation-report-3d-symmetry/v0",
    )


def _manifest_schema(study: dict[str, Any]) -> tuple[Path, str, str]:
    if _is_v1(study):
        return (
            MESH_MANIFEST_V1_SCHEMA_PATH,
            MESH_MANIFEST_V1_SCHEMA_URI,
            "mesh-3d-study-manifest/v1",
        )
    return (
        MESH_MANIFEST_SCHEMA_PATH,
        MESH_MANIFEST_SCHEMA_URI,
        "mesh-3d-study-manifest/v0",
    )


def _gate(
    gate_id: str,
    observed: float,
    threshold: float,
    comparison: str,
    unit: str,
) -> dict[str, Any]:
    if not math.isfinite(observed):
        passed = False
    elif comparison == "<=":
        passed = observed <= threshold
    elif comparison == ">=":
        passed = observed >= threshold
    elif comparison == "==":
        passed = observed == threshold
    else:
        raise Symmetry3DContractError(f"unknown comparison {comparison}")
    return {
        "id": gate_id,
        "passed": passed,
        "observed": observed,
        "threshold": threshold,
        "comparison": comparison,
        "unit": unit,
    }


def _cluster_indices(values: list[float], tolerance: float) -> list[list[int]]:
    order = sorted(range(len(values)), key=values.__getitem__)
    result: list[list[int]] = []
    for index in order:
        if not result or values[index] - values[result[-1][0]] > tolerance:
            result.append([index])
        else:
            result[-1].append(index)
    return result


def _linear_probe(xs: list[float], values: list[float], position: float) -> float:
    if not xs or len(xs) != len(values):
        raise Symmetry3DContractError("node line is empty or inconsistent")
    if position < xs[0] or position > xs[-1]:
        raise Symmetry3DContractError("node probe lies outside its line")
    for index in range(len(xs) - 1):
        if xs[index] <= position <= xs[index + 1]:
            width = xs[index + 1] - xs[index]
            if width <= 0.0:
                raise Symmetry3DContractError("node line x is not increasing")
            fraction = (position - xs[index]) / width
            return values[index] + fraction * (values[index + 1] - values[index])
    return values[-1]


def _piecewise_integrals(
    first: list[list[float]],
    second: list[list[float]],
    value_index: int,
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


def _overlap_error(
    first: list[list[float]], second: list[list[float]], value_index: int
) -> float:
    difference, first_norm, second_norm = _piecewise_integrals(
        first, second, value_index
    )
    return math.sqrt(difference) / max(
        math.sqrt(first_norm), math.sqrt(second_norm), 1e-30
    )


def _integral(
    segments: list[list[float]], lower: float, upper: float, value_index: int
) -> float:
    return sum(
        segment[value_index] * max(0.0, min(segment[1], upper) - max(segment[0], lower))
        for segment in segments
    )


def _line_probe(
    line: dict[str, list[float]], field: str, positions: list[float]
) -> list[float]:
    return [_linear_probe(line["x_m"], line[field], value) for value in positions]


def _segment_probe(
    segments: list[list[float]], position: float, value_index: int
) -> float:
    for segment in segments:
        if segment[0] <= position <= segment[1]:
            return segment[value_index]
    raise Symmetry3DContractError("edge probe lies outside its partition")


def compare_profiles(
    first: dict[str, Any],
    second: dict[str, Any],
    study: dict[str, Any],
) -> dict[str, float]:
    positions = study["observable_definitions"]["comparison_probe_positions_m"]
    potential_first = _line_probe(first["node_line"], "potential_v", positions)
    potential_second = _line_probe(second["node_line"], "potential_v", positions)
    potential = max(
        abs(a - b) for a, b in zip(potential_first, potential_second, strict=True)
    )
    carrier = 0.0
    for field in ("electron_per_m3", "hole_per_m3"):
        a_values = _line_probe(first["node_line"], field, positions)
        b_values = _line_probe(second["node_line"], field, positions)
        if min(*a_values, *b_values) <= 0.0:
            raise Symmetry3DContractError("carrier comparison encountered a floor")
        carrier = max(
            carrier,
            max(
                abs(math.log10(a) - math.log10(b))
                for a, b in zip(a_values, b_values, strict=True)
            ),
        )
    current = abs(first["current_a_per_m2"] - second["current_a_per_m2"]) / max(
        abs(first["current_a_per_m2"]), abs(second["current_a_per_m2"]), 1e-30
    )
    electric_overlap = _overlap_error(
        first["edge_line_segments"], second["edge_line_segments"], 2
    )
    drop_errors = []
    intervals = study["observable_definitions"]["electric_field_voltage_drop"][
        "intervals"
    ]
    for interval in intervals:
        first_drop = _integral(
            first["edge_line_segments"], interval["x_min_m"], interval["x_max_m"], 2
        )
        second_drop = _integral(
            second["edge_line_segments"], interval["x_min_m"], interval["x_max_m"], 2
        )
        drop_errors.append(
            abs(first_drop - second_drop)
            / max(abs(first_drop), abs(second_drop), 1e-12)
        )
    return {
        "potential_probe_max_abs_error_v": potential,
        "carrier_probe_max_abs_error_decades": carrier,
        "current_relative_error": current,
        "electric_field_overlap_relative_l2": electric_overlap,
        "electric_field_voltage_drop_relative_error": max(drop_errors),
    }


def compare_independent_profile(
    state: dict[str, Any], reference: dict[str, Any]
) -> dict[str, float]:
    fields = reference["fields"]
    line = state["node_line"]
    potential = max(
        abs(_linear_probe(line["x_m"], line["potential_v"], x) - value)
        for x, value in zip(fields["x_m"], fields["potential_v"], strict=True)
    )
    carrier = 0.0
    for field, reference_field in (
        ("electron_per_m3", "electron_density_per_m3"),
        ("hole_per_m3", "hole_density_per_m3"),
    ):
        carrier = max(
            carrier,
            max(
                abs(
                    math.log10(_linear_probe(line["x_m"], line[field], x))
                    - math.log10(value)
                )
                for x, value in zip(fields["x_m"], fields[reference_field], strict=True)
                if value >= 1e6 and _linear_probe(line["x_m"], line[field], x) >= 1e6
            ),
        )
    cut_values = [
        _segment_probe(state["edge_line_segments"], x, 3) for x in fields["cut_x_m"]
    ]
    if reference["id"] == "equilibrium":
        current_profile = max(
            abs(a - b)
            for a, b in zip(
                cut_values,
                fields["total_current_density_a_per_m2"],
                strict=True,
            )
        )
        terminal = abs(
            state["current_a_per_m2"] - reference["terminal_current_density_a_per_m2"]
        )
    else:
        current_profile = max(
            abs(a - b) / max(abs(a), abs(b), 1e-30)
            for a, b in zip(
                cut_values,
                fields["total_current_density_a_per_m2"],
                strict=True,
            )
        )
        terminal = abs(
            state["current_a_per_m2"] - reference["terminal_current_density_a_per_m2"]
        ) / max(
            abs(state["current_a_per_m2"]),
            abs(reference["terminal_current_density_a_per_m2"]),
            1e-30,
        )
    return {
        "potential_max_abs_error_v": potential,
        "carrier_max_abs_error_decades": carrier,
        "current_profile_max_relative": current_profile,
        "terminal_current_relative_error": terminal,
    }


def _centreline_node_fields(
    topology: dict[str, Any],
    fields: dict[str, list[float]],
    study: dict[str, Any],
) -> tuple[dict[str, list[float]], float, float]:
    definitions = study["observable_definitions"]
    tolerance = definitions["coordinate_identity_tolerance_m"]
    y = definitions["centreline_y_m"]
    z = definitions["centreline_z_m"]
    indices = [
        index
        for index, node in enumerate(topology["nodes"])
        if abs(node[1] - y) <= tolerance and abs(node[2] - z) <= tolerance
    ]
    indices.sort(key=lambda index: topology["nodes"][index][0])
    if len(indices) < 2 or len(indices) != len(
        {topology["nodes"][index][0] for index in indices}
    ):
        raise Symmetry3DContractError("3D centreline node selection is not unique")
    line = {
        "x_m": [topology["nodes"][index][0] for index in indices],
        "potential_v": [fields["potential"][index] for index in indices],
        "electron_per_m3": [fields["electron_density"][index] for index in indices],
        "hole_per_m3": [fields["hole_density"][index] for index in indices],
    }
    groups = _cluster_indices([node[0] for node in topology["nodes"]], tolerance)
    potential_range = max(
        max(fields["potential"][index] for index in group)
        - min(fields["potential"][index] for index in group)
        for group in groups
    )
    carrier_range = 0.0
    for name in ("electron_density", "hole_density"):
        values = fields[name]
        if min(values) <= 0.0:
            raise Symmetry3DContractError("3D carrier density is non-positive")
        carrier_range = max(
            carrier_range,
            max(
                max(math.log10(values[index]) for index in group)
                - min(math.log10(values[index]) for index in group)
                for group in groups
            ),
        )
    return line, potential_range, carrier_range


def _edge_observables(
    devsim: Any,
    topology: dict[str, Any],
    mapping: dict[str, Any],
    study: dict[str, Any],
    equilibrium: bool,
) -> dict[str, Any]:
    conversions = study["unit_boundary"]
    tolerance = study["observable_definitions"]["coordinate_identity_tolerance_m"]
    centre_y = study["observable_definitions"]["centreline_y_m"]
    centre_z = study["observable_definitions"]["centreline_z_m"]
    electric_factor = conversions["electric_field_v_per_cm_to_v_per_m_factor"]
    current_factor = conversions["current_density_a_per_cm2_to_a_per_m2_factor"]
    edge_positions = mapping["edge_position_by_index"]
    electric = source_order_edge_values(
        devsim, "ElectricField", edge_positions, electric_factor
    )
    current = source_order_edge_values(
        devsim, "TotalCurrent", edge_positions, current_factor
    )
    unitx = source_order_edge_values(devsim, "unitx", edge_positions, 1.0)
    unity = source_order_edge_values(devsim, "unity", edge_positions, 1.0)
    unitz = source_order_edge_values(devsim, "unitz", edge_positions, 1.0)
    x_edges = []
    centre_edges = []
    for index, (first_index, second_index) in enumerate(topology["edges"]):
        first = topology["nodes"][first_index]
        second = topology["nodes"][second_index]
        horizontal = (
            abs(second[1] - first[1]) <= tolerance
            and abs(second[2] - first[2]) <= tolerance
        )
        if not horizontal:
            continue
        x_edges.append(index)
        if (
            abs(first[1] - centre_y) <= tolerance
            and abs(second[1] - centre_y) <= tolerance
            and abs(first[2] - centre_z) <= tolerance
            and abs(second[2] - centre_z) <= tolerance
        ):
            centre_edges.append(index)
    segments = []
    for index in centre_edges:
        first_index, second_index = topology["edges"][index]
        first = topology["nodes"][first_index]
        second = topology["nodes"][second_index]
        segments.append(
            [
                min(first[0], second[0]),
                max(first[0], second[0]),
                electric[index] * unitx[index],
                current[index] * unitx[index],
            ]
        )
    segments.sort(key=lambda segment: segment[0])
    if (
        not segments
        or abs(segments[0][0]) > tolerance
        or abs(segments[-1][1] - study["geometry"]["length_m"]) > tolerance
    ):
        raise Symmetry3DContractError("3D centreline edge partition is incomplete")

    terminal_values = {}
    contact_area = conversions["contact_area_cm2"]
    for contact, outward_sign in (("anode", -1), ("cathode", 1)):
        native_electron = float(
            devsim.get_contact_current(
                device=DEVICE,
                contact=contact,
                equation="ElectronContinuityEquation",
            )
        )
        native_hole = float(
            devsim.get_contact_current(
                device=DEVICE,
                contact=contact,
                equation="HoleContinuityEquation",
            )
        )
        electron = native_electron / contact_area * current_factor
        hole = native_hole / contact_area * current_factor
        terminal_values[contact] = {
            "electron_current_density_a_per_m2": electron,
            "hole_current_density_a_per_m2": hole,
            "total_current_density_a_per_m2": electron + hole,
            "outward_normal_sign": outward_sign,
            "integration": (
                "DEVSIM integrated 3D contact current divided by the frozen "
                "1e-8 cm^2 full-face area, then A/cm^2 converted to A/m^2"
            ),
        }
    anode = terminal_values["anode"]["total_current_density_a_per_m2"]
    cathode = terminal_values["cathode"]["total_current_density_a_per_m2"]
    balance = abs(anode + cathode) / max(abs(anode), abs(cathode), 1e-30)
    projected = [current[index] * unitx[index] for index in x_edges]
    uniformity = (
        max(abs(value) for value in projected)
        if equilibrium
        else max(abs(value - anode) for value in projected)
        / max(abs(anode), max(abs(value) for value in projected), 1e-30)
    )
    transverse = 0.0
    for model, factor, floor in (
        ("ElectricField", electric_factor, 1.0),
        ("TotalCurrent", current_factor, 1e-10),
    ):
        x_values = [
            value * factor for value in _element_model_values(devsim, f"{model}_x")
        ]
        y_values = [
            value * factor for value in _element_model_values(devsim, f"{model}_y")
        ]
        z_values = [
            value * factor for value in _element_model_values(devsim, f"{model}_z")
        ]
        transverse = max(
            transverse,
            max(math.hypot(y, z) for y, z in zip(y_values, z_values, strict=True))
            / max(max(abs(value) for value in x_values), floor),
        )
    return {
        "edge_line_segments": segments,
        "terminals": terminal_values,
        "current_a_per_m2": anode,
        "terminal_balance_relative": balance,
        "current_uniformity": uniformity,
        "transverse_vector_component_relative": transverse,
        "edge_geometry_audit": {
            "edge_count": len(unitx),
            "maximum_unit_vector_norm_error": max(
                abs(math.sqrt(x * x + y * y + z * z) - 1.0)
                for x, y, z in zip(unitx, unity, unitz, strict=True)
            ),
            "minimum_edge_length_m": min(edge_lengths_m(devsim, mapping)),
        },
    }


def _extract_fields(
    devsim: Any,
    mapping: dict[str, Any],
    study: dict[str, Any],
) -> dict[str, dict[str, Any]]:
    conversions = study["unit_boundary"]
    source_nodes = mapping["source_index_by_internal"]
    edge_positions = mapping["edge_position_by_index"]
    density_factor = conversions["node_density_per_cm3_to_per_m3_factor"]
    electric_factor = conversions["electric_field_v_per_cm_to_v_per_m_factor"]
    current_factor = conversions["current_density_a_per_cm2_to_a_per_m2_factor"]
    result: dict[str, dict[str, Any]] = {}
    for key, model, factor in (
        ("electron_density", "Electrons", density_factor),
        ("hole_density", "Holes", density_factor),
        ("net_doping", "NetDoping", density_factor),
        ("charge_density", "ChargeDensity", density_factor),
        ("potential", "Potential", 1.0),
        ("srh_recombination_rate", "USRH", density_factor),
    ):
        result[key] = {
            "components": [
                source_order_node_values(devsim, model, source_nodes, factor)
            ],
            "source_model": model,
        }
    for key, model, factor in (
        ("electric_field_edge_projection", "ElectricField", electric_factor),
        (
            "electron_current_density_edge_projection",
            "ElectronCurrent",
            current_factor,
        ),
        ("hole_current_density_edge_projection", "HoleCurrent", current_factor),
        ("total_current_density_edge_projection", "TotalCurrent", current_factor),
    ):
        result[key] = {
            "components": [
                source_order_edge_values(devsim, model, edge_positions, factor)
            ],
            "source_model": model,
        }
    for key, model, factor in (
        ("electric_field", "ElectricField", electric_factor),
        ("electron_current_density", "ElectronCurrent", current_factor),
        ("hole_current_density", "HoleCurrent", current_factor),
        ("total_current_density", "TotalCurrent", current_factor),
    ):
        result[key] = {
            "components": [
                [
                    value * factor
                    for value in _element_model_values(devsim, f"{model}_{axis}")
                ]
                for axis in "xyz"
            ],
            "source_model": model,
        }
    return result


FIELD_PRESENTATION = {
    "electron_density": ("electron density", "n", "log10", "scalar"),
    "hole_density": ("hole density", "p", "log10", "scalar"),
    "net_doping": ("net doping", "N_D-N_A", "signed-log10", "scalar"),
    "charge_density": ("space charge density", "rho", "signed-log10", "scalar"),
    "potential": ("electrostatic potential", "psi", "linear", "scalar"),
    "srh_recombination_rate": (
        "Shockley-Read-Hall recombination rate",
        "U_SRH",
        "signed-log10",
        "scalar",
    ),
    "electric_field_edge_projection": (
        "electric field edge projection",
        "E_t",
        "signed-log10",
        "signed projection from DEVSIM edge node 0 to node 1",
    ),
    "electron_current_density_edge_projection": (
        "conventional electron current-density edge projection",
        "J_n,t",
        "signed-log10",
        "signed projection from DEVSIM edge node 0 to node 1",
    ),
    "hole_current_density_edge_projection": (
        "conventional hole current-density edge projection",
        "J_p,t",
        "signed-log10",
        "signed projection from DEVSIM edge node 0 to node 1",
    ),
    "total_current_density_edge_projection": (
        "total conventional current-density edge projection",
        "J_t",
        "signed-log10",
        "signed projection from DEVSIM edge node 0 to node 1",
    ),
    "electric_field": (
        "electric field element-edge components",
        "E",
        "signed-log10",
        "Cartesian +x,+y,+z per DEVSIM tetrahedron local edge",
    ),
    "electron_current_density": (
        "conventional electron current-density element-edge components",
        "J_n",
        "signed-log10",
        "Cartesian +x,+y,+z per DEVSIM tetrahedron local edge",
    ),
    "hole_current_density": (
        "conventional hole current-density element-edge components",
        "J_p",
        "signed-log10",
        "Cartesian +x,+y,+z per DEVSIM tetrahedron local edge",
    ),
    "total_current_density": (
        "total conventional current-density element-edge components",
        "J",
        "signed-log10",
        "Cartesian +x,+y,+z per DEVSIM tetrahedron local edge",
    ),
}

RENDER_RELATIVE_FLOORS = {
    "electron_density": 1.0,
    "hole_density": 1.0,
    "net_doping": 1.0,
    "charge_density": 1e-12,
    "potential": 1e-12,
    "srh_recombination_rate": 1.0,
}


def _flatten_rows(rows: list[list[int | float]], typecode: str) -> array.array:
    return array.array(typecode, itertools.chain.from_iterable(rows))


def _interleave_components(components: list[list[float]]) -> array.array:
    if len(components) == 1:
        return array.array("d", components[0])
    if len(components) != 3 or len({len(value) for value in components}) != 1:
        raise Symmetry3DContractError("field components are inconsistent")
    return array.array(
        "d", itertools.chain.from_iterable(zip(*components, strict=True))
    )


class PendingBundleWriter:
    """Write one static mesh plus independently loadable state chunks."""

    def __init__(
        self,
        bundle_root: Path,
        study: dict[str, Any],
        study_sha256: str,
        base: dict[str, Any],
        solver_info: dict[str, Any],
        potential_solve: dict[str, Any],
        topology: dict[str, Any],
        mesh_level: str,
        source_mesh_sha256: str,
        native_mesh_sha256: str,
    ) -> None:
        self.root = bundle_root
        self.root.mkdir(parents=True, exist_ok=True)
        self.study = study
        self.study_sha256 = study_sha256
        self.base = base
        self.solver_info = solver_info
        self.potential_solve = potential_solve
        self.topology = topology
        self.mesh_level = mesh_level
        self.source_mesh_sha256 = source_mesh_sha256
        self.native_mesh_sha256 = native_mesh_sha256
        self.states: list[dict[str, Any]] = []
        self.mesh = self._write_mesh()

    def _write_mesh(self) -> dict[str, Any]:
        topology = self.topology
        counts = {
            "nodes": len(topology["nodes"]),
            "edges": len(topology["edges"]),
            "tetrahedra": len(topology["tetrahedra"]),
            "element_edges": sum(len(value) for value in topology["element_edges"]),
            "surface_triangles": len(topology["surface_triangles"]),
            "interface_triangles": len(topology["interface_triangles"]),
        }
        builder = StreamingBinaryChunkBuilder(self.root, "chunks/mesh-analysis.bin")
        arrays = {
            "nodes": builder.add(
                "nodes",
                "float64-le",
                [counts["nodes"], 3],
                _flatten_rows(topology["nodes"], "d"),
            ),
            "edges": builder.add(
                "edges",
                "uint32-le",
                [counts["edges"], 2],
                _flatten_rows(topology["edges"], "I"),
            ),
            "tetrahedra": builder.add(
                "tetrahedra",
                "uint32-le",
                [counts["tetrahedra"], 4],
                _flatten_rows(topology["tetrahedra"], "I"),
            ),
            "element_edges": builder.add(
                "element-edges",
                "uint32-le",
                [counts["tetrahedra"], 6],
                _flatten_rows(topology["element_edges"], "I"),
            ),
            "surface_triangles": builder.add(
                "surface-triangles",
                "uint32-le",
                [counts["surface_triangles"], 3],
                _flatten_rows(topology["surface_triangles"], "I"),
            ),
            "surface_boundary_ids": builder.add(
                "surface-boundary-ids",
                "uint32-le",
                [counts["surface_triangles"]],
                array.array("I", topology["surface_boundary_ids"]),
            ),
            "surface_owner_tetrahedra": builder.add(
                "surface-owner-tetrahedra",
                "uint32-le",
                [counts["surface_triangles"]],
                array.array("I", topology["surface_owner_tetrahedra"]),
            ),
            "interface_triangles": builder.add(
                "interface-triangles",
                "uint32-le",
                [counts["interface_triangles"], 3],
                _flatten_rows(topology["interface_triangles"], "I"),
            ),
        }
        regions = copy.deepcopy(topology["regions"])
        boundaries = copy.deepcopy(topology["boundaries"])
        for entity in [*regions, *boundaries]:
            values = entity["indices"]
            entity["indices"] = builder.add(
                f"{entity['id']}-indices",
                "uint32-le",
                [len(values)],
                array.array("I", values),
            )
        mesh_chunk = builder.finalize()

        surface_nodes, surface_triangles = compact_surface(
            topology["surface_triangles"]
        )
        cut_contract = self.study["field_delivery"]["cut_plane"]
        axis = "xyz".index(cut_contract["axis"])
        tolerance = self.study["observable_definitions"][
            "coordinate_identity_tolerance_m"
        ]
        cut_nodes, cut_triangles = conformal_cut_plane(
            topology["nodes"],
            topology["tetrahedra"],
            axis,
            cut_contract["position_m"],
            tolerance,
        )
        origin, scale, encoded, coordinate_error = encode_coordinates_float32(
            topology["nodes"]
        )
        coordinate_threshold = self.study["field_delivery"][
            "gpu_coordinate_max_abs_error_m"
        ]
        if coordinate_error > coordinate_threshold:
            raise Symmetry3DContractError(
                "float32 render coordinate error exceeds its frozen budget"
            )
        render_builder = StreamingBinaryChunkBuilder(
            self.root, "chunks/mesh-render.bin"
        )
        surface_global = render_builder.add(
            "surface-global-node-indices",
            "uint32-le",
            [len(surface_nodes)],
            array.array("I", surface_nodes),
        )
        surface_coordinates = render_builder.add(
            "surface-coordinates",
            "float32-le",
            [len(surface_nodes), 3],
            array.array(
                "f",
                (
                    encoded[3 * node + component]
                    for node in surface_nodes
                    for component in range(3)
                ),
            ),
        )
        surface_triangles_ref = render_builder.add(
            "surface-triangles",
            "uint32-le",
            [len(surface_triangles), 3],
            _flatten_rows(surface_triangles, "I"),
        )
        cut_global = render_builder.add(
            "centre-cut-global-node-indices",
            "uint32-le",
            [len(cut_nodes)],
            array.array("I", cut_nodes),
        )
        cut_coordinates = render_builder.add(
            "centre-cut-coordinates",
            "float32-le",
            [len(cut_nodes), 3],
            array.array(
                "f",
                (
                    encoded[3 * node + component]
                    for node in cut_nodes
                    for component in range(3)
                ),
            ),
        )
        cut_triangles_ref = render_builder.add(
            "centre-cut-triangles",
            "uint32-le",
            [len(cut_triangles), 3],
            _flatten_rows(cut_triangles, "I"),
        )
        render_chunk = render_builder.finalize()
        self.surface_nodes = surface_nodes
        self.cut_nodes = cut_nodes
        return {
            "dimension": 3,
            "coordinate_unit": "m",
            "axes": ["x", "y", "z"],
            "counts": counts,
            "analysis_chunk": mesh_chunk,
            "arrays": arrays,
            "regions": regions,
            "boundaries": boundaries,
            "contacts": topology["contacts"],
            "orientation": topology["orientation"],
            "source": {
                "mesh_level": self.mesh_level,
                "format": "Gmsh MSH 2.2 ASCII",
                "coordinate_unit": "m",
                "source_mesh_sha256": self.source_mesh_sha256,
                "native_mesh_sha256": self.native_mesh_sha256,
                "topology_sha256": topology_hash(topology),
                "physical_surface_association": (
                    "Gmsh physical surface names are verified by frozen plane "
                    "and count; tetrahedron faces own exported connectivity"
                ),
            },
            "render_geometry": {
                "chunk": render_chunk,
                "surface": {
                    "source": "outward-oriented exterior tetrahedron faces",
                    "global_node_indices": surface_global,
                    "coordinates": surface_coordinates,
                    "triangles": surface_triangles_ref,
                },
                "cut_planes": [
                    {
                        "id": "centre-y",
                        "axis": cut_contract["axis"],
                        "position_m": cut_contract["position_m"],
                        "tolerance_m": tolerance,
                        "source": "conformal-tetrahedron-faces-on-plane",
                        "global_node_indices": cut_global,
                        "coordinates": cut_coordinates,
                        "triangles": cut_triangles_ref,
                        "supported_association": "node-first-order",
                    }
                ],
                "coordinate_encoding": {
                    "formula": "encoded=(coordinate-origin_m)/scale_m",
                    "origin_m": origin,
                    "scale_m": scale,
                    "value_type": "float32-le",
                    "maximum_abs_reconstruction_error_m": coordinate_error,
                    "threshold_m": coordinate_threshold,
                },
                "analysis_values_authoritative": True,
            },
        }

    def add_state(
        self,
        state_id: str,
        bias_v: float,
        solver: dict[str, Any],
        fields: dict[str, dict[str, Any]],
        terminals: dict[str, Any],
        diagnostics: dict[str, Any],
    ) -> None:
        if set(fields) != set(FIELD_CONTRACT):
            raise Symmetry3DContractError("solver state has an incomplete field set")
        analysis_builder = StreamingBinaryChunkBuilder(
            self.root, f"states/{state_id}.analysis.bin"
        )
        render_builder = StreamingBinaryChunkBuilder(
            self.root, f"states/{state_id}.render.bin"
        )
        metadata: dict[str, dict[str, Any]] = {}
        render_threshold = self.study["field_delivery"]["gpu_value_max_relative_error"]
        for key, (
            association,
            unit,
            basis_order,
            component_names,
        ) in FIELD_CONTRACT.items():
            components = fields[key]["components"]
            count = len(components[0])
            shape = [count] if len(component_names) == 1 else [count, 3]
            analysis = analysis_builder.add(
                key,
                "float64-le",
                shape,
                _interleave_components(components),
            )
            render = None
            if association == "node":
                values = components[0]
                surface_values = [values[index] for index in self.surface_nodes]
                cut_values = [values[index] for index in self.cut_nodes]
                relative_floor = RENDER_RELATIVE_FLOORS[key]
                conversion = encode_float32(
                    [*surface_values, *cut_values], relative_floor
                )
                if conversion.maximum_floor_relative_error > render_threshold:
                    raise Symmetry3DContractError(
                        f"float32 render error exceeds budget for {key}"
                    )
                surface = render_builder.add(
                    f"{key}-surface",
                    "float32-le",
                    [len(surface_values)],
                    surface_values,
                )
                cut = render_builder.add(
                    f"{key}-centre-y",
                    "float32-le",
                    [len(cut_values)],
                    cut_values,
                )
                render = {
                    "chunk_path": f"states/{state_id}.render.bin",
                    "surface": surface,
                    "cut_planes": {"centre-y": cut},
                    "conversion": {
                        "value_type": "float32-le",
                        "maximum_abs_reconstruction_error": (
                            conversion.maximum_abs_error
                        ),
                        "maximum_floor_relative_reconstruction_error": (
                            conversion.maximum_floor_relative_error
                        ),
                        "relative_floor": relative_floor,
                        "relative_threshold": render_threshold,
                        "analysis_values_authoritative": True,
                    },
                }
            name, symbol, transform, orientation = FIELD_PRESENTATION[key]
            metadata[key] = {
                "name": name,
                "symbol": symbol,
                "association": association,
                "topology_reference": {
                    "node": "mesh.arrays.nodes",
                    "edge": "mesh.arrays.edges",
                    "element-edge": "mesh.arrays.element_edges",
                }[association],
                "component_names": list(component_names),
                "unit": unit,
                "basis_order": basis_order,
                "analysis": analysis,
                "component_min": [min(values) for values in components],
                "component_max": [max(values) for values in components],
                "source_operation": (
                    f"DEVSIM {fields[key]['source_model']} model; explicit "
                    "native-to-SI conversion at the adapter boundary"
                ),
                "orientation": orientation,
                "display_transform": transform,
                "render": render,
            }
        analysis_chunk = analysis_builder.finalize()
        render_chunk = render_builder.finalize()
        self.states.append(
            {
                "id": state_id,
                "bias": {
                    "anode_v": bias_v,
                    "cathode_v": 0.0,
                    "anode_minus_cathode_v": bias_v,
                },
                "solver": solver,
                "analysis_chunk": analysis_chunk,
                "render_chunk": render_chunk,
                "fields": metadata,
                "terminals": terminals,
                "diagnostics": diagnostics,
            }
        )

    def finalize(self) -> Path:
        expected_ids = self.study["state_policy"]["accepted_state_ids"]
        if [state["id"] for state in self.states] != expected_ids:
            raise Symmetry3DContractError(
                "pending 3D bundle does not contain the exact accepted state order"
            )
        chunk_count = 2 + 2 * len(self.states)
        index = {
            "$schema": "../../../schemas/field-bundle-index.schema.json",
            "schema_version": "field-bundle-index/v0",
            "benchmark": {
                "id": self.study["id"],
                "schema_version": self.study["schema_version"],
                "sha256": self.study_sha256,
            },
            "provenance": {
                "producer": "physics-visualisations",
                "canonical_command": self.study["execution"]["canonical_command"],
                "solver": {
                    "name": "DEVSIM",
                    "version": self.solver_info["version"],
                    "license": self.solver_info["license"],
                    "website": self.solver_info["website"],
                    "direct_solver": self.solver_info["direct_solver"],
                    "math_libraries": self.solver_info["math_libraries"],
                    "numeric_precision": "extended",
                    "analysis_value_type": "float64-le",
                    "potential_solve": self.potential_solve,
                },
                "mesh_generator": {
                    "name": "Gmsh",
                    "version": "4.15.2",
                    "license": "GPL-2.0-or-later with Gmsh linking exception",
                    "operation": (
                        "OpenCASCADE transfinite tetrahedral generation, then "
                        "affine SI-metre to DEVSIM-centimetre conversion"
                    ),
                },
                "sources": self.study["inputs"],
                "unit_conversions": explicit_unit_conversions(self.study),
            },
            "model": {
                "dimension": 3,
                "temperature_k": self.base["material"]["temperature_k"],
                "statistics": self.base["physics"]["statistics"],
                "transport": self.base["physics"]["transport"],
                "flux_discretisation": self.base["physics"]["flux_discretisation"],
                "recombination": self.base["physics"]["recombination"],
                "material": self.base["material"],
                "doping": self.base["doping"],
                "contacts": self.base["contacts"],
                "sidewalls": self.study["geometry"]["sidewalls"],
                "validity_claim": self.study["validity_claim"],
            },
            "mesh": self.mesh,
            "states": self.states,
            "validation": {
                "status": "pending",
                "claim_level": "characterization-only",
                "report_path": None,
                "report_sha256": None,
                "gates": [],
                "warnings": [],
            },
            "content": {
                "hash_algorithm": "sha256",
                "chunk_count": chunk_count,
                "range_requests_supported": True,
                "index_contains_raw_arrays": False,
            },
            "limitations": self.study["limitations"],
        }
        path = self.root / "field-bundle-index.json"
        write_bundle_index(path, index)
        validate_bundle_index(path)
        return path


def _configure_precision(devsim: Any, precision: str) -> None:
    if precision not in {"extended", "double"}:
        raise Symmetry3DContractError(f"unsupported precision {precision}")
    enabled = precision == "extended"
    for parameter in ("extended_solver", "extended_model", "extended_equation"):
        devsim.set_parameter(name=parameter, value=enabled)


def _create_device(devsim: Any, native_mesh: Path) -> None:
    devsim.create_gmsh_mesh(mesh=MESH_NAME, file=str(native_mesh))
    devsim.add_gmsh_region(
        mesh=MESH_NAME,
        gmsh_name="Bulk",
        region=REGION,
        material="Si",
    )
    for gmsh_name, contact in (("Anode", "anode"), ("Cathode", "cathode")):
        devsim.add_gmsh_contact(
            mesh=MESH_NAME,
            gmsh_name=gmsh_name,
            region=REGION,
            name=contact,
            material="metal",
        )
    devsim.finalize_mesh(mesh=MESH_NAME)
    devsim.create_device(mesh=MESH_NAME, device=DEVICE)


def _state_biases(one_d: dict[str, Any]) -> dict[float, str]:
    return {
        state["bias"]["anode_minus_cathode_v"]: state["id"] for state in one_d["states"]
    }


def solve_level(
    study_path: Path,
    config_path: Path,
    mesh_spec_path: Path,
    mesh_si_path: Path,
    mesh_native_path: Path,
    output_path: Path,
    bundle_root: Path | None,
) -> dict[str, Any]:
    """Execute one bounded DEVSIM process; invoked by the serial parent runner."""
    study, study_hash, base, one_d, _ = load_3d_study(study_path)
    config = load_json(config_path)
    levels = {level["id"]: level for level in study["mesh_levels"]}
    if config["mesh_level"] not in levels:
        raise Symmetry3DContractError("solve config requests an unknown mesh level")
    level = levels[config["mesh_level"]]
    mesh_spec = load_json(mesh_spec_path)
    source = parse_msh22(mesh_si_path)
    state_ids = config["state_ids"]
    accepted_ids = study["state_policy"]["accepted_state_ids"]
    if any(state_id not in accepted_ids for state_id in state_ids):
        raise Symmetry3DContractError("solve config requests an unknown state")
    if config["emit_bundle"] and state_ids != accepted_ids:
        raise Symmetry3DContractError("only the exact full sweep may emit a bundle")

    import devsim
    from devsim.python_packages import model_create, simple_physics

    try:
        _configure_precision(devsim, config["precision"])
        solver_info = devsim.get_parameter(name="info")
        if solver_info["version"] != study["solver"]["required_version"]:
            raise Symmetry3DContractError("DEVSIM version changed")
        if config["precision"] == "extended" and not solver_info.get(
            "extended_precision", False
        ):
            raise Symmetry3DContractError("DEVSIM extended precision is unavailable")
        _create_device(devsim, mesh_native_path)
        topology, mapping = extract_topology(devsim, source, mesh_spec, study)
        if (
            len(topology["nodes"]) != level["expected_node_count"]
            or len(topology["tetrahedra"]) != level["expected_tetrahedron_count"]
        ):
            raise Symmetry3DContractError("solver topology differs from mesh level")
        _set_material_and_doping(
            devsim, model_create, simple_physics, base, DEVICE, REGION
        )
        _create_equations(devsim, model_create, simple_physics, base, DEVICE, REGION)
        potential_info = _solve(devsim, study["solver"]["potential_solve"])
        _enable_drift_diffusion(devsim, model_create, simple_physics, DEVICE, REGION)
        model_create.CreateNodeModel(
            DEVICE,
            REGION,
            "ChargeDensity",
            "ElectronCharge*(Holes-Electrons+NetDoping)",
        )
        model_create.CreateEdgeModel(
            DEVICE, REGION, "TotalCurrent", "ElectronCurrent+HoleCurrent"
        )
        for model in (
            "ElectricField",
            "ElectronCurrent",
            "HoleCurrent",
            "TotalCurrent",
        ):
            devsim.element_from_edge_model(
                device=DEVICE, region=REGION, edge_model=model
            )

        writer = None
        if config["emit_bundle"]:
            if bundle_root is None:
                raise Symmetry3DContractError("bundle output path is missing")
            writer = PendingBundleWriter(
                bundle_root,
                study,
                study_hash,
                base,
                _jsonable(solver_info),
                _solver_summary(potential_info),
                topology,
                config["mesh_level"],
                sha256_file(mesh_si_path),
                sha256_file(mesh_native_path),
            )

        bias_to_id = _state_biases(one_d)
        selected_biases = {
            bias for bias, state_id in bias_to_id.items() if state_id in state_ids
        }
        if set(state_ids) == set(study["state_policy"]["screen_state_ids"]):
            solve_path = [0.0, 0.1]
        else:
            solve_path = study["state_policy"]["continuation_path_v"]
        last_occurrence = {
            bias: max(index for index, value in enumerate(solve_path) if value == bias)
            for bias in selected_biases
        }
        settings = study["solver"][
            "tight_drift_diffusion_solve"
            if config["solver_tolerance"] == "tight"
            else "drift_diffusion_solve"
        ]
        states_by_id: dict[str, dict[str, Any]] = {}
        density_factor = study["unit_boundary"]["node_density_per_cm3_to_per_m3_factor"]
        for path_index, bias in enumerate(solve_path):
            devsim.set_parameter(device=DEVICE, name="anode_bias", value=bias)
            devsim.set_parameter(device=DEVICE, name="cathode_bias", value=0.0)
            solve_info = _solve(devsim, settings)
            if bias not in selected_biases or path_index != last_occurrence[bias]:
                continue
            state_id = bias_to_id[bias]
            node_fields = {
                "potential": source_order_node_values(
                    devsim,
                    "Potential",
                    mapping["source_index_by_internal"],
                    1.0,
                ),
                "electron_density": source_order_node_values(
                    devsim,
                    "Electrons",
                    mapping["source_index_by_internal"],
                    density_factor,
                ),
                "hole_density": source_order_node_values(
                    devsim,
                    "Holes",
                    mapping["source_index_by_internal"],
                    density_factor,
                ),
            }
            line, potential_range, carrier_range = _centreline_node_fields(
                topology, node_fields, study
            )
            edge = _edge_observables(
                devsim,
                topology,
                mapping,
                study,
                equilibrium=state_id == "equilibrium",
            )
            state = {
                "id": state_id,
                "bias_v": bias,
                "solver": _solver_summary(solve_info),
                "minimum_carrier_density_per_m3": min(
                    min(node_fields["electron_density"]),
                    min(node_fields["hole_density"]),
                ),
                "potential_transverse_range_v": potential_range,
                "carrier_transverse_range_decades": carrier_range,
                "node_line": line,
                **edge,
            }
            states_by_id[state_id] = state
            if writer is not None:
                fields = _extract_fields(devsim, mapping, study)
                writer.add_state(
                    state_id,
                    bias,
                    state["solver"],
                    fields,
                    state["terminals"],
                    {
                        key: value
                        for key, value in state.items()
                        if key
                        not in {
                            "id",
                            "bias_v",
                            "solver",
                            "node_line",
                            "edge_line_segments",
                            "terminals",
                        }
                    },
                )

        if set(states_by_id) != set(state_ids):
            raise Symmetry3DContractError("solver did not produce every selected state")
        bundle_path = writer.finalize() if writer is not None else None
        result = {
            "id": config["id"],
            "mesh_level": config["mesh_level"],
            "precision": config["precision"],
            "solver_tolerance": config["solver_tolerance"],
            "solver_info": {
                "version": solver_info["version"],
                "extended_precision_capability": solver_info["extended_precision"],
            },
            "potential_solve": _solver_summary(potential_info),
            "mesh": {
                "node_count": len(topology["nodes"]),
                "edge_count": len(topology["edges"]),
                "tetrahedron_count": len(topology["tetrahedra"]),
                "si_msh_sha256": sha256_file(mesh_si_path),
                "native_msh_sha256": sha256_file(mesh_native_path),
                "topology_sha256": topology_hash(topology),
            },
            "states": [states_by_id[state_id] for state_id in state_ids],
            "bundle_index": str(bundle_path) if bundle_path is not None else None,
        }
        write_json(output_path, result)
        return result
    finally:
        delete_device_and_mesh(devsim)


def _one_d_profiles(bundle: dict[str, Any]) -> dict[str, dict[str, Any]]:
    mesh = bundle["mesh"]
    result = {}
    for state in bundle["states"]:
        result[state["id"]] = {
            "node_line": {
                "x_m": [node[0] for node in mesh["nodes"]],
                "potential_v": state["fields"]["potential"]["values"],
                "electron_per_m3": state["fields"]["electron_density"]["values"],
                "hole_per_m3": state["fields"]["hole_density"]["values"],
            },
            "edge_line_segments": [
                [
                    mesh["nodes"][first][0],
                    mesh["nodes"][second][0],
                    state["fields"]["electric_field"]["values"][index],
                    state["fields"]["total_current_density"]["values"][index],
                ]
                for index, (first, second) in enumerate(mesh["elements"])
            ],
            "current_a_per_m2": state["terminals"]["anode"][
                "total_current_density_a_per_m2"
            ],
        }
    return result


def _two_d_profiles(study: dict[str, Any]) -> dict[str, dict[str, Any]]:
    path = ROOT / study["inputs"]["two_dimensional_reference"]["profile_path"]
    value = load_json(path)
    return {
        state["id"]: {
            "node_line": state["node_line"],
            "edge_line_segments": state["edge_line_segments"],
            "current_a_per_m2": state["anode_current_density_a_per_m2"],
        }
        for state in value["states"]
    }


def _independent_profiles(study: dict[str, Any]) -> dict[str, dict[str, Any]]:
    path = ROOT / study["inputs"]["independent_reference"]["reference_sweep_path"]
    value = load_json(path)
    return {state["id"]: state for state in value["body"]["reference"]["states"]}


def _state_map(run: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {state["id"]: state for state in run.get("states", [])}


def _local_gates(run: dict[str, Any], study: dict[str, Any]) -> list[dict[str, Any]]:
    acceptance = study["acceptance"]
    gates = []
    gates.append(
        _gate(
            f"{run['id']}:potential-solve-final-relative-error",
            run["potential_solve"]["final_relative_error"],
            acceptance["solver_final_relative_error"],
            "<=",
            "relative",
        )
    )
    for state in run.get("states", []):
        prefix = f"{run['id']}:{state['id']}"
        equilibrium = state["id"] == "equilibrium"
        terminals = state["terminals"]
        terminal_observed = (
            max(
                abs(terminals["anode"]["total_current_density_a_per_m2"]),
                abs(terminals["cathode"]["total_current_density_a_per_m2"]),
            )
            if equilibrium
            else state["terminal_balance_relative"]
        )
        gates.extend(
            [
                _gate(
                    f"{prefix}:solver-final-relative-error",
                    state["solver"]["final_relative_error"],
                    acceptance["solver_final_relative_error"],
                    "<=",
                    "relative",
                ),
                _gate(
                    f"{prefix}:positive-carriers",
                    state["minimum_carrier_density_per_m3"],
                    acceptance["positive_carrier_minimum_per_m3"],
                    ">=",
                    "m^-3",
                ),
                _gate(
                    f"{prefix}:terminal-balance",
                    terminal_observed,
                    acceptance["equilibrium_current_density_abs_a_per_m2"]
                    if equilibrium
                    else acceptance["terminal_balance_relative_error"],
                    "<=",
                    "A/m^2" if equilibrium else "relative",
                ),
                _gate(
                    f"{prefix}:current-uniformity",
                    state["current_uniformity"],
                    acceptance["equilibrium_current_density_abs_a_per_m2"]
                    if equilibrium
                    else acceptance["current_uniformity_relative_error"],
                    "<=",
                    "A/m^2" if equilibrium else "relative",
                ),
                _gate(
                    f"{prefix}:transverse-potential",
                    state["potential_transverse_range_v"],
                    acceptance["transverse_potential_range_v"],
                    "<=",
                    "V",
                ),
                _gate(
                    f"{prefix}:transverse-carriers",
                    state["carrier_transverse_range_decades"],
                    acceptance["transverse_carrier_range_decades"],
                    "<=",
                    "decades",
                ),
                _gate(
                    f"{prefix}:transverse-vector-components",
                    state["transverse_vector_component_relative"],
                    acceptance["transverse_vector_component_relative"],
                    "<=",
                    "relative",
                ),
            ]
        )
    return gates


def _profile_gates(
    prefix: str,
    metrics: dict[str, float],
    thresholds: dict[str, float],
    equilibrium: bool,
) -> list[dict[str, Any]]:
    result = []
    for name, observed in metrics.items():
        threshold = thresholds[name]
        unit = (
            "V"
            if "potential" in name
            else "decades"
            if "carrier" in name
            else "A/m^2"
            if equilibrium and name == "current_relative_error"
            else "relative"
        )
        result.append(_gate(f"{prefix}:{name}", observed, threshold, "<=", unit))
    return result


def analyze_screen(
    study: dict[str, Any],
    primary: dict[str, dict[str, Any]],
    tight: dict[str, Any],
    double: dict[str, Any] | None,
    one_d: dict[str, Any],
    independent: dict[str, Any],
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    acceptance = study["acceptance"]
    gates = []
    summaries: dict[str, Any] = {
        "mesh_comparisons": [],
        "fine_to_1d": [],
        "fine_to_2d": [],
        "fine_to_independent": [],
        "tolerance": [],
        "double_control": [],
    }
    for run in [*primary.values(), tight]:
        gates.extend(_local_gates(run, study))
    gates.append(
        _gate(
            "double-control:process-completed",
            float(double is not None),
            1.0,
            "==",
            "boolean",
        )
    )
    if double is not None:
        gates.extend(_local_gates(double, study))
    for coarser, finer in (("coarse", "medium"), ("medium", "fine")):
        first = _state_map(primary[coarser])
        second = _state_map(primary[finer])
        for state_id in study["state_policy"]["screen_state_ids"]:
            metrics = compare_profiles(first[state_id], second[state_id], study)
            if state_id == "equilibrium":
                metrics["current_relative_error"] = abs(
                    first[state_id]["current_a_per_m2"]
                    - second[state_id]["current_a_per_m2"]
                )
            summaries["mesh_comparisons"].append(
                {"coarser": coarser, "finer": finer, "state_id": state_id, **metrics}
            )
            thresholds = {
                "potential_probe_max_abs_error_v": acceptance[
                    "mesh_potential_probe_max_abs_error_v"
                ],
                "carrier_probe_max_abs_error_decades": acceptance[
                    "mesh_carrier_probe_max_abs_error_decades"
                ],
                "current_relative_error": acceptance[
                    "equilibrium_current_density_abs_a_per_m2"
                ]
                if state_id == "equilibrium"
                else acceptance["mesh_terminal_current_relative_change"],
                "electric_field_overlap_relative_l2": acceptance[
                    "mesh_electric_field_overlap_relative_l2"
                ],
                "electric_field_voltage_drop_relative_error": acceptance[
                    "mesh_electric_field_voltage_drop_relative_change"
                ],
            }
            gates.extend(
                _profile_gates(
                    f"mesh:{coarser}-{finer}:{state_id}",
                    metrics,
                    thresholds,
                    state_id == "equilibrium",
                )
            )

    references = {
        "1d": _one_d_profiles(one_d),
        "2d": _two_d_profiles(study),
    }
    fine = _state_map(primary["fine"])
    cross_thresholds = {
        "potential_probe_max_abs_error_v": acceptance[
            "cross_dimensional_potential_probe_max_abs_error_v"
        ],
        "carrier_probe_max_abs_error_decades": acceptance[
            "cross_dimensional_carrier_probe_max_abs_error_decades"
        ],
        "current_relative_error": acceptance[
            "cross_dimensional_nonzero_current_relative_error"
        ],
        "electric_field_overlap_relative_l2": acceptance[
            "cross_dimensional_electric_field_overlap_relative_l2"
        ],
        "electric_field_voltage_drop_relative_error": acceptance[
            "cross_dimensional_electric_field_voltage_drop_relative_error"
        ],
    }
    for dimension, values in references.items():
        for state_id in study["state_policy"]["screen_state_ids"]:
            metrics = compare_profiles(fine[state_id], values[state_id], study)
            thresholds = copy.deepcopy(cross_thresholds)
            if state_id == "equilibrium":
                metrics["current_relative_error"] = abs(
                    fine[state_id]["current_a_per_m2"]
                    - values[state_id]["current_a_per_m2"]
                )
                thresholds["current_relative_error"] = acceptance[
                    "equilibrium_current_density_abs_a_per_m2"
                ]
            summaries[f"fine_to_{dimension}"].append({"state_id": state_id, **metrics})
            gates.extend(
                _profile_gates(
                    f"fine-to-{dimension}:{state_id}",
                    metrics,
                    thresholds,
                    state_id == "equilibrium",
                )
            )

    independent_profiles = _independent_profiles(study)
    for state_id in study["state_policy"]["screen_state_ids"]:
        equilibrium = state_id == "equilibrium"
        metrics = compare_independent_profile(
            fine[state_id], independent_profiles[state_id]
        )
        summaries["fine_to_independent"].append({"state_id": state_id, **metrics})
        for name, observed in metrics.items():
            if name == "potential_max_abs_error_v":
                threshold = acceptance["independent_potential_max_abs_error_v"]
                unit = "V"
            elif name == "carrier_max_abs_error_decades":
                threshold = acceptance["independent_carrier_max_abs_error_decades"]
                unit = "decades"
            else:
                threshold = (
                    acceptance["equilibrium_current_density_abs_a_per_m2"]
                    if equilibrium
                    else acceptance["independent_current_relative_error"]
                )
                unit = "A/m^2" if equilibrium else "relative"
            gates.append(
                _gate(
                    f"fine-to-independent:{state_id}:{name}",
                    observed,
                    threshold,
                    "<=",
                    unit,
                )
            )
    required = study["inputs"]["independent_reference"]
    gates.extend(
        [
            _gate(
                "screen-independent-evidence:gate-count",
                len(independent["gates"]),
                required["required_gate_count"],
                "==",
                "count",
            ),
            _gate(
                "screen-independent-evidence:passed-gate-count",
                sum(gate["passed"] for gate in independent["gates"]),
                required["required_passed_gate_count"],
                "==",
                "count",
            ),
        ]
    )
    baseline = _state_map(primary["fine"])
    tightened = _state_map(tight)
    for state_id in study["state_policy"]["screen_state_ids"]:
        metrics = compare_profiles(baseline[state_id], tightened[state_id], study)
        if state_id == "equilibrium":
            metrics["current_relative_error"] = abs(
                baseline[state_id]["current_a_per_m2"]
                - tightened[state_id]["current_a_per_m2"]
            )
        summaries["tolerance"].append({"state_id": state_id, **metrics})
        thresholds = {
            "potential_probe_max_abs_error_v": acceptance[
                "tolerance_potential_probe_max_abs_error_v"
            ],
            "carrier_probe_max_abs_error_decades": acceptance[
                "tolerance_carrier_probe_max_abs_error_decades"
            ],
            "current_relative_error": acceptance[
                "equilibrium_current_density_abs_a_per_m2"
            ]
            if state_id == "equilibrium"
            else acceptance["tolerance_current_relative_change"],
            "electric_field_overlap_relative_l2": acceptance[
                "tolerance_electric_field_overlap_relative_l2"
            ],
            "electric_field_voltage_drop_relative_error": acceptance[
                "tolerance_electric_field_overlap_relative_l2"
            ],
        }
        gates.extend(
            _profile_gates(
                f"tolerance:fine:{state_id}",
                metrics,
                thresholds,
                state_id == "equilibrium",
            )
        )
    if double is not None:
        double_states = _state_map(double)
        for state_id in study["state_policy"]["screen_state_ids"]:
            metrics = compare_profiles(
                baseline[state_id], double_states[state_id], study
            )
            if state_id == "equilibrium":
                metrics["current_relative_error"] = abs(
                    baseline[state_id]["current_a_per_m2"]
                    - double_states[state_id]["current_a_per_m2"]
                )
            summaries["double_control"].append({"state_id": state_id, **metrics})
            thresholds = {
                "potential_probe_max_abs_error_v": acceptance[
                    "tolerance_potential_probe_max_abs_error_v"
                ],
                "carrier_probe_max_abs_error_decades": acceptance[
                    "tolerance_carrier_probe_max_abs_error_decades"
                ],
                "current_relative_error": acceptance[
                    "equilibrium_current_density_abs_a_per_m2"
                ]
                if state_id == "equilibrium"
                else acceptance["tolerance_current_relative_change"],
                "electric_field_overlap_relative_l2": acceptance[
                    "tolerance_electric_field_overlap_relative_l2"
                ],
                "electric_field_voltage_drop_relative_error": acceptance[
                    "tolerance_electric_field_overlap_relative_l2"
                ],
            }
            gates.extend(
                _profile_gates(
                    f"precision:fine-extended-vs-double:{state_id}",
                    metrics,
                    thresholds,
                    state_id == "equilibrium",
                )
            )
    return gates, summaries


def analyze_full(
    study: dict[str, Any],
    screen_gates: list[dict[str, Any]],
    screen_summaries: dict[str, Any],
    full: dict[str, Any],
    one_d: dict[str, Any],
    independent_report: dict[str, Any],
    bundle_index_path: Path,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Evaluate the full fine sweep without changing any frozen threshold."""
    acceptance = study["acceptance"]
    gates = copy.deepcopy(screen_gates)
    gates.extend(_local_gates(full, study))
    summaries: dict[str, Any] = {
        "screen": screen_summaries,
        "full_to_1d": [],
        "full_to_2d": [],
        "full_to_independent": [],
        "delivery": {},
        "independent_evidence": {
            "schema_version": independent_report["schema_version"],
            "status": independent_report["status"],
            "gate_count": len(independent_report["gates"]),
            "passed_gate_count": sum(
                gate["passed"] for gate in independent_report["gates"]
            ),
        },
    }
    full_states = _state_map(full)
    references = {
        "1d": _one_d_profiles(one_d),
        "2d": _two_d_profiles(study),
    }
    cross_thresholds = {
        "potential_probe_max_abs_error_v": acceptance[
            "cross_dimensional_potential_probe_max_abs_error_v"
        ],
        "carrier_probe_max_abs_error_decades": acceptance[
            "cross_dimensional_carrier_probe_max_abs_error_decades"
        ],
        "current_relative_error": acceptance[
            "cross_dimensional_nonzero_current_relative_error"
        ],
        "electric_field_overlap_relative_l2": acceptance[
            "cross_dimensional_electric_field_overlap_relative_l2"
        ],
        "electric_field_voltage_drop_relative_error": acceptance[
            "cross_dimensional_electric_field_voltage_drop_relative_error"
        ],
    }
    for dimension, values in references.items():
        for state_id in study["state_policy"]["accepted_state_ids"]:
            metrics = compare_profiles(full_states[state_id], values[state_id], study)
            thresholds = copy.deepcopy(cross_thresholds)
            equilibrium = state_id == "equilibrium"
            if equilibrium:
                metrics["current_relative_error"] = abs(
                    full_states[state_id]["current_a_per_m2"]
                    - values[state_id]["current_a_per_m2"]
                )
                thresholds["current_relative_error"] = acceptance[
                    "equilibrium_current_density_abs_a_per_m2"
                ]
            summaries[f"full_to_{dimension}"].append({"state_id": state_id, **metrics})
            gates.extend(
                _profile_gates(
                    f"full-to-{dimension}:{state_id}",
                    metrics,
                    thresholds,
                    equilibrium,
                )
            )

    independent = _independent_profiles(study)
    for state_id in study["state_policy"]["accepted_state_ids"]:
        equilibrium = state_id == "equilibrium"
        metrics = compare_independent_profile(
            full_states[state_id], independent[state_id]
        )
        summaries["full_to_independent"].append({"state_id": state_id, **metrics})
        for name, observed in metrics.items():
            if name == "potential_max_abs_error_v":
                threshold = acceptance["independent_potential_max_abs_error_v"]
                unit = "V"
            elif name == "carrier_max_abs_error_decades":
                threshold = acceptance["independent_carrier_max_abs_error_decades"]
                unit = "decades"
            else:
                threshold = (
                    acceptance["equilibrium_current_density_abs_a_per_m2"]
                    if equilibrium
                    else acceptance["independent_current_relative_error"]
                )
                unit = "A/m^2" if equilibrium else "relative"
            gates.append(
                _gate(
                    f"full-to-independent:{state_id}:{name}",
                    observed,
                    threshold,
                    "<=",
                    unit,
                )
            )

    required = study["inputs"]["independent_reference"]
    gates.extend(
        [
            _gate(
                "independent-evidence:gate-count",
                len(independent_report["gates"]),
                required["required_gate_count"],
                "==",
                "count",
            ),
            _gate(
                "independent-evidence:passed-gate-count",
                sum(gate["passed"] for gate in independent_report["gates"]),
                required["required_passed_gate_count"],
                "==",
                "count",
            ),
        ]
    )

    index = validate_bundle_index(bundle_index_path)
    expected_ids = study["state_policy"]["accepted_state_ids"]
    observed_ids = [state["id"] for state in index["states"]]
    coordinate = index["mesh"]["render_geometry"]["coordinate_encoding"]
    render_errors = [
        field["render"]["conversion"]["maximum_floor_relative_reconstruction_error"]
        for state in index["states"]
        for field in state["fields"].values()
        if field["render"] is not None
    ]
    summaries["delivery"] = {
        "index_path": str(bundle_index_path),
        "state_ids": observed_ids,
        "chunk_count": index["content"]["chunk_count"],
        "coordinate_max_abs_error_m": coordinate["maximum_abs_reconstruction_error_m"],
        "value_max_floor_relative_error": max(render_errors),
        "total_chunk_bytes": sum(
            chunk["byte_length"]
            for chunk in [
                index["mesh"]["analysis_chunk"],
                index["mesh"]["render_geometry"]["chunk"],
                *(
                    chunk
                    for state in index["states"]
                    for chunk in (state["analysis_chunk"], state["render_chunk"])
                ),
            ]
        ),
    }
    gates.extend(
        [
            _gate(
                "delivery:exact-state-order",
                float(observed_ids == expected_ids),
                1.0,
                "==",
                "boolean",
            ),
            _gate(
                "delivery:coordinate-float32-error",
                coordinate["maximum_abs_reconstruction_error_m"],
                study["field_delivery"]["gpu_coordinate_max_abs_error_m"],
                "<=",
                "m",
            ),
            _gate(
                "delivery:value-float32-error",
                max(render_errors),
                study["field_delivery"]["gpu_value_max_relative_error"],
                "<=",
                "relative",
            ),
            _gate(
                "delivery:chunk-index-and-hashes",
                1.0,
                1.0,
                "==",
                "boolean",
            ),
        ]
    )
    return gates, summaries


def _mesh_artifact_paths(output_dir: Path, level_id: str) -> dict[str, Path]:
    mesh_dir = output_dir / "meshes"
    return {
        "spec": mesh_dir / f"{level_id}.spec.json",
        "si": mesh_dir / f"{level_id}.si.msh",
        "native": mesh_dir / f"{level_id}.native-cm.msh",
        "audit": mesh_dir / f"{level_id}.audit.json",
        "log": mesh_dir / f"{level_id}.log",
    }


def _validate_json_artifact(
    value: dict[str, Any], schema_path: Path, label: str
) -> None:
    schema = load_json(schema_path)
    Draft202012Validator.check_schema(schema)
    errors = sorted(
        Draft202012Validator(schema).iter_errors(value),
        key=lambda error: list(error.absolute_path),
    )
    if errors:
        error = errors[0]
        location = ".".join(str(item) for item in error.absolute_path) or "<root>"
        raise Symmetry3DContractError(
            f"{label} schema violation at {location}: {error.message}"
        )


def _prepare_meshes(study: dict[str, Any], output_dir: Path) -> dict[str, Any]:
    levels: dict[str, Any] = {}
    for level in study["mesh_levels"]:
        paths = _mesh_artifact_paths(output_dir, level["id"])
        paths["spec"].parent.mkdir(parents=True, exist_ok=True)
        spec, audit, messages = generate_level_mesh(study, level, paths["si"])
        # gmsh_mesh_3d.audit_mesh also returns its parsed MSH object for
        # in-process callers.  That object is deliberately not evidence and is
        # not JSON serializable; persist only the independently recomputable
        # audit measurements and hashes.
        write_json(paths["spec"], spec)
        persisted_audit = {
            "$schema": LEVEL_AUDIT_SCHEMA_URI,
            "schema_version": "mesh-3d-level-audit/v0",
            "mesh_level": level["id"],
            "spec_sha256": sha256_file(paths["spec"]),
            "source_msh_sha256": sha256_file(paths["si"]),
            **{key: value for key, value in audit.items() if key != "mesh"},
        }
        _validate_json_artifact(
            persisted_audit, LEVEL_AUDIT_SCHEMA_PATH, "3D level audit"
        )
        write_json(paths["audit"], persisted_audit)
        paths["log"].write_text("\n".join(messages) + "\n", encoding="utf-8")
        native_hash = create_solver_native_mesh(
            paths["si"],
            paths["native"],
            study["unit_boundary"]["coordinate_m_to_cm_factor"],
            study["observable_definitions"]["coordinate_identity_tolerance_m"],
        )
        levels[level["id"]] = {
            "spec_sha256": sha256_file(paths["spec"]),
            "si_msh_sha256": sha256_file(paths["si"]),
            "native_msh_sha256": native_hash,
            "audit_sha256": sha256_file(paths["audit"]),
            "messages_sha256": sha256_file(paths["log"]),
            "topology_sha256": audit["topology_sha256"],
            "node_count": audit["metrics"]["node_count"],
            "tetrahedron_count": audit["metrics"]["tetrahedron_count"],
        }
    manifest_schema_path, manifest_schema_uri, manifest_schema_version = (
        _manifest_schema(study)
    )
    manifest = {
        "$schema": manifest_schema_uri,
        "schema_version": manifest_schema_version,
        "study": {
            "id": study["id"],
            "schema_version": study["schema_version"],
            "sha256": sha256_json(study),
        },
        "level_schema": {
            "uri": LEVEL_MESH_SCHEMA_URI,
            "sha256": sha256_file(LEVEL_MESH_SCHEMA_PATH),
        },
        "levels": levels,
    }
    if _is_v1(study):
        manifest["execution_policy"] = _execution_policy(study)
        manifest["execution_policy_sha256"] = _execution_policy_hash(study)
    _validate_json_artifact(manifest, manifest_schema_path, "3D mesh manifest")
    write_json(output_dir / "mesh-manifest.json", manifest)
    return manifest


def _run_level_process(
    study_path: Path,
    study: dict[str, Any],
    output_dir: Path,
    config: dict[str, Any],
    *,
    timeout_class: str = "screen",
    skip_reason: str | None = None,
) -> tuple[dict[str, Any] | None, dict[str, Any]]:
    if timeout_class not in {"screen", "full"}:
        raise Symmetry3DContractError("unknown direct-3D process timeout class")
    run_id = config["id"]
    config_path = output_dir / "solver-inputs" / f"{run_id}.json"
    raw_path = output_dir / "raw" / f"{run_id}.json"
    log_path = output_dir / "logs" / f"{run_id}.log"
    write_json(config_path, config)
    raw_path.parent.mkdir(parents=True, exist_ok=True)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    raw_path.unlink(missing_ok=True)
    mesh = _mesh_artifact_paths(output_dir, config["mesh_level"])
    command = [
        sys.executable,
        "-m",
        "physics_visualisations.symmetry_3d",
        "solve-level",
        "--study",
        str(study_path),
        "--config",
        str(config_path),
        "--mesh-spec",
        str(mesh["spec"]),
        "--mesh-si",
        str(mesh["si"]),
        "--mesh-native",
        str(mesh["native"]),
        "--output",
        str(raw_path),
    ]
    if config["emit_bundle"]:
        command.extend(["--bundle-root", str(output_dir / "field-bundle")])
    environment = os.environ.copy()
    for name in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
    ):
        environment[name] = "1"
    timeout_s = _execution_policy(study)["process_timeouts_s"][timeout_class]
    return_code: int | None = None
    outcome = "skipped"
    failure_reason = skip_reason
    if skip_reason is not None:
        log_path.write_text(f"[runner] skipped: {skip_reason}\n", encoding="utf-8")
    else:
        try:
            with log_path.open("w", encoding="utf-8") as log:
                completed = subprocess.run(
                    command,
                    cwd=ROOT,
                    env=environment,
                    stdout=log,
                    stderr=subprocess.STDOUT,
                    check=False,
                    timeout=timeout_s,
                )
            return_code = completed.returncode
            if return_code != 0:
                outcome = (
                    "resource-terminated"
                    if return_code in {-9, 137}
                    else "nonzero-exit"
                )
                failure_reason = f"solver process exited {return_code}"
            elif not raw_path.is_file():
                outcome = "output-missing"
                failure_reason = "solver process exited zero without an output file"
            else:
                outcome = "completed"
        except subprocess.TimeoutExpired:
            outcome = "timeout"
            failure_reason = f"solver process exceeded {timeout_s}s"
            with log_path.open("a", encoding="utf-8") as log:
                log.write(f"[runner] timeout after {timeout_s}s\n")
        except OSError as error:
            outcome = "launch-error"
            failure_reason = f"{type(error).__name__}: {error}"
            with log_path.open("a", encoding="utf-8") as log:
                log.write(f"[runner] launch error: {failure_reason}\n")
    metadata = {
        "id": run_id,
        "command": command,
        "outcome": outcome,
        "completed": outcome == "completed",
        "failure_reason": failure_reason,
        "return_code": return_code,
        "signal_number": -return_code
        if return_code is not None and return_code < 0
        else None,
        "possible_oom_or_forced_termination": return_code in {-9, 137},
        "config_sha256": sha256_file(config_path),
        "log_sha256": sha256_file(log_path),
        "output_sha256": sha256_file(raw_path) if raw_path.is_file() else None,
        "thread_count": 1,
        "timeout_s": timeout_s,
    }
    if _is_v1(study):
        metadata["timeout_class"] = timeout_class
    if outcome != "completed":
        return None, metadata
    try:
        return load_json(raw_path), metadata
    except (OSError, ValueError) as error:
        metadata["outcome"] = "invalid-output"
        metadata["completed"] = False
        metadata["failure_reason"] = f"{type(error).__name__}: {error}"
        return None, metadata


def _screen_configs(study: dict[str, Any]) -> list[dict[str, Any]]:
    state_ids = study["state_policy"]["screen_state_ids"]
    return [
        {
            "id": f"primary-{level['id']}",
            "mesh_level": level["id"],
            "state_ids": state_ids,
            "precision": "extended",
            "solver_tolerance": "baseline",
            "emit_bundle": False,
        }
        for level in study["mesh_levels"]
    ] + [
        {
            "id": control["id"],
            "mesh_level": control["mesh_level"],
            "state_ids": control["state_ids"],
            "precision": control["precision"],
            "solver_tolerance": control["solver_tolerance"],
            "emit_bundle": False,
        }
        for control in study["controls"]
    ]


def preflight(study_path: Path) -> dict[str, Any]:
    """Validate every immutable input and dependency without generating a mesh."""
    study, study_hash, _, _, independent = load_3d_study(study_path)
    report_schema_path, _, _ = _report_schema(study)
    decision_schema_path, _, _ = _decision_schema(study)
    manifest_schema_path, _, _ = _manifest_schema(study)
    for schema_path in (
        report_schema_path,
        decision_schema_path,
        manifest_schema_path,
    ):
        Draft202012Validator.check_schema(load_json(schema_path))
    seam = load_json(ROOT / study["inputs"]["mesh_seam"]["spec_path"])
    derived = [
        {
            "id": level["id"],
            "node_count": mesh_spec_for_level(study, seam, level)["acceptance"][
                "node_count"
            ],
            "tetrahedron_count": level["expected_tetrahedron_count"],
        }
        for level in study["mesh_levels"]
    ]
    import devsim
    import gmsh

    solver_info = devsim.get_parameter(name="info")
    if solver_info["version"] != study["solver"]["required_version"]:
        raise Symmetry3DContractError("DEVSIM preflight version mismatch")
    if not solver_info.get("extended_precision", False):
        raise Symmetry3DContractError("DEVSIM extended precision is unavailable")
    if gmsh.__version__ != "4.15.2":
        raise Symmetry3DContractError("Gmsh preflight version mismatch")
    fine = derived[-1]
    minimum_full_analysis_bytes = 11 * (
        6 * fine["node_count"] * 8 + 4 * 6 * fine["tetrahedron_count"] * 3 * 8
    )
    return {
        "status": "ready",
        "study_id": study["id"],
        "study_sha256": study_hash,
        "execution_policy": _execution_policy(study),
        "execution_policy_sha256": _execution_policy_hash(study),
        "devsim_version": solver_info["version"],
        "devsim_extended_precision": solver_info["extended_precision"],
        "gmsh_version": gmsh.__version__,
        "mesh_levels": derived,
        "screen_runs": _screen_configs(study),
        "process_timeout_map": {
            **{
                config["id"]: {
                    "class": "screen",
                    "timeout_s": _execution_policy(study)["process_timeouts_s"][
                        "screen"
                    ],
                }
                for config in _screen_configs(study)
            },
            "primary-fine-full": {
                "class": "full",
                "timeout_s": _execution_policy(study)["process_timeouts_s"]["full"],
            },
        },
        "independent_evidence": {
            "status": independent["status"],
            "passed_gate_count": sum(gate["passed"] for gate in independent["gates"]),
            "gate_count": len(independent["gates"]),
        },
        "first_run_artifacts": {
            "screen": (
                "three SI meshes, three affine centimetre meshes, audits, five "
                "serial solver inputs/logs, five compact profile results, and a "
                "screen decision; no field bundle"
            ),
            "conditional_full_bundle_minimum_analysis_bytes": (
                minimum_full_analysis_bytes
            ),
            "note": (
                "the minimum excludes unique-edge fields, mesh topology, render "
                "chunks, JSON, and filesystem overhead"
            ),
        },
        "canonical_screen_command": study["execution"]["screen_command"],
    }


def _report(
    study: dict[str, Any],
    study_hash: str,
    phase: str,
    gates: list[dict[str, Any]],
    summaries: dict[str, Any],
) -> dict[str, Any]:
    accepted = phase == "full" and all(gate["passed"] for gate in gates)
    report_schema_path, report_schema_uri, report_schema_version = _report_schema(study)
    report = {
        "$schema": report_schema_uri,
        "schema_version": report_schema_version,
        "study_id": study["id"],
        "study_sha256": study_hash,
        "status": "accepted" if accepted else "rejected",
        "claim_level": (
            "mesh-refined-3d-symmetry" if accepted else "characterization-only"
        ),
        "phase": phase,
        "input_hashes": {
            "study_sha256": study_hash,
            "one_dimensional_bundle_sha256": study["inputs"][
                "one_dimensional_reference"
            ]["bundle_sha256"],
            "two_dimensional_profile_sha256": study["inputs"][
                "two_dimensional_reference"
            ]["profile_sha256"],
            "independent_report_sha256": study["inputs"]["independent_reference"][
                "report_sha256"
            ],
            "independent_sweep_sha256": study["inputs"]["independent_reference"][
                "reference_sweep_sha256"
            ],
        },
        "gates": gates,
        "summaries": summaries,
        "warnings": [],
        "limitations": study["limitations"],
    }
    if _is_v1(study):
        report["execution_policy"] = _execution_policy(study)
        report["execution_policy_sha256"] = _execution_policy_hash(study)
    Draft202012Validator(load_json(report_schema_path)).validate(report)
    return report


def _write_screen_decision(path: Path, decision: dict[str, Any]) -> str:
    version = decision.get("schema_version")
    schema_path = (
        SCREEN_DECISION_V1_SCHEMA_PATH
        if version == "screen-decision-3d-symmetry/v1"
        else SCREEN_DECISION_SCHEMA_PATH
    )
    _validate_json_artifact(decision, schema_path, "direct-3D screen decision")
    return write_json(path, decision)


def _load_screen_decision(path: Path) -> dict[str, Any]:
    decision = load_json(path)
    version = decision.get("schema_version")
    if version == "screen-decision-3d-symmetry/v1":
        schema_path = SCREEN_DECISION_V1_SCHEMA_PATH
    elif version == "screen-decision-3d-symmetry/v0":
        schema_path = SCREEN_DECISION_SCHEMA_PATH
    else:
        raise Symmetry3DContractError("unsupported direct-3D decision version")
    _validate_json_artifact(decision, schema_path, "direct-3D screen decision")
    return decision


def _write_run_metadata(output_dir: Path, study: dict[str, Any]) -> None:
    policy = _execution_policy(study)
    metadata = {
        "python": platform.python_version(),
        "platform": platform.platform(),
        "thread_count": policy["thread_count"],
        "lockfile_sha256": sha256_file(ROOT / "uv.lock"),
    }
    if _is_v1(study):
        metadata["execution_policy"] = policy
        metadata["execution_policy_sha256"] = _execution_policy_hash(study)
    else:
        metadata["solver_process_timeout_s"] = policy["process_timeouts_s"]["screen"]
    write_json(
        output_dir / "environment.json",
        metadata,
    )


def _write_sha256s(output_dir: Path) -> None:
    paths = sorted(
        (
            path
            for path in output_dir.rglob("*")
            if path.is_file() and path.name != "SHA256SUMS"
        ),
        key=lambda path: str(path.relative_to(output_dir)),
    )
    (output_dir / "SHA256SUMS").write_text(
        "".join(
            f"{sha256_file(path)}  {path.relative_to(output_dir)}\n" for path in paths
        ),
        encoding="utf-8",
    )


def _verify_sha256s(output_dir: Path) -> None:
    checksum_path = output_dir / "SHA256SUMS"
    if not checksum_path.is_file():
        raise Symmetry3DContractError("run bundle is missing SHA256SUMS")
    entries: dict[str, str] = {}
    for line in checksum_path.read_text(encoding="utf-8").splitlines():
        try:
            expected, name = line.split("  ", 1)
        except ValueError as error:
            raise Symmetry3DContractError("malformed SHA256SUMS line") from error
        relative = Path(name)
        path = (output_dir / relative).resolve()
        if (
            len(expected) != 64
            or any(value not in "0123456789abcdef" for value in expected)
            or relative.is_absolute()
            or not path.is_relative_to(output_dir.resolve())
            or name in entries
        ):
            raise Symmetry3DContractError("unsafe or duplicate SHA256SUMS entry")
        entries[name] = expected
    actual = {
        str(path.relative_to(output_dir))
        for path in output_dir.rglob("*")
        if path.is_file() and path.name != "SHA256SUMS"
    }
    if set(entries) != actual:
        missing = sorted(actual - set(entries))
        stale = sorted(set(entries) - actual)
        raise Symmetry3DContractError(
            f"SHA256SUMS inventory mismatch: unlisted={missing}, stale={stale}"
        )
    if list(entries) != sorted(entries):
        raise Symmetry3DContractError("SHA256SUMS entries are not sorted")
    for name, expected in entries.items():
        path = output_dir / name
        if path.is_symlink() or sha256_file(path) != expected:
            raise Symmetry3DContractError(f"SHA256SUMS mismatch for {name}")


def _assert_execution_policy_record(
    artifact: dict[str, Any], study: dict[str, Any], label: str
) -> None:
    if not _is_v1(study):
        return
    policy = _execution_policy(study)
    if artifact.get("execution_policy") != policy or artifact.get(
        "execution_policy_sha256"
    ) != sha256_json(policy):
        raise Symmetry3DContractError(f"{label} execution policy changed")


def _assert_process_execution_policy(
    study: dict[str, Any], process: dict[str, Any], timeout_class: str
) -> None:
    policy = _execution_policy(study)
    expected_timeout = policy["process_timeouts_s"][timeout_class]
    if process.get("thread_count") != policy["thread_count"]:
        raise Symmetry3DContractError(
            f"process {process.get('id')} thread policy changed"
        )
    if process.get("timeout_s") != expected_timeout:
        raise Symmetry3DContractError(
            f"process {process.get('id')} {timeout_class} timeout changed"
        )
    if _is_v1(study) and process.get("timeout_class") != timeout_class:
        raise Symmetry3DContractError(
            f"process {process.get('id')} timeout class changed"
        )


def _validate_environment_policy(output_dir: Path, study: dict[str, Any]) -> None:
    if not _is_v1(study):
        return
    environment = load_json(output_dir / "environment.json")
    if environment.get("thread_count") != _execution_policy(study)["thread_count"]:
        raise Symmetry3DContractError("environment thread policy changed")
    _assert_execution_policy_record(environment, study, "environment")


def _validate_mesh_evidence(
    output_dir: Path, study: dict[str, Any], study_hash: str
) -> dict[str, Any]:
    manifest_path = output_dir / "mesh-manifest.json"
    manifest = load_json(manifest_path)
    manifest_schema_path, _, _ = _manifest_schema(study)
    _validate_json_artifact(manifest, manifest_schema_path, "3D mesh manifest")
    _assert_execution_policy_record(manifest, study, "mesh manifest")
    if manifest["study"] != {
        "id": study["id"],
        "schema_version": study["schema_version"],
        "sha256": study_hash,
    }:
        raise Symmetry3DContractError("mesh manifest study identity changed")
    if manifest["level_schema"] != {
        "uri": LEVEL_MESH_SCHEMA_URI,
        "sha256": sha256_file(LEVEL_MESH_SCHEMA_PATH),
    }:
        raise Symmetry3DContractError("mesh manifest level schema changed")
    for level in study["mesh_levels"]:
        level_id = level["id"]
        entry = manifest["levels"][level_id]
        paths = _mesh_artifact_paths(output_dir, level_id)
        expected_hashes = {
            "spec_sha256": paths["spec"],
            "si_msh_sha256": paths["si"],
            "native_msh_sha256": paths["native"],
            "audit_sha256": paths["audit"],
            "messages_sha256": paths["log"],
        }
        for name, path in expected_hashes.items():
            if entry[name] != sha256_file(path):
                raise Symmetry3DContractError(
                    f"mesh manifest hash mismatch for {level_id}:{name}"
                )
        spec = load_json(paths["spec"])
        _validate_json_artifact(
            spec, LEVEL_MESH_SCHEMA_PATH, f"{level_id} mesh specification"
        )
        audit = load_json(paths["audit"])
        _validate_json_artifact(
            audit, LEVEL_AUDIT_SCHEMA_PATH, f"{level_id} mesh audit"
        )
        if (
            audit["mesh_level"] != level_id
            or audit["spec_sha256"] != entry["spec_sha256"]
            or audit["source_msh_sha256"] != entry["si_msh_sha256"]
            or audit["topology_sha256"] != entry["topology_sha256"]
            or audit["metrics"]["node_count"] != entry["node_count"]
            or audit["metrics"]["tetrahedron_count"] != entry["tetrahedron_count"]
        ):
            raise Symmetry3DContractError(
                f"mesh audit/manifest linkage changed for {level_id}"
            )
        recomputed = audit_mesh(paths["si"], spec)
        recomputed_persisted = {
            "$schema": LEVEL_AUDIT_SCHEMA_URI,
            "schema_version": "mesh-3d-level-audit/v0",
            "mesh_level": level_id,
            "spec_sha256": entry["spec_sha256"],
            "source_msh_sha256": entry["si_msh_sha256"],
            **{key: value for key, value in recomputed.items() if key != "mesh"},
        }
        if sha256_json(audit) != sha256_json(recomputed_persisted):
            raise Symmetry3DContractError(
                f"persisted mesh audit differs from recomputation for {level_id}"
            )
    return manifest


def _load_process_result(
    output_dir: Path, metadata: dict[str, Any]
) -> dict[str, Any] | None:
    run_id = metadata["id"]
    paths = {
        "config_sha256": output_dir / "solver-inputs" / f"{run_id}.json",
        "log_sha256": output_dir / "logs" / f"{run_id}.log",
        "output_sha256": output_dir / "raw" / f"{run_id}.json",
    }
    for hash_name, path in paths.items():
        expected = metadata[hash_name]
        if expected is None:
            if path.is_file():
                raise Symmetry3DContractError(
                    f"undeclared process artifact exists for {run_id}:{path.name}"
                )
        elif not path.is_file() or sha256_file(path) != expected:
            raise Symmetry3DContractError(
                f"process artifact hash mismatch for {run_id}:{path.name}"
            )
    config = load_json(paths["config_sha256"])
    if config["id"] != run_id:
        raise Symmetry3DContractError(f"process config identity changed for {run_id}")
    if metadata["completed"]:
        return load_json(paths["output_sha256"])
    return None


def _recompute_screen_evidence(
    output_dir: Path,
    study: dict[str, Any],
    study_hash: str,
    one_d: dict[str, Any],
    independent: dict[str, Any],
    decision: dict[str, Any],
) -> tuple[list[dict[str, Any]], dict[str, Any], dict[str, dict[str, Any]]]:
    _assert_execution_policy_record(decision, study, "screen decision")
    if decision["phase"] != "screen":
        expected_gate = _gate("mesh-preparation:completed", 0.0, 1.0, "==", "boolean")
        log_path = output_dir / "logs" / "mesh-preparation.log"
        summaries = decision["summaries"]
        if (
            decision["gates"] != [expected_gate]
            or summaries.get("scientific_evaluation")
            != "not-run-because-mesh-preparation-failed"
            or summaries.get("log") != "logs/mesh-preparation.log"
            or not log_path.is_file()
            or summaries.get("log_sha256") != sha256_file(log_path)
        ):
            raise Symmetry3DContractError(
                "mesh-preparation decision differs from its hashed failure evidence"
            )
        return decision["gates"], decision["summaries"], {}
    manifest_path = output_dir / decision["mesh_manifest"]["path"]
    if sha256_file(manifest_path) != decision["mesh_manifest"]["sha256"]:
        raise Symmetry3DContractError("screen decision mesh manifest hash changed")
    _validate_mesh_evidence(output_dir, study, study_hash)
    expected_ids = [config["id"] for config in _screen_configs(study)]
    if [process["id"] for process in decision["processes"]] != expected_ids:
        raise Symmetry3DContractError("screen process order changed")
    for process in decision["processes"]:
        _assert_process_execution_policy(study, process, "screen")
    runs = {
        process["id"]: result
        for process in decision["processes"]
        if (result := _load_process_result(output_dir, process)) is not None
    }
    process_gates = [
        _gate(
            f"screen-process:{process['id']}:completed",
            float(process["completed"]),
            1.0,
            "==",
            "boolean",
        )
        for process in decision["processes"]
    ]
    summaries: dict[str, Any] = {
        "processes": decision["processes"],
        "scientific_evaluation": "not-run-because-a-screen-process-failed",
    }
    gates = process_gates
    if set(runs) == set(expected_ids):
        primary = {
            level["id"]: runs[f"primary-{level['id']}"]
            for level in study["mesh_levels"]
        }
        try:
            scientific_gates, scientific_summaries = analyze_screen(
                study,
                primary,
                runs["fine-extended-tight"],
                runs["fine-double-control"],
                one_d,
                independent,
            )
        except (
            KeyError,
            ValueError,
            ArithmeticError,
            Symmetry3DContractError,
        ) as error:
            gates.append(_gate("screen-analysis:completed", 0.0, 1.0, "==", "boolean"))
            summaries = {
                "processes": decision["processes"],
                "scientific_evaluation": "failed",
                "analysis_error": f"{type(error).__name__}: {error}",
            }
        else:
            gates.extend(scientific_gates)
            summaries = scientific_summaries
            summaries["processes"] = decision["processes"]
            summaries["scientific_evaluation"] = "completed"
    expected_status = "passed" if all(gate["passed"] for gate in gates) else "failed"
    if (
        sha256_json(gates) != sha256_json(decision["gates"])
        or sha256_json(summaries) != sha256_json(decision["summaries"])
        or decision["status"] != expected_status
        or decision["full_sweep_permitted"] != (expected_status == "passed")
    ):
        raise Symmetry3DContractError(
            "screen decision differs from independently recomputed evidence"
        )
    return gates, summaries, runs


def _remove_failed_full_index(output_dir: Path) -> dict[str, Any]:
    index_path = output_dir / "field-bundle" / "field-bundle-index.json"
    removed_hash = sha256_file(index_path) if index_path.is_file() else None
    index_path.unlink(missing_ok=True)
    return {
        "canonical_index_path": "field-bundle/field-bundle-index.json",
        "canonical_index_removed": removed_hash is not None,
        "removed_index_sha256": removed_hash,
        "accepted_or_renderable_index_present": False,
    }


def _failed_full_evidence(
    screen_gates: list[dict[str, Any]],
    screen_summaries: dict[str, Any],
    processes: list[dict[str, Any]],
    bundle_disposition: dict[str, Any],
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    full_process = processes[-1]
    gates = copy.deepcopy(screen_gates)
    gates.append(
        _gate(
            "full-process:primary-fine-full:completed",
            float(full_process["completed"]),
            1.0,
            "==",
            "boolean",
        )
    )
    summaries = {
        "screen": screen_summaries,
        "processes": processes,
        "full_scientific_evaluation": "not-run-because-full-process-failed",
        "failed_full_bundle": bundle_disposition,
    }
    return gates, summaries


def _validate_failed_full_disposition(
    output_dir: Path, disposition: dict[str, Any]
) -> None:
    expected_keys = {
        "canonical_index_path",
        "canonical_index_removed",
        "removed_index_sha256",
        "accepted_or_renderable_index_present",
    }
    removed_hash = disposition.get("removed_index_sha256")
    valid_hash = (
        isinstance(removed_hash, str)
        and len(removed_hash) == 64
        and all(value in "0123456789abcdef" for value in removed_hash)
    )
    if (
        set(disposition) != expected_keys
        or disposition.get("canonical_index_path")
        != "field-bundle/field-bundle-index.json"
        or not isinstance(disposition.get("canonical_index_removed"), bool)
        or (removed_hash is not None and not valid_hash)
        or disposition.get("canonical_index_removed") != valid_hash
        or disposition.get("accepted_or_renderable_index_present") is not False
        or (output_dir / "field-bundle" / "field-bundle-index.json").exists()
    ):
        raise Symmetry3DContractError(
            "failed full sweep exposes or misreports a canonical field-bundle index"
        )


def build_study(
    study_path: Path, output_dir: Path, *, screen_only: bool
) -> dict[str, Any]:
    study, study_hash, _, one_d, independent = load_3d_study(study_path)
    _, decision_schema_uri, decision_schema_version = _decision_schema(study)
    output_dir.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(study_path, output_dir / "study.json")
    try:
        _prepare_meshes(study, output_dir)
    except Exception as error:
        log_path = output_dir / "logs" / "mesh-preparation.log"
        log_path.parent.mkdir(parents=True, exist_ok=True)
        log_path.write_text(traceback.format_exc(), encoding="utf-8")
        failure = {
            "$schema": decision_schema_uri,
            "schema_version": decision_schema_version,
            "phase": "mesh-preparation",
            "status": "failed",
            "study_id": study["id"],
            "study_sha256": study_hash,
            "mesh_manifest": None,
            "gates": [
                _gate(
                    "mesh-preparation:completed",
                    0.0,
                    1.0,
                    "==",
                    "boolean",
                )
            ],
            "summaries": {
                "scientific_evaluation": "not-run-because-mesh-preparation-failed",
                "mesh_preparation_error": f"{type(error).__name__}: {error}",
                "log": "logs/mesh-preparation.log",
                "log_sha256": sha256_file(log_path),
            },
            "processes": [],
            "double_control": {"status": "not-run-because-mesh-preparation-failed"},
            "full_sweep_permitted": False,
        }
        if _is_v1(study):
            failure["execution_policy"] = _execution_policy(study)
            failure["execution_policy_sha256"] = _execution_policy_hash(study)
        _write_screen_decision(output_dir / "screen-decision.json", failure)
        _write_run_metadata(output_dir, study)
        _write_sha256s(output_dir)
        return failure
    runs: dict[str, dict[str, Any]] = {}
    process_metadata = []
    prior_failure: str | None = None
    for config in _screen_configs(study):
        result, metadata = _run_level_process(
            study_path,
            study,
            output_dir,
            config,
            timeout_class="screen",
            skip_reason=prior_failure,
        )
        process_metadata.append(metadata)
        if result is not None:
            runs[config["id"]] = result
        elif prior_failure is None:
            prior_failure = (
                f"not run because the acceptance-gating {config['id']} lane "
                f"ended with {metadata['outcome']}"
            )
    process_gates = [
        _gate(
            f"screen-process:{metadata['id']}:completed",
            float(metadata["completed"]),
            1.0,
            "==",
            "boolean",
        )
        for metadata in process_metadata
    ]
    required_run_ids = {config["id"] for config in _screen_configs(study)}
    screen_summaries: dict[str, Any] = {
        "processes": copy.deepcopy(process_metadata),
        "scientific_evaluation": "not-run-because-a-screen-process-failed",
    }
    screen_gates = process_gates
    if set(runs) == required_run_ids:
        primary = {
            level["id"]: runs[f"primary-{level['id']}"]
            for level in study["mesh_levels"]
        }
        try:
            scientific_gates, scientific_summaries = analyze_screen(
                study,
                primary,
                runs["fine-extended-tight"],
                runs["fine-double-control"],
                one_d,
                independent,
            )
        except (
            KeyError,
            ValueError,
            ArithmeticError,
            Symmetry3DContractError,
        ) as error:
            screen_gates.append(
                _gate(
                    "screen-analysis:completed",
                    0.0,
                    1.0,
                    "==",
                    "boolean",
                )
            )
            screen_summaries = {
                "processes": copy.deepcopy(process_metadata),
                "scientific_evaluation": "failed",
                "analysis_error": f"{type(error).__name__}: {error}",
            }
        else:
            screen_gates.extend(scientific_gates)
            screen_summaries = scientific_summaries
            screen_summaries["processes"] = copy.deepcopy(process_metadata)
            screen_summaries["scientific_evaluation"] = "completed"
    screen_decision = {
        "$schema": decision_schema_uri,
        "schema_version": decision_schema_version,
        "phase": "screen",
        "status": (
            "passed" if all(gate["passed"] for gate in screen_gates) else "failed"
        ),
        "study_id": study["id"],
        "study_sha256": study_hash,
        "mesh_manifest": {
            "path": "mesh-manifest.json",
            "sha256": sha256_file(output_dir / "mesh-manifest.json"),
        },
        "gates": screen_gates,
        "summaries": screen_summaries,
        "processes": copy.deepcopy(process_metadata),
        "double_control": (
            {
                "status": "completed",
                "process_id": "fine-double-control",
                "output_sha256": next(
                    process["output_sha256"]
                    for process in process_metadata
                    if process["id"] == "fine-double-control"
                ),
            }
            if "fine-double-control" in runs
            else {
                "status": "failed-acceptance-gating-control",
                "log": "logs/fine-double-control.log",
            }
        ),
        "full_sweep_permitted": all(gate["passed"] for gate in screen_gates),
    }
    if _is_v1(study):
        screen_decision["execution_policy"] = _execution_policy(study)
        screen_decision["execution_policy_sha256"] = _execution_policy_hash(study)
    _write_screen_decision(output_dir / "screen-decision.json", screen_decision)
    _write_run_metadata(output_dir, study)
    if screen_only:
        _write_sha256s(output_dir)
        return screen_decision
    if not screen_decision["full_sweep_permitted"]:
        report = _report(study, study_hash, "screen", screen_gates, screen_summaries)
        write_json(output_dir / "validation-report.json", report)
        _write_sha256s(output_dir)
        return report

    full_config = {
        "id": "primary-fine-full",
        "mesh_level": "fine",
        "state_ids": study["state_policy"]["accepted_state_ids"],
        "precision": "extended",
        "solver_tolerance": "baseline",
        "emit_bundle": True,
    }
    full, metadata = _run_level_process(
        study_path,
        study,
        output_dir,
        full_config,
        timeout_class="full",
    )
    if full is None:
        process_metadata.append(metadata)
        disposition = _remove_failed_full_index(output_dir)
        gates, summaries = _failed_full_evidence(
            screen_gates,
            screen_summaries,
            process_metadata,
            disposition,
        )
        report = _report(study, study_hash, "full", gates, summaries)
        write_json(output_dir / "validation-report.json", report)
        (output_dir / "README.md").write_text(
            "# Direct 3D p-n junction symmetry study\n\n"
            "Status: **rejected**; the primary fine full-sweep process failed.\n\n"
            "No canonical field-bundle index is retained, so this result cannot "
            "render or activate downstream current transfer.\n",
            encoding="utf-8",
        )
        _write_sha256s(output_dir)
        return report
    process_metadata.append(metadata)
    bundle_path = output_dir / "field-bundle" / "field-bundle-index.json"
    gates, summaries = analyze_full(
        study,
        screen_gates,
        screen_summaries,
        full,
        one_d,
        independent,
        bundle_path,
    )
    summaries["processes"] = process_metadata
    report = _report(study, study_hash, "full", gates, summaries)
    report_path = output_dir / "validation-report.json"
    report_hash = write_json(report_path, report)
    index = load_json(bundle_path)
    index["validation"] = {
        "status": report["status"],
        "claim_level": report["claim_level"],
        "report_path": "../validation-report.json",
        "report_sha256": report_hash,
        "gates": report["gates"],
        "warnings": report["warnings"],
    }
    write_bundle_index(bundle_path, index)
    validate_bundle_index(bundle_path, require_accepted=report["status"] == "accepted")
    (output_dir / "README.md").write_text(
        "# Direct 3D p-n junction symmetry study\n\n"
        f"Status: **{report['status']}**; "
        f"{sum(gate['passed'] for gate in gates)}/{len(gates)} gates passed.\n\n"
        "The result is bounded to full-face contacts and insulating sidewalls.\n",
        encoding="utf-8",
    )
    _write_sha256s(output_dir)
    return report


def _validate_existing(study_path: Path, output_dir: Path) -> dict[str, Any]:
    study, study_hash, _, one_d, independent = load_3d_study(study_path)
    _verify_sha256s(output_dir)
    _validate_environment_policy(output_dir, study)
    screen_path = output_dir / "screen-decision.json"
    if not screen_path.is_file():
        raise Symmetry3DContractError("screen decision is missing")
    screen = _load_screen_decision(screen_path)
    if screen["study_id"] != study["id"] or screen["study_sha256"] != study_hash:
        raise Symmetry3DContractError("screen decision study hash changed")
    screen_gates, screen_summaries, _ = _recompute_screen_evidence(
        output_dir,
        study,
        study_hash,
        one_d,
        independent,
        screen,
    )
    report_path = output_dir / "validation-report.json"
    if report_path.is_file():
        report = load_json(report_path)
        report_schema_path, _, _ = _report_schema(study)
        Draft202012Validator(load_json(report_schema_path)).validate(report)
        _assert_execution_policy_record(report, study, "validation report")
        if report["study_sha256"] != study_hash:
            raise Symmetry3DContractError("validation report study hash changed")
        if report["phase"] == "screen":
            expected_report = _report(
                study,
                study_hash,
                "screen",
                screen_gates,
                screen_summaries,
            )
        else:
            processes = report["summaries"].get("processes", [])
            if (
                len(processes) != len(screen["processes"]) + 1
                or processes[:-1] != screen["processes"]
                or processes[-1].get("id") != "primary-fine-full"
            ):
                raise Symmetry3DContractError("full report process evidence changed")
            _assert_process_execution_policy(study, processes[-1], "full")
            full = _load_process_result(output_dir, processes[-1])
            if full is None:
                disposition = report["summaries"].get("failed_full_bundle", {})
                _validate_failed_full_disposition(output_dir, disposition)
                full_gates, full_summaries = _failed_full_evidence(
                    screen_gates,
                    screen_summaries,
                    processes,
                    disposition,
                )
                expected_report = _report(
                    study,
                    study_hash,
                    "full",
                    full_gates,
                    full_summaries,
                )
            else:
                bundle_path = output_dir / "field-bundle" / "field-bundle-index.json"
                full_gates, full_summaries = analyze_full(
                    study,
                    screen_gates,
                    screen_summaries,
                    full,
                    one_d,
                    independent,
                    bundle_path,
                )
                full_summaries["processes"] = processes
                expected_report = _report(
                    study,
                    study_hash,
                    "full",
                    full_gates,
                    full_summaries,
                )
                index = validate_bundle_index(
                    bundle_path, require_accepted=report["status"] == "accepted"
                )
                report_reference = (
                    bundle_path.parent / index["validation"]["report_path"]
                ).resolve()
                if (
                    report_reference != report_path.resolve()
                    or index["validation"]["report_sha256"] != sha256_file(report_path)
                    or index["validation"]["status"] != report["status"]
                    or index["validation"]["claim_level"] != report["claim_level"]
                ):
                    raise Symmetry3DContractError(
                        "field-bundle index/report hash linkage changed"
                    )
        if sha256_json(expected_report) != sha256_json(report):
            raise Symmetry3DContractError(
                "validation report differs from independently recomputed evidence"
            )
        return report
    return screen


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="python -m physics_visualisations.symmetry_3d"
    )
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ("preflight", "screen", "generate"):
        command = commands.add_parser(name)
        command.add_argument("--study", type=Path, default=DEFAULT_STUDY_PATH)
        if name != "preflight":
            command.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    solve = commands.add_parser("solve-level")
    solve.add_argument("--study", type=Path, required=True)
    solve.add_argument("--config", type=Path, required=True)
    solve.add_argument("--mesh-spec", type=Path, required=True)
    solve.add_argument("--mesh-si", type=Path, required=True)
    solve.add_argument("--mesh-native", type=Path, required=True)
    solve.add_argument("--output", type=Path, required=True)
    solve.add_argument("--bundle-root", type=Path)
    validate = commands.add_parser("validate")
    validate.add_argument("--study", type=Path, default=DEFAULT_STUDY_PATH)
    validate.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    args = parser.parse_args(argv)
    if args.command == "preflight":
        print(_jsonable(preflight(args.study)))
        return 0
    if args.command == "solve-level":
        solve_level(
            args.study,
            args.config,
            args.mesh_spec,
            args.mesh_si,
            args.mesh_native,
            args.output,
            args.bundle_root,
        )
        return 0
    if args.command == "validate":
        result = _validate_existing(args.study, args.output_dir)
    else:
        result = build_study(
            args.study, args.output_dir, screen_only=args.command == "screen"
        )
    print(
        f"{result['status']}: "
        f"{sum(gate['passed'] for gate in result.get('gates', []))}/"
        f"{len(result.get('gates', []))} gates"
    )
    return 0 if result["status"] in {"accepted", "passed"} else 1


if __name__ == "__main__":
    raise SystemExit(main())
