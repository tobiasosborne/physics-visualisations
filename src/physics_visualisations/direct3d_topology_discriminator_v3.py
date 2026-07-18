"""No-solve discriminator for new Gmsh-owned direct-3D topology families."""

from __future__ import annotations

import argparse
import copy
import json
import math
import platform
import shutil
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator

from . import direct3d_geometry_discriminator as v2
from .devsim_3d_adapter import create_solver_native_mesh
from .gmsh_mesh_3d import ParsedMsh22, parse_msh22
from .io import load_json, sha256_bytes, write_json

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_BENCHMARK = (
    ROOT / "benchmarks" / "pn-junction-3d-topology-discriminator-v3.json"
)
DEFAULT_OUTPUT_DIR = (
    ROOT / "runs" / "2026-07-16-pn-junction-3d-topology-discriminator-v3"
)
BENCHMARK_SCHEMA = (
    ROOT / "schemas" / "benchmark-3d-topology-discriminator-v3.schema.json"
)
REPORT_SCHEMA = ROOT / "schemas" / "report-3d-topology-discriminator-v3.schema.json"
REPORT_SCHEMA_URI = (
    "https://physics-visualisations.local/schemas/"
    "report-3d-topology-discriminator-v3.schema.json"
)
DISCRIMINATOR_SOURCE = Path(__file__).resolve()
V2_AUDIT_SOURCE = Path(v2.__file__).resolve()
GMSH_PARSER_SOURCE = ROOT / "src" / "physics_visualisations" / "gmsh_mesh_3d.py"
DEVSIM_MESH_ADAPTER_SOURCE = (
    ROOT / "src" / "physics_visualisations" / "devsim_3d_adapter.py"
)

AUTOMORPHISMS = ("reflect_y", "reflect_z", "rotate_yz_180", "exchange_yz")
DOWNSTREAM_GATE_NAMES = (
    "edge-couple-built-in-replay",
    "edge-node-volume-built-in-replay",
    "node-volume-built-in-replay",
    "total-dual-volume",
    "finite-edge-couples",
    "nonnegative-edge-couples",
    "minimum-edge-couple",
    "physical-triangle-ownership",
    "physical-face-coverage",
    "x-flux-row-invariance",
    "normalized-coefficient-invariance",
    "quadratic-patch-row-invariance",
    "local-delaunay",
    "tetrahedron-aspect",
    "tetrahedron-mean-ratio-quality",
    *(f"volume-{name}" for name in AUTOMORPHISMS),
)


class TopologyDiscriminatorError(RuntimeError):
    """Raised when the v3 no-solve evidence contract is violated."""


def _sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def _root_path(relative: str) -> Path:
    path = (ROOT / relative).resolve()
    if not path.is_relative_to(ROOT):
        raise TopologyDiscriminatorError(f"path escapes repository root: {relative}")
    return path


def _schema_errors(value: dict[str, Any], schema_path: Path) -> list[str]:
    schema = load_json(schema_path)
    Draft202012Validator.check_schema(schema)
    errors = sorted(
        Draft202012Validator(schema).iter_errors(value),
        key=lambda error: list(error.absolute_path),
    )
    return [
        f"{'.'.join(str(item) for item in error.absolute_path) or '<root>'}: "
        f"{error.message}"
        for error in errors
    ]


def _verify_predecessor(contract: dict[str, Any]) -> None:
    predecessor = contract["predecessor_v2"]
    for path_key, hash_key in (
        ("benchmark_path", "benchmark_sha256"),
        ("report_path", "report_sha256"),
        ("checksums_path", "checksums_sha256"),
    ):
        path = _root_path(predecessor[path_key])
        if not path.is_file() or _sha256_file(path) != predecessor[hash_key]:
            raise TopologyDiscriminatorError(
                f"v2 predecessor hash mismatch: {predecessor[path_key]}"
            )
    retained = v2.validate(
        _root_path(predecessor["benchmark_path"]),
        _root_path(predecessor["report_path"]),
    )
    if (
        retained["status"] != predecessor["required_status"]
        or retained["pde_solve_performed"]
        or retained["admitted_arrangements"]
    ):
        raise TopologyDiscriminatorError("v2 predecessor decision changed")


def load_contract(path: Path) -> tuple[dict[str, Any], str]:
    contract = load_json(path)
    errors = _schema_errors(contract, BENCHMARK_SCHEMA)
    if errors:
        raise TopologyDiscriminatorError(f"benchmark schema violation: {errors[0]}")
    geometry = contract["geometry"]
    if not 0.0 < geometry["junction_x_m"] < geometry["length_m"]:
        raise TopologyDiscriminatorError("junction must be inside the device")
    if len({item["id"] for item in contract["candidates"]}) != len(
        contract["candidates"]
    ):
        raise TopologyDiscriminatorError("candidate identifiers are not unique")
    _verify_predecessor(contract)
    return contract, _sha256_file(path)


def _audit_contract(contract: dict[str, Any]) -> dict[str, Any]:
    value = copy.deepcopy(contract)
    value["mesh"] = {
        "coordinate_identity_tolerance_m": contract["diagnostics"][
            "coordinate_identity_tolerance_m"
        ]
    }
    return value


def _gmsh_start(name: str) -> Any:
    import gmsh

    gmsh.initialize([name], readConfigFiles=False)
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.option.setNumber("General.NumThreads", 1)
    gmsh.option.setNumber("Mesh.MaxNumThreads1D", 1)
    gmsh.option.setNumber("Mesh.MaxNumThreads2D", 1)
    gmsh.option.setNumber("Mesh.MaxNumThreads3D", 1)
    gmsh.logger.start()
    return gmsh


def _gmsh_finish(gmsh: Any) -> list[str]:
    messages = list(gmsh.logger.get())
    gmsh.logger.stop()
    gmsh.finalize()
    return messages


def _set_mesh_output_options(gmsh: Any, contract: dict[str, Any]) -> None:
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.option.setNumber("Mesh.Binary", 0)
    gmsh.option.setNumber("Mesh.SaveAll", 0)
    gmsh.option.setNumber("Mesh.RandomFactor", 1e-9)
    gmsh.option.setNumber("Mesh.RandomSeed", contract["execution"]["random_seed"])


def _set_physical_groups(
    gmsh: Any,
    groups: dict[str, list[int]],
    contract: dict[str, Any],
) -> None:
    for name in ("Bulk", "Anode", "Cathode", "Junction", "Sidewalls"):
        definition = contract["physical_groups"][name]
        tags = groups[name]
        if not tags:
            raise TopologyDiscriminatorError(f"empty physical group {name}")
        gmsh.model.addPhysicalGroup(definition["dimension"], tags, definition["tag"])
        gmsh.model.setPhysicalName(definition["dimension"], definition["tag"], name)


def _surface_x_bounds(gmsh: Any, tag: int) -> tuple[float, float]:
    bounds = gmsh.model.getBoundingBox(2, tag)
    return float(bounds[0]), float(bounds[3])


def _generate_symmetric_extrusion(
    output_path: Path,
    candidate: dict[str, Any],
    contract: dict[str, Any],
) -> list[str]:
    gmsh = _gmsh_start(f"direct3d-v3-{candidate['id']}")
    try:
        gmsh.model.add(candidate["id"])
        geometry = contract["geometry"]
        width = geometry["width_m"]
        depth = geometry["depth_m"]
        junction = geometry["junction_x_m"]
        remaining = geometry["length_m"] - junction
        geo = gmsh.model.geo
        transverse = (
            (-width / 2.0, -depth / 2.0),
            (0.0, -depth / 2.0),
            (width / 2.0, -depth / 2.0),
            (width / 2.0, 0.0),
            (width / 2.0, depth / 2.0),
            (0.0, depth / 2.0),
            (-width / 2.0, depth / 2.0),
            (-width / 2.0, 0.0),
        )
        boundary = [geo.addPoint(0.0, y, z) for y, z in transverse]
        centre = geo.addPoint(0.0, 0.0, 0.0)
        boundary_lines = [
            geo.addLine(boundary[index], boundary[(index + 1) % 8])
            for index in range(8)
        ]
        radial_lines = [geo.addLine(centre, point) for point in boundary]
        anode_surfaces = []
        for index in range(8):
            loop = geo.addCurveLoop(
                [
                    radial_lines[index],
                    boundary_lines[index],
                    -radial_lines[(index + 1) % 8],
                ]
            )
            surface = geo.addPlaneSurface([loop])
            anode_surfaces.append(surface)
        for line in boundary_lines + radial_lines:
            geo.mesh.setTransfiniteCurve(line, 2)
        for surface in anode_surfaces:
            geo.mesh.setTransfiniteSurface(surface)
        geo.extrude(
            [(2, surface) for surface in anode_surfaces],
            junction,
            0.0,
            0.0,
            numElements=[candidate["x_layers_per_half"]],
            recombine=False,
        )
        geo.synchronize()
        tolerance = contract["diagnostics"]["coordinate_identity_tolerance_m"]
        junction_surfaces = [
            tag
            for _, tag in gmsh.model.getEntities(2)
            if all(
                abs(value - junction) <= tolerance
                for value in _surface_x_bounds(gmsh, tag)
            )
        ]
        if len(junction_surfaces) != 8:
            raise TopologyDiscriminatorError(
                "symmetric extrusion did not preserve eight junction triangles"
            )
        geo.extrude(
            [(2, surface) for surface in junction_surfaces],
            remaining,
            0.0,
            0.0,
            numElements=[candidate["x_layers_per_half"]],
            recombine=False,
        )
        geo.synchronize()
        groups = {
            "Bulk": [tag for _, tag in gmsh.model.getEntities(3)],
            "Anode": [],
            "Cathode": [],
            "Junction": [],
            "Sidewalls": [],
        }
        for _, tag in gmsh.model.getEntities(2):
            lower, upper = _surface_x_bounds(gmsh, tag)
            upward, _ = gmsh.model.getAdjacencies(2, tag)
            if abs(lower) <= tolerance and abs(upper) <= tolerance:
                groups["Anode"].append(tag)
            elif all(
                abs(value - geometry["length_m"]) <= tolerance
                for value in (lower, upper)
            ):
                groups["Cathode"].append(tag)
            elif all(abs(value - junction) <= tolerance for value in (lower, upper)):
                groups["Junction"].append(tag)
            elif len(upward) == 1:
                groups["Sidewalls"].append(tag)
        _set_physical_groups(gmsh, groups, contract)
        _set_mesh_output_options(gmsh, contract)
        gmsh.model.mesh.generate(3)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        gmsh.write(str(output_path))
        return list(gmsh.logger.get())
    finally:
        _gmsh_finish(gmsh)


def _generate_native_3d(
    output_path: Path,
    candidate: dict[str, Any],
    contract: dict[str, Any],
) -> list[str]:
    gmsh = _gmsh_start(f"direct3d-v3-{candidate['id']}")
    try:
        factor = contract["unit_boundary"]["coordinate_m_to_cm_factor"]
        geometry = contract["geometry"]
        length = geometry["length_m"] * factor
        junction = geometry["junction_x_m"] * factor
        width = geometry["width_m"] * factor
        depth = geometry["depth_m"] * factor
        gmsh.option.setNumber("Geometry.Tolerance", 1e-10)
        gmsh.model.add(candidate["id"])
        occ = gmsh.model.occ
        left = occ.addBox(
            0.0,
            -width / 2.0,
            -depth / 2.0,
            junction,
            width,
            depth,
        )
        right = occ.addBox(
            junction,
            -width / 2.0,
            -depth / 2.0,
            length - junction,
            width,
            depth,
        )
        occ.fragment([(3, left)], [(3, right)])
        occ.synchronize()
        groups = {
            "Bulk": [tag for _, tag in gmsh.model.getEntities(3)],
            "Anode": [],
            "Cathode": [],
            "Junction": [],
            "Sidewalls": [],
        }
        tolerance_cm = (
            contract["diagnostics"]["coordinate_identity_tolerance_m"] * factor
        )
        for _, tag in gmsh.model.getEntities(2):
            x_coordinate = float(occ.getCenterOfMass(2, tag)[0])
            upward, _ = gmsh.model.getAdjacencies(2, tag)
            if abs(x_coordinate) <= tolerance_cm:
                groups["Anode"].append(tag)
            elif abs(x_coordinate - length) <= tolerance_cm:
                groups["Cathode"].append(tag)
            elif abs(x_coordinate - junction) <= tolerance_cm and len(upward) == 2:
                groups["Junction"].append(tag)
            else:
                groups["Sidewalls"].append(tag)
        _set_physical_groups(gmsh, groups, contract)
        mesh_size = candidate["mesh_size_m"] * factor
        gmsh.model.mesh.setSize(gmsh.model.getEntities(0), mesh_size)
        gmsh.option.setNumber("Mesh.MeshSizeMin", mesh_size)
        gmsh.option.setNumber("Mesh.MeshSizeMax", mesh_size)
        gmsh.option.setNumber("Mesh.Algorithm", 5)
        gmsh.option.setNumber("Mesh.Algorithm3D", candidate["algorithm_3d"])
        gmsh.option.setNumber("Mesh.Optimize", 0)
        gmsh.option.setNumber("Mesh.OptimizeNetgen", 0)
        _set_mesh_output_options(gmsh, contract)
        gmsh.model.mesh.generate(3)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        gmsh.write(str(output_path))
        return list(gmsh.logger.get())
    finally:
        _gmsh_finish(gmsh)


def _coordinate_key(
    coordinate: tuple[float, float, float], tolerance: float
) -> tuple[int, int, int]:
    return tuple(int(round(value / tolerance)) for value in coordinate)  # type: ignore[return-value]


def _canonical_elements(
    mesh: ParsedMsh22,
    coordinate_factor: float,
    tolerance_m: float,
) -> list[tuple[int, int, tuple[tuple[int, int, int], ...]]]:
    return sorted(
        (
            element.element_type,
            element.physical_tag,
            tuple(
                sorted(
                    _coordinate_key(
                        tuple(
                            coordinate_factor * value for value in mesh.nodes[node_tag]
                        ),  # type: ignore[arg-type]
                        tolerance_m,
                    )
                    for node_tag in element.node_tags
                )
            ),
        )
        for element in mesh.elements
    )


def _scale_native_mesh_to_si(
    native_path: Path,
    si_path: Path,
    contract: dict[str, Any],
) -> list[str]:
    gmsh = _gmsh_start("direct3d-v3-native-to-si")
    try:
        gmsh.open(str(native_path))
        factor = contract["unit_boundary"]["coordinate_cm_to_m_factor"]
        gmsh.model.mesh.affineTransform(
            [factor, 0, 0, 0, 0, factor, 0, 0, 0, 0, factor, 0]
        )
        _set_mesh_output_options(gmsh, contract)
        gmsh.write(str(si_path))
        messages = list(gmsh.logger.get())
    finally:
        _gmsh_finish(gmsh)
    native = parse_msh22(native_path)
    si_mesh = parse_msh22(si_path)
    tolerance = contract["diagnostics"]["coordinate_identity_tolerance_m"]
    if native.physical_groups != si_mesh.physical_groups or _canonical_elements(
        native, factor, tolerance
    ) != _canonical_elements(si_mesh, 1.0, tolerance):
        raise TopologyDiscriminatorError(
            "native-centimetre to SI conversion changed mesh identity"
        )
    return messages


def _topology_sha256(mesh: ParsedMsh22, tolerance: float) -> str:
    value = _canonical_elements(mesh, 1.0, tolerance)
    return sha256_bytes(
        json.dumps(value, separators=(",", ":"), sort_keys=True).encode("utf-8")
    )


def _mesh_preflight(mesh: ParsedMsh22, contract: dict[str, Any]) -> dict[str, Any]:
    expected_groups = {
        (definition["dimension"], definition["tag"], name)
        for name, definition in contract["physical_groups"].items()
    }
    observed_groups = {
        (group.dimension, group.tag, group.name) for group in mesh.physical_groups
    }
    if observed_groups != expected_groups:
        raise TopologyDiscriminatorError("physical-group identity changed")
    tetrahedra = v2._bulk_tetrahedra(mesh, contract)
    physical_volume = 0.0
    positive = 0
    nonpositive = 0
    minimum_normalized = math.inf
    for tetrahedron in tetrahedra:
        points = tuple(mesh.nodes[tag] for tag in tetrahedron)
        signed_six_volume = v2._tetrahedron_signed_six_volume(points)
        physical_volume += abs(signed_six_volume) / 6.0
        if signed_six_volume > 0.0:
            positive += 1
        else:
            nonpositive += 1
        maximum_edge = max(
            v2._norm(v2._sub(points[first], points[second]))
            for first, second in v2.LOCAL_EDGES
        )
        normalized = abs(signed_six_volume) / maximum_edge**3
        minimum_normalized = min(minimum_normalized, normalized)
    expected_volume = (
        contract["geometry"]["length_m"]
        * contract["geometry"]["width_m"]
        * contract["geometry"]["depth_m"]
    )
    tolerance = contract["diagnostics"]["coordinate_identity_tolerance_m"]
    return {
        "node_count": len(mesh.nodes),
        "triangle_count": sum(element.element_type == 2 for element in mesh.elements),
        "tetrahedron_count": len(tetrahedra),
        "physical_volume_m3": physical_volume,
        "physical_volume_relative_error": abs(physical_volume / expected_volume - 1.0),
        "positive_orientation_count": positive,
        "nonpositive_orientation_count": nonpositive,
        "minimum_normalized_six_volume": minimum_normalized,
        "topology_sha256": _topology_sha256(mesh, tolerance),
    }


def _surface_automorphisms(
    mesh: ParsedMsh22, contract: dict[str, Any]
) -> dict[str, float]:
    anode_tag = contract["physical_groups"]["Anode"]["tag"]
    triangles = [
        tuple(element.node_tags)
        for element in mesh.elements
        if element.element_type == 2 and element.physical_tag == anode_tag
    ]
    if not triangles:
        raise TopologyDiscriminatorError("anode surface has no triangles")
    tolerance = contract["diagnostics"]["coordinate_identity_tolerance_m"]
    original = {
        tuple(sorted(_coordinate_key(mesh.nodes[tag], tolerance) for tag in triangle))
        for triangle in triangles
    }

    def transformed_faces(transform: Any) -> set[Any]:
        return {
            tuple(
                sorted(
                    _coordinate_key(transform(mesh.nodes[tag]), tolerance)
                    for tag in triangle
                )
            )
            for triangle in triangles
        }

    transforms = {
        "reflect_y": lambda value: (value[0], -value[1], value[2]),
        "reflect_z": lambda value: (value[0], value[1], -value[2]),
        "rotate_yz_180": lambda value: (value[0], -value[1], -value[2]),
        "exchange_yz": lambda value: (value[0], value[2], value[1]),
    }
    return {
        name: len(original & transformed_faces(transform)) / len(original)
        for name, transform in transforms.items()
    }


def _gate(
    name: str,
    observed: float | int,
    threshold: float | int,
    operator: str,
    unit: str,
) -> dict[str, Any]:
    if operator == "<=":
        passed = observed <= threshold
    elif operator == ">=":
        passed = observed >= threshold
    else:
        raise TopologyDiscriminatorError(f"unsupported gate operator {operator}")
    return {
        "name": name,
        "observed": observed,
        "threshold": threshold,
        "operator": operator,
        "unit": unit,
        "passed": passed,
    }


def _preflight_gates(
    preflight: dict[str, Any],
    surface_automorphisms: dict[str, float],
    contract: dict[str, Any],
) -> list[dict[str, Any]]:
    admission = contract["admission"]
    gates = [
        _gate(
            "deterministic-topology",
            int(preflight["topology_repeat_matches"]),
            int(admission["deterministic_topology"]),
            ">=",
            "boolean",
        ),
        _gate(
            "physical-volume",
            preflight["physical_volume_relative_error"],
            admission["physical_volume_relative_error"],
            "<=",
            "relative",
        ),
        _gate(
            "positive-tetrahedron-orientation",
            preflight["nonpositive_orientation_count"],
            0,
            "<=",
            "count",
        ),
        _gate(
            "minimum-normalized-six-volume",
            preflight["minimum_normalized_six_volume"],
            admission["minimum_normalized_six_volume"],
            ">=",
            "normalized",
        ),
    ]
    gates.extend(
        _gate(
            f"surface-{name}",
            value,
            admission["minimum_automorphism_preserved_fraction"],
            ">=",
            "fraction",
        )
        for name, value in surface_automorphisms.items()
    )
    return gates


def _max_global_scaled_error(
    first: dict[Any, float], second: dict[Any, float], floor: float
) -> float:
    if set(first) != set(second):
        raise TopologyDiscriminatorError("built-in/replay association sets differ")
    scale = max(
        floor,
        *(abs(value) for value in first.values()),
        *(abs(value) for value in second.values()),
    )
    return max(abs(first[key] - second[key]) for key in first) / scale


def _audit_candidate_v3(
    source_path: Path,
    native_path: Path,
    contract: dict[str, Any],
) -> tuple[dict[str, Any], str, dict[str, Any]]:
    audit_contract = _audit_contract(contract)
    source = parse_msh22(source_path)
    replay = v2._replay_geometry(source, audit_contract)
    built_in, log, solver_info = v2._devsim_geometry(
        source, native_path, audit_contract
    )
    admission = contract["admission"]
    global_errors = {
        "edge_couple_builtin_replay_max_global_scaled_error": (
            _max_global_scaled_error(
                replay["edge_couples"],
                built_in["edge_couples"],
                admission["edge_couple_comparison_floor_m2"],
            )
        ),
        "edge_node_volume_builtin_replay_max_global_scaled_error": (
            _max_global_scaled_error(
                replay["edge_node_volumes"],
                built_in["edge_node_volumes"],
                admission["node_volume_comparison_floor_m3"],
            )
        ),
        "node_volume_builtin_replay_max_global_scaled_error": (
            _max_global_scaled_error(
                replay["node_volumes"],
                built_in["node_volumes"],
                admission["node_volume_comparison_floor_m3"],
            )
        ),
    }
    pointwise_errors = {
        "edge_couple_builtin_replay_max_pointwise_scaled_error": (
            v2._max_scaled_error(
                replay["edge_couples"],
                built_in["edge_couples"],
                admission["edge_couple_comparison_floor_m2"],
            )
        ),
        "edge_node_volume_builtin_replay_max_pointwise_scaled_error": (
            v2._max_scaled_error(
                replay["edge_node_volumes"],
                built_in["edge_node_volumes"],
                admission["node_volume_comparison_floor_m3"],
            )
        ),
        "node_volume_builtin_replay_max_pointwise_scaled_error": (
            v2._max_scaled_error(
                replay["node_volumes"],
                built_in["node_volumes"],
                admission["node_volume_comparison_floor_m3"],
            )
        ),
    }
    built_in_couples = list(built_in["edge_couples"].values())
    nonfinite = sum(not math.isfinite(value) for value in built_in_couples)
    if nonfinite:
        raise TopologyDiscriminatorError("DEVSIM produced non-finite EdgeCouple")
    physical_volume = replay["mesh"]["physical_volume_m3"]
    raw = {
        "mesh": replay["mesh"],
        "topology": replay["topology"],
        "circumcentres": replay["circumcentres"],
        "dual": {
            "builtin_edge_couple_sum_m2": sum(built_in_couples),
            "replay_edge_couple_sum_m2": sum(replay["edge_couples"].values()),
            "builtin_edge_node_volume_sum_m3": sum(
                built_in["edge_node_volumes"].values()
            ),
            "replay_edge_node_volume_sum_m3": sum(replay["edge_node_volumes"].values()),
            "builtin_node_volume_sum_m3": sum(built_in["node_volumes"].values()),
            "replay_node_volume_sum_m3": sum(replay["node_volumes"].values()),
            "dual_to_physical_volume_ratio": (
                sum(built_in["node_volumes"].values()) / physical_volume
            ),
            **global_errors,
            **pointwise_errors,
            "nonfinite_edge_couple_count": nonfinite,
            "negative_edge_couple_count": sum(
                value < 0.0 for value in built_in_couples
            ),
            "minimum_edge_couple_m2": min(built_in_couples),
        },
        "row_invariance": v2._row_invariance(
            source,
            built_in["edge_couples"],
            built_in["node_volumes"],
            audit_contract,
        ),
        "quality": replay["quality"],
        "automorphisms": replay["automorphisms"],
    }
    return raw, log, solver_info


def _audit_summary(raw: dict[str, Any]) -> dict[str, Any]:
    return {
        "dual": {
            name: raw["dual"][name]
            for name in (
                "dual_to_physical_volume_ratio",
                "edge_couple_builtin_replay_max_global_scaled_error",
                "edge_node_volume_builtin_replay_max_global_scaled_error",
                "node_volume_builtin_replay_max_global_scaled_error",
                "edge_couple_builtin_replay_max_pointwise_scaled_error",
                "edge_node_volume_builtin_replay_max_pointwise_scaled_error",
                "node_volume_builtin_replay_max_pointwise_scaled_error",
                "nonfinite_edge_couple_count",
                "negative_edge_couple_count",
                "minimum_edge_couple_m2",
            )
        },
        "topology": {
            name: raw["topology"][name]
            for name in ("ownership_mismatch_count", "coverage_mismatch_count")
        },
        "row_invariance": {
            name: raw["row_invariance"][name]
            for name in (
                "maximum_x_flux_weight_imbalance",
                "maximum_normalized_coefficient_deviation",
                "maximum_quadratic_row_relative_spread",
            )
        },
        "circumcentres": {
            name: raw["circumcentres"][name]
            for name in (
                "outside_count",
                "boundary_count",
                "strictly_inside_count",
                "minimum_barycentric_coordinate",
                "delaunay_violation_count",
            )
        },
        "quality": copy.deepcopy(raw["quality"]),
        "volume_automorphisms": copy.deepcopy(raw["automorphisms"]),
    }


def _downstream_gates(
    raw: dict[str, Any], contract: dict[str, Any]
) -> list[dict[str, Any]]:
    admission = contract["admission"]
    dual = raw["dual"]
    topology = raw["topology"]
    row = raw["row_invariance"]
    quality = raw["quality"]
    gates = [
        _gate(
            "edge-couple-built-in-replay",
            dual["edge_couple_builtin_replay_max_global_scaled_error"],
            admission["builtin_replay_max_global_scaled_error"],
            "<=",
            "global-scaled-error",
        ),
        _gate(
            "edge-node-volume-built-in-replay",
            dual["edge_node_volume_builtin_replay_max_global_scaled_error"],
            admission["builtin_replay_max_global_scaled_error"],
            "<=",
            "global-scaled-error",
        ),
        _gate(
            "node-volume-built-in-replay",
            dual["node_volume_builtin_replay_max_global_scaled_error"],
            admission["builtin_replay_max_global_scaled_error"],
            "<=",
            "global-scaled-error",
        ),
        _gate(
            "total-dual-volume",
            abs(dual["dual_to_physical_volume_ratio"] - 1.0),
            admission["dual_to_physical_volume_relative_error"],
            "<=",
            "relative",
        ),
        _gate(
            "finite-edge-couples",
            dual["nonfinite_edge_couple_count"],
            0,
            "<=",
            "count",
        ),
        _gate(
            "nonnegative-edge-couples",
            dual["negative_edge_couple_count"],
            0,
            "<=",
            "count",
        ),
        _gate(
            "minimum-edge-couple",
            dual["minimum_edge_couple_m2"],
            admission["minimum_edge_couple_m2"],
            ">=",
            "m^2",
        ),
        _gate(
            "physical-triangle-ownership",
            topology["ownership_mismatch_count"],
            admission["ownership_mismatch_count"],
            "<=",
            "count",
        ),
        _gate(
            "physical-face-coverage",
            topology["coverage_mismatch_count"],
            admission["coverage_mismatch_count"],
            "<=",
            "count",
        ),
        _gate(
            "x-flux-row-invariance",
            row["maximum_x_flux_weight_imbalance"],
            admission["maximum_x_flux_weight_imbalance"],
            "<=",
            "relative",
        ),
        _gate(
            "normalized-coefficient-invariance",
            row["maximum_normalized_coefficient_deviation"],
            admission["maximum_normalized_coefficient_deviation"],
            "<=",
            "relative",
        ),
        _gate(
            "quadratic-patch-row-invariance",
            row["maximum_quadratic_row_relative_spread"],
            admission["maximum_quadratic_row_relative_spread"],
            "<=",
            "relative",
        ),
        _gate(
            "tetrahedron-aspect",
            quality["maximum_tet_edge_to_min_altitude"],
            admission["maximum_tet_edge_to_min_altitude"],
            "<=",
            "edge/min-altitude",
        ),
        _gate(
            "tetrahedron-mean-ratio-quality",
            quality["minimum_mean_ratio_quality"],
            admission["minimum_mean_ratio_quality"],
            ">=",
            "normalized",
        ),
    ]
    gates.append(
        _gate(
            "local-delaunay",
            raw["circumcentres"]["delaunay_violation_count"],
            admission["delaunay_violation_count"],
            "<=",
            "count",
        )
    )
    gates.extend(
        _gate(
            f"volume-{name}",
            value,
            admission["minimum_automorphism_preserved_fraction"],
            ">=",
            "fraction",
        )
        for name, value in raw["automorphisms"].items()
    )
    return gates


def _write_text(path: Path, value: str) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(value, encoding="utf-8")
    return _sha256_file(path)


def _candidate_paths(root: Path, identifier: str) -> dict[str, Path]:
    return {
        "primary_si": root / "meshes" / f"{identifier}.primary.si.msh",
        "repeat_si": root / "meshes" / f"{identifier}.repeat.si.msh",
        "primary_native": root / "meshes" / f"{identifier}.primary.native-cm.msh",
        "repeat_native": root / "meshes" / f"{identifier}.repeat.native-cm.msh",
        "primary_log": root / "logs" / f"{identifier}.primary.gmsh.log",
        "repeat_log": root / "logs" / f"{identifier}.repeat.gmsh.log",
        "conversion_log": root / "logs" / f"{identifier}.conversion.log",
        "devsim_log": root / "logs" / f"{identifier}.devsim.log",
        "raw_audit": root / "audits" / f"{identifier}.raw.json",
    }


def _generate_candidate_meshes(
    root: Path,
    candidate: dict[str, Any],
    contract: dict[str, Any],
) -> dict[str, Path]:
    paths = _candidate_paths(root, candidate["id"])
    if candidate["family"] == "reflection-symmetric-yz-extrusion":
        primary_messages = _generate_symmetric_extrusion(
            paths["primary_si"], candidate, contract
        )
        repeat_messages = _generate_symmetric_extrusion(
            paths["repeat_si"], candidate, contract
        )
        create_solver_native_mesh(
            paths["primary_si"],
            paths["primary_native"],
            contract["unit_boundary"]["coordinate_m_to_cm_factor"],
            contract["diagnostics"]["coordinate_identity_tolerance_m"],
        )
        create_solver_native_mesh(
            paths["repeat_si"],
            paths["repeat_native"],
            contract["unit_boundary"]["coordinate_m_to_cm_factor"],
            contract["diagnostics"]["coordinate_identity_tolerance_m"],
        )
        conversion_messages = [
            "Gmsh affine SI-m to DEVSIM-native-cm conversion applied and "
            "association identity verified."
        ]
    else:
        primary_messages = _generate_native_3d(
            paths["primary_native"], candidate, contract
        )
        repeat_messages = _generate_native_3d(
            paths["repeat_native"], candidate, contract
        )
        conversion_messages = _scale_native_mesh_to_si(
            paths["primary_native"], paths["primary_si"], contract
        )
        conversion_messages.extend(
            _scale_native_mesh_to_si(
                paths["repeat_native"], paths["repeat_si"], contract
            )
        )
    _write_text(paths["primary_log"], "\n".join(primary_messages) + "\n")
    _write_text(paths["repeat_log"], "\n".join(repeat_messages) + "\n")
    _write_text(paths["conversion_log"], "\n".join(conversion_messages) + "\n")
    return paths


def _evaluate_candidate(
    candidate: dict[str, Any],
    paths: dict[str, Path],
    contract: dict[str, Any],
    *,
    write_raw_audit: bool,
) -> tuple[dict[str, Any], dict[str, Any] | None]:
    primary_mesh = parse_msh22(paths["primary_si"])
    repeat_mesh = parse_msh22(paths["repeat_si"])
    primary_preflight = _mesh_preflight(primary_mesh, contract)
    repeat_preflight = _mesh_preflight(repeat_mesh, contract)
    primary_preflight.update(
        {
            "repeat_topology_sha256": repeat_preflight["topology_sha256"],
            "topology_repeat_matches": (
                primary_preflight["topology_sha256"]
                == repeat_preflight["topology_sha256"]
            ),
            "primary_mesh_sha256": _sha256_file(paths["primary_si"]),
            "repeat_mesh_sha256": _sha256_file(paths["repeat_si"]),
            "raw_mesh_bytes_repeat_match": (
                paths["primary_si"].read_bytes() == paths["repeat_si"].read_bytes()
            ),
        }
    )
    surface_automorphisms = _surface_automorphisms(primary_mesh, contract)
    gates = _preflight_gates(primary_preflight, surface_automorphisms, contract)
    hard_preflight_names = {
        "deterministic-topology",
        "physical-volume",
        "positive-tetrahedron-orientation",
        "minimum-normalized-six-volume",
    }
    failed_hard = [
        gate
        for gate in gates
        if gate["name"] in hard_preflight_names and not gate["passed"]
    ]
    raw_audit = None
    solver_info = None
    if failed_hard:
        failure = {
            "stage": "mesh-preflight",
            "reason": "; ".join(
                f"{gate['name']} observed {gate['observed']} "
                f"{gate['operator']} {gate['threshold']} failed"
                for gate in failed_hard
            ),
        }
        not_evaluated = list(DOWNSTREAM_GATE_NAMES)
        status = "rejected-pre-import"
        audit = None
        if write_raw_audit:
            _write_text(
                paths["devsim_log"],
                "DEVSIM import not attempted: " + failure["reason"] + "\n",
            )
    else:
        try:
            raw_audit, devsim_log, solver_info = _audit_candidate_v3(
                paths["primary_si"],
                paths["primary_native"],
                contract,
            )
        except Exception as error:
            failure = {
                "stage": "devsim-import",
                "reason": f"{type(error).__name__}: {error}",
            }
            not_evaluated = list(DOWNSTREAM_GATE_NAMES)
            status = "rejected-pre-import"
            audit = None
            if write_raw_audit:
                _write_text(paths["devsim_log"], failure["reason"] + "\n")
        else:
            if write_raw_audit:
                _write_text(paths["devsim_log"], devsim_log)
                write_json(paths["raw_audit"], raw_audit)
            gates.extend(_downstream_gates(raw_audit, contract))
            audit = _audit_summary(raw_audit)
            not_evaluated = []
            failure = None
            status = (
                "eligible-for-screen"
                if all(gate["passed"] for gate in gates)
                else "rejected"
            )
    report_candidate = {
        "id": candidate["id"],
        "family": candidate["family"],
        "algorithm_3d": candidate["algorithm_3d"],
        "generation_coordinates": candidate["generation_coordinates"],
        "mesh_preflight": primary_preflight,
        "surface_automorphisms": surface_automorphisms,
        "devsim_import_performed": raw_audit is not None,
        "pde_solve_performed": False,
        "audit": audit,
        "gates": gates,
        "not_evaluated_gates": not_evaluated,
        "status": status,
        "failure": failure,
    }
    return report_candidate, solver_info


def _project_source_hashes() -> dict[str, str]:
    return {
        "discriminator_source_sha256": _sha256_file(DISCRIMINATOR_SOURCE),
        "v2_audit_source_sha256": _sha256_file(V2_AUDIT_SOURCE),
        "gmsh_parser_source_sha256": _sha256_file(GMSH_PARSER_SOURCE),
        "devsim_mesh_adapter_source_sha256": _sha256_file(DEVSIM_MESH_ADAPTER_SOURCE),
        "benchmark_schema_sha256": _sha256_file(BENCHMARK_SCHEMA),
        "report_schema_sha256": _sha256_file(REPORT_SCHEMA),
    }


def _run_files(root: Path) -> list[dict[str, str]]:
    excluded = {"report.json", "environment.json", "README.md", "SHA256SUMS"}
    return [
        {
            "path": str(path.relative_to(root)),
            "sha256": _sha256_file(path),
            "role": (
                "benchmark"
                if path.name == "benchmark.json"
                else "raw-audit"
                if path.parent.name == "audits"
                else "mesh"
                if path.parent.name == "meshes"
                else "log"
            ),
        }
        for path in sorted(root.rglob("*"))
        if path.is_file() and path.name not in excluded
    ]


def generate(benchmark_path: Path, output_dir: Path) -> dict[str, Any]:
    contract, contract_hash = load_contract(benchmark_path)
    if output_dir.exists() and any(output_dir.iterdir()):
        raise TopologyDiscriminatorError(
            f"refusing to overwrite non-empty output directory {output_dir}"
        )
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "meshes").mkdir()
    (output_dir / "logs").mkdir()
    (output_dir / "audits").mkdir()
    shutil.copy2(benchmark_path, output_dir / "benchmark.json")
    import devsim
    import gmsh

    info = devsim.get_parameter(name="info")
    if gmsh.__version__ != contract["dependencies"]["gmsh"]["required_version"]:
        raise TopologyDiscriminatorError("Gmsh version changed")
    if info["version"] != contract["dependencies"]["devsim"]["required_version"]:
        raise TopologyDiscriminatorError("DEVSIM version changed")
    candidates = []
    for candidate in contract["candidates"]:
        paths = _generate_candidate_meshes(output_dir, candidate, contract)
        evaluated, _ = _evaluate_candidate(
            candidate, paths, contract, write_raw_audit=True
        )
        candidates.append(evaluated)
    eligible = [
        candidate["id"]
        for candidate in candidates
        if candidate["status"] == "eligible-for-screen"
    ]
    report = {
        "$schema": REPORT_SCHEMA_URI,
        "schema_version": "direct3d-topology-discriminator-report/v3",
        "benchmark": {
            "id": contract["id"],
            "schema_version": contract["schema_version"],
            "sha256": contract_hash,
        },
        "claim_level": "topology-and-dual-only-no-pde",
        "pde_solve_performed": False,
        "dependencies": {
            "gmsh_version": gmsh.__version__,
            "devsim_version": str(info["version"]),
            "devsim_extended_precision": bool(info.get("extended_precision", False)),
            **_project_source_hashes(),
        },
        "upstream_source_evidence": copy.deepcopy(contract["upstream_source_evidence"]),
        "predecessor_v2": {
            "hashes_verified": True,
            "report_status": "rejected",
            "pde_solve_performed": False,
        },
        "candidates": candidates,
        "eligible_candidate_ids": eligible,
        "decision": "eligible-for-screen" if eligible else "rejected",
        "files": _run_files(output_dir),
        "limitations": copy.deepcopy(contract["limitations"]),
    }
    errors = _schema_errors(report, REPORT_SCHEMA)
    if errors:
        raise TopologyDiscriminatorError(f"report schema violation: {errors[0]}")
    write_json(output_dir / "report.json", report)
    write_json(
        output_dir / "environment.json",
        {
            "python": platform.python_version(),
            "gmsh": gmsh.__version__,
            "devsim": str(info["version"]),
            "project_source_sha256": _project_source_hashes(),
            "pde_solve_performed": False,
        },
    )
    _write_text(
        output_dir / "README.md",
        "# Direct-3D v3 topology discriminator\n\n"
        "This immutable run tests three small Gmsh-owned topology families "
        "before any equation or PDE solve.\n\n"
        f"Decision: **{report['decision']}**. Eligible candidates: "
        f"{', '.join(eligible) if eligible else 'none'}.\n",
    )
    checksum_files = sorted(
        path
        for path in output_dir.rglob("*")
        if path.is_file() and path.name != "SHA256SUMS"
    )
    _write_text(
        output_dir / "SHA256SUMS",
        "".join(
            f"{_sha256_file(path)}  {path.relative_to(output_dir)}\n"
            for path in checksum_files
        ),
    )
    return report


def _compare_values(first: Any, second: Any, path: str = "report") -> None:
    if isinstance(first, dict) and isinstance(second, dict):
        if set(first) != set(second):
            raise TopologyDiscriminatorError(f"{path} keys changed")
        for key in first:
            _compare_values(first[key], second[key], f"{path}.{key}")
        return
    if isinstance(first, list) and isinstance(second, list):
        if len(first) != len(second):
            raise TopologyDiscriminatorError(f"{path} length changed")
        for index, (left, right) in enumerate(zip(first, second, strict=True)):
            _compare_values(left, right, f"{path}[{index}]")
        return
    if isinstance(first, (float, int)) and isinstance(second, (float, int)):
        if isinstance(first, bool) or isinstance(second, bool):
            if first != second:
                raise TopologyDiscriminatorError(f"{path} changed")
            return
        if not math.isclose(float(first), float(second), rel_tol=1e-12, abs_tol=1e-30):
            raise TopologyDiscriminatorError(
                f"{path} changed: retained={first}, recomputed={second}"
            )
        return
    if first != second:
        raise TopologyDiscriminatorError(f"{path} changed")


def validate(benchmark_path: Path, report_path: Path) -> dict[str, Any]:
    contract, contract_hash = load_contract(benchmark_path)
    report = load_json(report_path)
    errors = _schema_errors(report, REPORT_SCHEMA)
    if errors:
        raise TopologyDiscriminatorError(f"report schema violation: {errors[0]}")
    if report["benchmark"]["sha256"] != contract_hash:
        raise TopologyDiscriminatorError("report benchmark hash changed")
    for name, expected in _project_source_hashes().items():
        if report["dependencies"][name] != expected:
            raise TopologyDiscriminatorError(f"project source hash changed: {name}")
    root = report_path.parent
    for item in report["files"]:
        path = (root / item["path"]).resolve()
        if not path.is_relative_to(root.resolve()):
            raise TopologyDiscriminatorError("report file escapes run directory")
        if not path.is_file() or _sha256_file(path) != item["sha256"]:
            raise TopologyDiscriminatorError(
                f"report file hash mismatch: {item['path']}"
            )
    recomputed_candidates = []
    for candidate in contract["candidates"]:
        paths = _candidate_paths(root, candidate["id"])
        evaluated, _ = _evaluate_candidate(
            candidate, paths, contract, write_raw_audit=False
        )
        recomputed_candidates.append(evaluated)
    _compare_values(report["candidates"], recomputed_candidates, "candidates")
    eligible = [
        candidate["id"]
        for candidate in recomputed_candidates
        if candidate["status"] == "eligible-for-screen"
    ]
    if report["eligible_candidate_ids"] != eligible:
        raise TopologyDiscriminatorError("eligible candidate inventory changed")
    expected_decision = "eligible-for-screen" if eligible else "rejected"
    if report["decision"] != expected_decision:
        raise TopologyDiscriminatorError("top-level decision changed")
    checksums_path = root / "SHA256SUMS"
    for line in checksums_path.read_text(encoding="utf-8").splitlines():
        expected_hash, relative = line.split("  ", 1)
        path = root / relative
        if not path.is_file() or _sha256_file(path) != expected_hash:
            raise TopologyDiscriminatorError(f"checksum mismatch: {relative}")
    return report


def preflight(benchmark_path: Path) -> dict[str, Any]:
    contract, contract_hash = load_contract(benchmark_path)
    import devsim
    import gmsh

    info = devsim.get_parameter(name="info")
    if gmsh.__version__ != contract["dependencies"]["gmsh"]["required_version"]:
        raise TopologyDiscriminatorError("Gmsh version changed")
    if info["version"] != contract["dependencies"]["devsim"]["required_version"]:
        raise TopologyDiscriminatorError("DEVSIM version changed")
    return {
        "benchmark": contract["id"],
        "benchmark_sha256": contract_hash,
        "gmsh": gmsh.__version__,
        "devsim": str(info["version"]),
        "predecessor_v2_verified": True,
        "project_source_sha256": _project_source_hashes(),
        "pde_solve_performed": False,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    preflight_parser = subparsers.add_parser("preflight")
    preflight_parser.add_argument("--benchmark", type=Path, default=DEFAULT_BENCHMARK)
    generate_parser = subparsers.add_parser("generate")
    generate_parser.add_argument("--benchmark", type=Path, default=DEFAULT_BENCHMARK)
    generate_parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    validate_parser = subparsers.add_parser("validate")
    validate_parser.add_argument("--benchmark", type=Path, default=DEFAULT_BENCHMARK)
    validate_parser.add_argument(
        "--report", type=Path, default=DEFAULT_OUTPUT_DIR / "report.json"
    )
    args = parser.parse_args()
    try:
        if args.command == "preflight":
            print(preflight(args.benchmark))
        elif args.command == "generate":
            report = generate(args.benchmark, args.output_dir)
            print(
                f"{report['decision']}: eligible candidates "
                f"{report['eligible_candidate_ids']}"
            )
        else:
            report = validate(args.benchmark, args.report)
            print(
                f"validated {report['decision']}: eligible candidates "
                f"{report['eligible_candidate_ids']}"
            )
    except TopologyDiscriminatorError as error:
        parser.exit(1, f"topology discriminator failed: {error}\n")


if __name__ == "__main__":
    main()
