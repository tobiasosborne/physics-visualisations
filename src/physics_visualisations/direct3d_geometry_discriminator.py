"""No-solve Gmsh/DEVSIM geometry discriminator for direct three dimensions."""

from __future__ import annotations

import argparse
import contextlib
import copy
import io
import math
import platform
import shutil
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator

from .devsim_3d_adapter import create_solver_native_mesh
from .gmsh_mesh_3d import ParsedMsh22, generate_gmsh_mesh, parse_msh22
from .io import load_json, sha256_bytes, write_json

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_BENCHMARK = (
    ROOT / "benchmarks" / "pn-junction-3d-geometry-discriminator-v2.json"
)
DEFAULT_OUTPUT_DIR = (
    ROOT / "runs" / "2026-07-16-pn-junction-3d-geometry-discriminator-v2"
)
BENCHMARK_SCHEMA = (
    ROOT / "schemas" / "benchmark-3d-geometry-discriminator-v2.schema.json"
)
REPORT_SCHEMA = ROOT / "schemas" / "report-3d-geometry-discriminator-v2.schema.json"
REPORT_SCHEMA_URI = (
    "https://physics-visualisations.local/schemas/"
    "report-3d-geometry-discriminator-v2.schema.json"
)
DISCRIMINATOR_SOURCE = Path(__file__).resolve()
GMSH_ADAPTER_SOURCE = ROOT / "src" / "physics_visualisations" / "gmsh_mesh_3d.py"
DEVSIM_MESH_ADAPTER_SOURCE = (
    ROOT / "src" / "physics_visualisations" / "devsim_3d_adapter.py"
)

Vec3 = tuple[float, float, float]
EdgeKey = tuple[int, int]
FaceKey = tuple[int, int, int]

LOCAL_EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
OPPOSITE_FACES = (
    (1, 2, 3),
    (0, 2, 3),
    (0, 1, 3),
    (0, 1, 2),
)


class GeometryDiscriminatorError(RuntimeError):
    """Raised when the no-solve discriminator contract is violated."""


def _sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def _root_path(relative: str) -> Path:
    path = (ROOT / relative).resolve()
    if not path.is_relative_to(ROOT):
        raise GeometryDiscriminatorError(f"path escapes repository root: {relative}")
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


def load_contract(path: Path) -> tuple[dict[str, Any], str]:
    value = load_json(path)
    errors = _schema_errors(value, BENCHMARK_SCHEMA)
    if errors:
        raise GeometryDiscriminatorError(f"benchmark schema violation: {errors[0]}")
    geometry = value["geometry"]
    if not 0.0 < geometry["junction_x_m"] < geometry["length_m"]:
        raise GeometryDiscriminatorError("junction must be strictly inside the device")
    if value["physical_groups"]["Bulk"]["dimension"] != 3:
        raise GeometryDiscriminatorError("Bulk must be a three-dimensional group")
    if any(
        value["physical_groups"][name]["dimension"] != 2
        for name in ("Anode", "Cathode", "Junction", "Sidewalls")
    ):
        raise GeometryDiscriminatorError("boundary groups must be two-dimensional")
    _verify_retained_evidence(value)
    return value, _sha256_file(path)


def _verify_retained_evidence(contract: dict[str, Any]) -> None:
    retained = contract["retained_v1_evidence"]
    for path_key, hash_key in (
        ("benchmark_path", "benchmark_sha256"),
        ("decision_path", "decision_sha256"),
    ):
        path = _root_path(retained[path_key])
        if not path.is_file() or _sha256_file(path) != retained[hash_key]:
            raise GeometryDiscriminatorError(
                f"retained v1 evidence hash mismatch: {retained[path_key]}"
            )
    decision = load_json(_root_path(retained["decision_path"]))
    if decision.get("status") != "failed" or decision.get("full_sweep_permitted"):
        raise GeometryDiscriminatorError("retained v1 decision is not a hard stop")
    if (
        len(decision.get("gates", [])) != 5
        or sum(bool(gate.get("passed")) for gate in decision["gates"]) != 4
    ):
        raise GeometryDiscriminatorError("retained v1 screen gate inventory changed")
    expected_ids = ["coarse", "medium", "fine"]
    if [level["id"] for level in retained["levels"]] != expected_ids:
        raise GeometryDiscriminatorError("retained v1 level order changed")
    for level in retained["levels"]:
        path = _root_path(level["mesh_path"])
        if not path.is_file() or _sha256_file(path) != level["mesh_sha256"]:
            raise GeometryDiscriminatorError(
                f"retained v1 mesh hash mismatch: {level['id']}"
            )
        if (
            level["outside_circumcenter_count"]
            + level["boundary_circumcenter_count"]
            + level["strictly_inside_circumcenter_count"]
            != level["tetrahedron_count"]
        ):
            raise GeometryDiscriminatorError(
                f"retained v1 circumcentre inventory is incomplete: {level['id']}"
            )


def _sub(first: Vec3, second: Vec3) -> Vec3:
    return tuple(a - b for a, b in zip(first, second, strict=True))  # type: ignore[return-value]


def _add(first: Vec3, second: Vec3) -> Vec3:
    return tuple(a + b for a, b in zip(first, second, strict=True))  # type: ignore[return-value]


def _scale(value: Vec3, factor: float) -> Vec3:
    return tuple(item * factor for item in value)  # type: ignore[return-value]


def _dot(first: Vec3, second: Vec3) -> float:
    return sum(a * b for a, b in zip(first, second, strict=True))


def _cross(first: Vec3, second: Vec3) -> Vec3:
    return (
        first[1] * second[2] - first[2] * second[1],
        first[2] * second[0] - first[0] * second[2],
        first[0] * second[1] - first[1] * second[0],
    )


def _norm(value: Vec3) -> float:
    return math.sqrt(_dot(value, value))


def _solve3(rows: tuple[Vec3, Vec3, Vec3], rhs: Vec3) -> Vec3:
    determinant = _dot(rows[0], _cross(rows[1], rows[2]))
    row_scale = max(_norm(row) for row in rows)
    if row_scale == 0.0 or abs(determinant) <= 1e-15 * row_scale**3:
        raise GeometryDiscriminatorError("singular tetrahedral geometry")
    numerator = _add(
        _add(
            _scale(_cross(rows[1], rows[2]), rhs[0]),
            _scale(_cross(rows[2], rows[0]), rhs[1]),
        ),
        _scale(_cross(rows[0], rows[1]), rhs[2]),
    )
    return _scale(numerator, 1.0 / determinant)


def _tetrahedron_circumcentre(points: tuple[Vec3, Vec3, Vec3, Vec3]) -> Vec3:
    offsets = tuple(_sub(points[index], points[0]) for index in range(1, 4))
    scale = max(abs(value) for offset in offsets for value in offset)
    if scale == 0.0:
        raise GeometryDiscriminatorError("zero-size tetrahedron")
    normalized = tuple(_scale(offset, 1.0 / scale) for offset in offsets)
    local = _solve3(
        tuple(_scale(offset, 2.0) for offset in normalized),  # type: ignore[arg-type]
        tuple(_dot(offset, offset) for offset in normalized),  # type: ignore[arg-type]
    )
    return _add(points[0], _scale(local, scale))


def _tetrahedron_barycentric(
    points: tuple[Vec3, Vec3, Vec3, Vec3], coordinate: Vec3
) -> tuple[float, float, float, float]:
    offsets = tuple(_sub(points[index], points[0]) for index in range(1, 4))
    scale = max(abs(value) for offset in offsets for value in offset)
    normalized = tuple(_scale(offset, 1.0 / scale) for offset in offsets)
    local = _scale(_sub(coordinate, points[0]), 1.0 / scale)
    alpha = _solve3(
        (
            (normalized[0][0], normalized[1][0], normalized[2][0]),
            (normalized[0][1], normalized[1][1], normalized[2][1]),
            (normalized[0][2], normalized[1][2], normalized[2][2]),
        ),
        local,
    )
    return (1.0 - sum(alpha), *alpha)


def _triangle_circumcentre(points: tuple[Vec3, Vec3, Vec3]) -> Vec3:
    first, second, third = points
    u = _sub(second, first)
    v = _sub(third, first)
    normal = _cross(u, v)
    denominator = 2.0 * _dot(normal, normal)
    if denominator == 0.0:
        raise GeometryDiscriminatorError("degenerate triangle")
    numerator = _add(
        _scale(_cross(v, normal), _dot(u, u)),
        _scale(_cross(normal, u), _dot(v, v)),
    )
    return _add(first, _scale(numerator, 1.0 / denominator))


def _tetrahedron_signed_six_volume(
    points: tuple[Vec3, Vec3, Vec3, Vec3],
) -> float:
    return _dot(
        _sub(points[1], points[0]),
        _cross(_sub(points[2], points[0]), _sub(points[3], points[0])),
    )


def _bulk_tetrahedra(
    mesh: ParsedMsh22, contract: dict[str, Any]
) -> list[tuple[int, int, int, int]]:
    bulk_tag = contract["physical_groups"]["Bulk"]["tag"]
    return [
        tuple(element.node_tags)  # type: ignore[misc]
        for element in mesh.elements
        if element.element_type == 4 and element.physical_tag == bulk_tag
    ]


def _physical_triangles(
    mesh: ParsedMsh22,
) -> list[tuple[int, tuple[int, int, int]]]:
    return [
        (element.physical_tag, tuple(element.node_tags))  # type: ignore[misc]
        for element in mesh.elements
        if element.element_type == 2
    ]


def _edge_key(first: int, second: int) -> EdgeKey:
    return (first, second) if first < second else (second, first)


def _face_key(values: tuple[int, int, int]) -> FaceKey:
    return tuple(sorted(values))  # type: ignore[return-value]


def _coordinate_key(coordinate: Vec3, tolerance: float) -> tuple[int, int, int]:
    return tuple(int(round(value / tolerance)) for value in coordinate)  # type: ignore[return-value]


def _replay_geometry(mesh: ParsedMsh22, contract: dict[str, Any]) -> dict[str, Any]:
    tetrahedra = _bulk_tetrahedra(mesh, contract)
    bary_tolerance = contract["diagnostics"]["barycentric_tolerance"]
    delaunay_tolerance = contract["diagnostics"]["delaunay_clearance_tolerance"]
    edge_couples: dict[EdgeKey, float] = {}
    edge_node_volumes: dict[EdgeKey, float] = {}
    face_owners: dict[FaceKey, list[tuple[Vec3, float, float, int]]] = {}
    outside = 0
    boundary = 0
    inside = 0
    minimum_barycentric = math.inf
    positive_orientation = 0
    nonpositive_orientation = 0
    physical_volume = 0.0
    maximum_aspect = 0.0
    minimum_quality = math.inf

    for tetrahedron in tetrahedra:
        points = tuple(mesh.nodes[tag] for tag in tetrahedron)
        signed_six_volume = _tetrahedron_signed_six_volume(points)
        if signed_six_volume > 0.0:
            positive_orientation += 1
        else:
            nonpositive_orientation += 1
        volume = abs(signed_six_volume) / 6.0
        physical_volume += volume
        centre = _tetrahedron_circumcentre(points)
        barycentric = _tetrahedron_barycentric(points, centre)
        minimum = min(barycentric)
        minimum_barycentric = min(minimum_barycentric, minimum)
        if minimum < -bary_tolerance:
            outside += 1
        elif minimum > bary_tolerance:
            inside += 1
        else:
            boundary += 1
        face_centres = tuple(
            _triangle_circumcentre(tuple(points[index] for index in local_face))
            for local_face in OPPOSITE_FACES
        )
        lengths = []
        for first, second in LOCAL_EDGES:
            edge = _edge_key(tetrahedron[first], tetrahedron[second])
            midpoint = _scale(_add(points[first], points[second]), 0.5)
            centre_to_midpoint = _sub(centre, midpoint)
            adjacent_faces = [
                index for index in range(4) if index not in (first, second)
            ]
            couple = 0.5 * sum(
                _norm(
                    _cross(
                        centre_to_midpoint,
                        _sub(face_centres[index], centre),
                    )
                )
                for index in adjacent_faces
            )
            length = _norm(_sub(points[first], points[second]))
            lengths.append(length)
            edge_couples[edge] = edge_couples.get(edge, 0.0) + couple
            edge_node_volumes[edge] = edge_node_volumes.get(edge, 0.0) + (
                length * couple / 6.0
            )
        face_areas = []
        scale = max(lengths)
        for opposite, local_face in enumerate(OPPOSITE_FACES):
            face_points = tuple(points[index] for index in local_face)
            face_area = 0.5 * _norm(
                _cross(
                    _sub(face_points[1], face_points[0]),
                    _sub(face_points[2], face_points[0]),
                )
            )
            face_areas.append(face_area)
            key = _face_key(tuple(tetrahedron[index] for index in local_face))
            radius_squared = _dot(_sub(centre, points[0]), _sub(centre, points[0]))
            face_owners.setdefault(key, []).append(
                (centre, radius_squared, scale, tetrahedron[opposite])
            )
        altitudes = [3.0 * volume / area for area in face_areas]
        maximum_aspect = max(maximum_aspect, max(lengths) / min(altitudes))
        quality = (
            12.0
            * (3.0 * volume) ** (2.0 / 3.0)
            / sum(length * length for length in lengths)
        )
        minimum_quality = min(minimum_quality, quality)

    node_volumes = {tag: 0.0 for tag in mesh.nodes}
    for edge, value in edge_node_volumes.items():
        node_volumes[edge[0]] += value
        node_volumes[edge[1]] += value

    interior_faces = 0
    cospherical_faces = 0
    strict_delaunay_faces = 0
    delaunay_violations = 0
    for owners in face_owners.values():
        if len(owners) != 2:
            continue
        interior_faces += 1
        first, second = owners
        clearances = []
        for owner, other in ((first, second), (second, first)):
            centre, radius_squared, scale, _ = owner
            other_coordinate = mesh.nodes[other[3]]
            clearances.append(
                (
                    _dot(
                        _sub(other_coordinate, centre),
                        _sub(other_coordinate, centre),
                    )
                    - radius_squared
                )
                / (scale * scale)
            )
        if min(clearances) < -delaunay_tolerance:
            delaunay_violations += 1
        elif max(abs(value) for value in clearances) <= delaunay_tolerance:
            cospherical_faces += 1
        else:
            strict_delaunay_faces += 1

    topology = _topology_metrics(mesh, contract, tetrahedra, face_owners)
    automorphisms = _automorphism_metrics(mesh, contract, tetrahedra)
    return {
        "edge_couples": edge_couples,
        "edge_node_volumes": edge_node_volumes,
        "node_volumes": node_volumes,
        "mesh": {
            "node_count": len(mesh.nodes),
            "edge_count": len(edge_couples),
            "triangle_count": len(_physical_triangles(mesh)),
            "tetrahedron_count": len(tetrahedra),
            "physical_volume_m3": physical_volume,
        },
        "topology": {
            "positive_orientation_count": positive_orientation,
            "nonpositive_orientation_count": nonpositive_orientation,
            **topology,
        },
        "circumcentres": {
            "outside_count": outside,
            "boundary_count": boundary,
            "strictly_inside_count": inside,
            "minimum_barycentric_coordinate": minimum_barycentric,
            "interior_face_count": interior_faces,
            "cospherical_face_count": cospherical_faces,
            "strict_delaunay_face_count": strict_delaunay_faces,
            "delaunay_violation_count": delaunay_violations,
        },
        "quality": {
            "maximum_tet_edge_to_min_altitude": maximum_aspect,
            "minimum_mean_ratio_quality": minimum_quality,
        },
        "automorphisms": automorphisms,
    }


def _topology_metrics(
    mesh: ParsedMsh22,
    contract: dict[str, Any],
    tetrahedra: list[tuple[int, int, int, int]],
    face_owners: dict[FaceKey, list[tuple[Vec3, float, float, int]]],
) -> dict[str, int]:
    groups = contract["physical_groups"]
    expected_owner_count = {
        groups["Anode"]["tag"]: 1,
        groups["Cathode"]["tag"]: 1,
        groups["Sidewalls"]["tag"]: 1,
        groups["Junction"]["tag"]: 2,
    }
    physical_triangles = _physical_triangles(mesh)
    ownership_mismatches = sum(
        len(face_owners.get(_face_key(nodes), [])) != expected_owner_count.get(tag, -1)
        for tag, nodes in physical_triangles
    )
    physical_exterior = {
        _face_key(nodes)
        for tag, nodes in physical_triangles
        if tag
        in {
            groups["Anode"]["tag"],
            groups["Cathode"]["tag"],
            groups["Sidewalls"]["tag"],
        }
    }
    physical_junction = {
        _face_key(nodes)
        for tag, nodes in physical_triangles
        if tag == groups["Junction"]["tag"]
    }
    exterior = {key for key, owners in face_owners.items() if len(owners) == 1}
    tolerance = contract["mesh"]["coordinate_identity_tolerance_m"]
    junction_x = contract["geometry"]["junction_x_m"]
    junction = {
        key
        for key, owners in face_owners.items()
        if len(owners) == 2
        and all(abs(mesh.nodes[tag][0] - junction_x) <= tolerance for tag in key)
    }
    coverage_mismatches = len(exterior.symmetric_difference(physical_exterior)) + len(
        junction.symmetric_difference(physical_junction)
    )
    if len(tetrahedra) != sum(
        element.element_type == 4 and element.physical_tag == groups["Bulk"]["tag"]
        for element in mesh.elements
    ):
        raise GeometryDiscriminatorError("bulk tetrahedron inventory changed")
    return {
        "ownership_mismatch_count": ownership_mismatches,
        "coverage_mismatch_count": coverage_mismatches,
    }


def _automorphism_metrics(
    mesh: ParsedMsh22,
    contract: dict[str, Any],
    tetrahedra: list[tuple[int, int, int, int]],
) -> dict[str, float]:
    tolerance = contract["mesh"]["coordinate_identity_tolerance_m"]
    width = contract["geometry"]["width_m"]
    depth = contract["geometry"]["depth_m"]
    by_coordinate = {
        _coordinate_key(coordinate, tolerance): tag
        for tag, coordinate in mesh.nodes.items()
    }
    canonical = {tuple(sorted(tetrahedron)) for tetrahedron in tetrahedra}
    transforms = {
        "reflect_y": lambda value: (value[0], width - value[1], value[2]),
        "reflect_z": lambda value: (value[0], value[1], depth - value[2]),
        "rotate_yz_180": lambda value: (
            value[0],
            width - value[1],
            depth - value[2],
        ),
        "exchange_yz": lambda value: (value[0], value[2], value[1]),
    }
    result = {}
    for name, transform in transforms.items():
        mapping = {}
        for tag, coordinate in mesh.nodes.items():
            target = by_coordinate.get(
                _coordinate_key(transform(coordinate), tolerance)
            )
            if target is None:
                mapping = {}
                break
            mapping[tag] = target
        preserved = (
            sum(
                tuple(sorted(mapping[tag] for tag in tetrahedron)) in canonical
                for tetrahedron in tetrahedra
            )
            if mapping
            else 0
        )
        result[name] = preserved / len(tetrahedra)
    return result


def _candidate_spec(contract: dict[str, Any], arrangement: str) -> dict[str, Any]:
    return {
        "id": f"direct3d-v2-d0-{arrangement.lower()}",
        "generator": {
            "required_version": contract["dependencies"]["gmsh"]["required_version"]
        },
        "geometry": copy.deepcopy(contract["geometry"]),
        "transfinite": {
            "horizontal_progression_toward_junction": contract["mesh"][
                "horizontal_progression_toward_junction"
            ],
            "x_nodes_per_half": contract["mesh"]["x_nodes_per_half"],
            "y_nodes": contract["mesh"]["y_nodes"],
            "z_nodes": contract["mesh"]["z_nodes"],
            "surface_arrangement": arrangement,
        },
        "physical_groups": copy.deepcopy(contract["physical_groups"]),
    }


def _source_tag_by_coordinate(
    mesh: ParsedMsh22, coordinate: Vec3, tolerance: float
) -> int:
    key = _coordinate_key(coordinate, tolerance)
    candidates = [
        tag
        for tag, source in mesh.nodes.items()
        if all(
            abs(first - second) <= tolerance
            for first, second in zip(source, coordinate, strict=True)
        )
        and _coordinate_key(source, tolerance) == key
    ]
    if len(candidates) != 1:
        raise GeometryDiscriminatorError(
            "DEVSIM/source coordinate mapping is not a unique bijection"
        )
    return candidates[0]


def _devsim_geometry(
    source: ParsedMsh22,
    native_path: Path,
    contract: dict[str, Any],
) -> tuple[dict[str, Any], str, dict[str, Any]]:
    import devsim

    mesh_name = "direct3d_v2_d0_mesh"
    device_name = "direct3d_v2_d0_device"
    region_name = "bulk"
    captured = io.StringIO()
    with contextlib.redirect_stdout(captured), contextlib.redirect_stderr(captured):
        try:
            info = devsim.get_parameter(name="info")
            if (
                info["version"]
                != contract["dependencies"]["devsim"]["required_version"]
            ):
                raise GeometryDiscriminatorError(
                    f"DEVSIM version changed: {info['version']}"
                )
            devsim.create_gmsh_mesh(mesh=mesh_name, file=str(native_path))
            devsim.add_gmsh_region(
                mesh=mesh_name,
                gmsh_name="Bulk",
                region=region_name,
                material="Si",
            )
            for gmsh_name, contact in (("Anode", "anode"), ("Cathode", "cathode")):
                devsim.add_gmsh_contact(
                    mesh=mesh_name,
                    gmsh_name=gmsh_name,
                    region=region_name,
                    name=contact,
                    material="metal",
                )
            devsim.finalize_mesh(mesh=mesh_name)
            devsim.create_device(mesh=mesh_name, device=device_name)
            node_indices = [
                int(round(value))
                for value in devsim.get_node_model_values(
                    device=device_name, region=region_name, name="node_index"
                )
            ]
            coordinate_factor = contract["unit_boundary"]["coordinate_m_to_cm_factor"]
            coordinates = list(
                zip(
                    *(
                        [
                            float(value) / coordinate_factor
                            for value in devsim.get_node_model_values(
                                device=device_name, region=region_name, name=axis
                            )
                        ]
                        for axis in ("x", "y", "z")
                    ),
                    strict=True,
                )
            )
            tolerance = contract["mesh"]["coordinate_identity_tolerance_m"]
            source_by_internal = {}
            source_by_position = {}
            for position, (internal, coordinate) in enumerate(
                zip(node_indices, coordinates, strict=True)
            ):
                tag = _source_tag_by_coordinate(source, coordinate, tolerance)
                source_by_internal[internal] = tag
                source_by_position[position] = tag
            devsim.edge_from_node_model(
                device=device_name, region=region_name, node_model="node_index"
            )
            edge_n0 = [
                int(round(value))
                for value in devsim.get_edge_model_values(
                    device=device_name, region=region_name, name="node_index@n0"
                )
            ]
            edge_n1 = [
                int(round(value))
                for value in devsim.get_edge_model_values(
                    device=device_name, region=region_name, name="node_index@n1"
                )
            ]
            edge_factor = contract["unit_boundary"]["edge_couple_cm2_to_m2_factor"]
            couples_native = devsim.get_edge_model_values(
                device=device_name, region=region_name, name="EdgeCouple"
            )
            edge_node_volumes_native = devsim.get_edge_model_values(
                device=device_name, region=region_name, name="EdgeNodeVolume"
            )
            volume_factor = contract["unit_boundary"]["node_volume_cm3_to_m3_factor"]
            edge_couples = {}
            edge_node_volumes = {}
            for first, second, couple, edge_node_volume in zip(
                edge_n0,
                edge_n1,
                couples_native,
                edge_node_volumes_native,
                strict=True,
            ):
                key = _edge_key(source_by_internal[first], source_by_internal[second])
                if key in edge_couples:
                    raise GeometryDiscriminatorError("duplicate DEVSIM edge")
                edge_couples[key] = float(couple) * edge_factor
                edge_node_volumes[key] = float(edge_node_volume) * volume_factor
            node_volume_native = devsim.get_node_model_values(
                device=device_name, region=region_name, name="NodeVolume"
            )
            node_volumes = {
                source_by_position[position]: float(value) * volume_factor
                for position, value in enumerate(node_volume_native)
            }
            return (
                {
                    "edge_couples": edge_couples,
                    "edge_node_volumes": edge_node_volumes,
                    "node_volumes": node_volumes,
                },
                captured.getvalue(),
                {
                    "version": str(info["version"]),
                    "extended_precision": bool(info.get("extended_precision", False)),
                },
            )
        finally:
            if device_name in devsim.get_device_list():
                devsim.delete_device(device=device_name)
            if mesh_name in devsim.get_mesh_list():
                devsim.delete_mesh(mesh=mesh_name)


def _max_scaled_error(
    first: dict[Any, float], second: dict[Any, float], floor: float
) -> float:
    if set(first) != set(second):
        raise GeometryDiscriminatorError("built-in/replay association sets differ")
    return max(
        abs(first[key] - second[key]) / max(abs(first[key]), abs(second[key]), floor)
        for key in first
    )


def _row_invariance(
    mesh: ParsedMsh22,
    edge_couples: dict[EdgeKey, float],
    node_volumes: dict[int, float],
    contract: dict[str, Any],
) -> dict[str, Any]:
    tolerance = contract["mesh"]["coordinate_identity_tolerance_m"]
    planes: dict[int, list[int]] = {}
    for tag, coordinate in mesh.nodes.items():
        planes.setdefault(int(round(coordinate[0] / tolerance)), []).append(tag)
    plane_keys = sorted(planes)
    left_flux = {tag: 0.0 for tag in mesh.nodes}
    right_flux = {tag: 0.0 for tag in mesh.nodes}
    left_weight = {tag: 0.0 for tag in mesh.nodes}
    right_weight = {tag: 0.0 for tag in mesh.nodes}
    linear_row = {tag: 0.0 for tag in mesh.nodes}
    quadratic_row = {tag: 0.0 for tag in mesh.nodes}
    for edge, couple in edge_couples.items():
        first, second = edge
        first_coordinate = mesh.nodes[first]
        second_coordinate = mesh.nodes[second]
        vector = _sub(first_coordinate, second_coordinate)
        length = _norm(vector)
        if length == 0.0:
            raise GeometryDiscriminatorError("zero-length edge")
        weight = couple / length
        first_x = first_coordinate[0]
        second_x = second_coordinate[0]
        linear_difference = first_x - second_x
        quadratic_difference = first_x * first_x - second_x * second_x
        linear_row[first] += weight * linear_difference
        linear_row[second] -= weight * linear_difference
        quadratic_row[first] += weight * quadratic_difference
        quadratic_row[second] -= weight * quadratic_difference
        if abs(linear_difference) <= tolerance:
            continue
        if first_x < second_x:
            lower, upper = first, second
        else:
            lower, upper = second, first
        delta_x = abs(linear_difference)
        right_weight[lower] += weight
        right_flux[lower] += weight * delta_x
        left_weight[upper] += weight
        left_flux[upper] += weight * delta_x
    for tag, volume in node_volumes.items():
        if volume <= 0.0 or not math.isfinite(volume):
            raise GeometryDiscriminatorError("non-positive DEVSIM NodeVolume")
        linear_row[tag] /= volume
        quadratic_row[tag] /= volume

    maximum_imbalance = -1.0
    maximum_coefficient_deviation = 0.0
    maximum_quadratic_spread = 0.0
    maximum_linear_abs = 0.0
    worst_plane = 0.0
    worst_node = min(mesh.nodes)
    for plane_key in plane_keys[1:-1]:
        tags = planes[plane_key]
        for tag in tags:
            denominator = left_flux[tag] + right_flux[tag]
            if denominator <= 0.0:
                raise GeometryDiscriminatorError("interior x row lacks two-sided flux")
            imbalance = abs(left_flux[tag] - right_flux[tag]) / denominator
            if imbalance > maximum_imbalance:
                maximum_imbalance = imbalance
                worst_plane = mesh.nodes[tag][0]
                worst_node = tag
        for values in (
            [left_weight[tag] / node_volumes[tag] for tag in tags],
            [right_weight[tag] / node_volumes[tag] for tag in tags],
        ):
            mean = sum(values) / len(values)
            if mean <= 0.0:
                raise GeometryDiscriminatorError("interior coefficient mean is zero")
            maximum_coefficient_deviation = max(
                maximum_coefficient_deviation,
                max(abs(value / mean - 1.0) for value in values),
            )
        quadratic = [quadratic_row[tag] for tag in tags]
        mean_quadratic = sum(quadratic) / len(quadratic)
        if mean_quadratic == 0.0:
            raise GeometryDiscriminatorError("quadratic row mean is zero")
        maximum_quadratic_spread = max(
            maximum_quadratic_spread,
            (max(quadratic) - min(quadratic)) / abs(mean_quadratic),
        )
        maximum_linear_abs = max(
            maximum_linear_abs, max(abs(linear_row[tag]) for tag in tags)
        )
    return {
        "maximum_x_flux_weight_imbalance": maximum_imbalance,
        "maximum_normalized_coefficient_deviation": (maximum_coefficient_deviation),
        "maximum_quadratic_row_relative_spread": maximum_quadratic_spread,
        "maximum_linear_row_abs_per_m": maximum_linear_abs,
        "worst_plane_x_m": worst_plane,
        "worst_node_coordinate_m": list(mesh.nodes[worst_node]),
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
        raise GeometryDiscriminatorError(f"unknown gate operator {operator}")
    return {
        "name": name,
        "observed": observed,
        "threshold": threshold,
        "operator": operator,
        "unit": unit,
        "passed": passed,
    }


def _candidate_gates(
    candidate: dict[str, Any], contract: dict[str, Any]
) -> list[dict[str, Any]]:
    acceptance = contract["admission"]
    dual = candidate["dual"]
    topology = candidate["topology"]
    row = candidate["row_invariance"]
    quality = candidate["quality"]
    return [
        _gate(
            "edge-couple-built-in-replay",
            dual["edge_couple_builtin_replay_max_scaled_error"],
            acceptance["builtin_replay_max_scaled_error"],
            "<=",
            "scaled-error",
        ),
        _gate(
            "edge-node-volume-built-in-replay",
            dual["edge_node_volume_builtin_replay_max_scaled_error"],
            acceptance["builtin_replay_max_scaled_error"],
            "<=",
            "scaled-error",
        ),
        _gate(
            "node-volume-built-in-replay",
            dual["node_volume_builtin_replay_max_scaled_error"],
            acceptance["builtin_replay_max_scaled_error"],
            "<=",
            "scaled-error",
        ),
        _gate(
            "total-dual-volume",
            abs(dual["dual_to_physical_volume_ratio"] - 1.0),
            acceptance["dual_to_physical_volume_relative_error"],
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
            acceptance["minimum_edge_couple_m2"],
            ">=",
            "m^2",
        ),
        _gate(
            "positive-tetrahedron-orientation",
            topology["nonpositive_orientation_count"],
            0,
            "<=",
            "count",
        ),
        _gate(
            "physical-triangle-ownership",
            topology["ownership_mismatch_count"],
            acceptance["ownership_mismatch_count"],
            "<=",
            "count",
        ),
        _gate(
            "physical-face-coverage",
            topology["coverage_mismatch_count"],
            acceptance["coverage_mismatch_count"],
            "<=",
            "count",
        ),
        _gate(
            "x-flux-row-invariance",
            row["maximum_x_flux_weight_imbalance"],
            acceptance["maximum_x_flux_weight_imbalance"],
            "<=",
            "relative",
        ),
        _gate(
            "normalized-coefficient-invariance",
            row["maximum_normalized_coefficient_deviation"],
            acceptance["maximum_normalized_coefficient_deviation"],
            "<=",
            "relative",
        ),
        _gate(
            "quadratic-patch-row-invariance",
            row["maximum_quadratic_row_relative_spread"],
            acceptance["maximum_quadratic_row_relative_spread"],
            "<=",
            "relative",
        ),
        _gate(
            "tetrahedron-aspect",
            quality["maximum_tet_edge_to_min_altitude"],
            acceptance["maximum_tet_edge_to_min_altitude"],
            "<=",
            "edge/min-altitude",
        ),
        _gate(
            "tetrahedron-mean-ratio-quality",
            quality["minimum_mean_ratio_quality"],
            acceptance["minimum_mean_ratio_quality"],
            ">=",
            "normalized",
        ),
    ]


def audit_candidate(
    arrangement: str,
    source_path: Path,
    native_path: Path,
    contract: dict[str, Any],
) -> tuple[dict[str, Any], str, dict[str, Any]]:
    source = parse_msh22(source_path)
    replay = _replay_geometry(source, contract)
    built_in, log, solver_info = _devsim_geometry(source, native_path, contract)
    edge_error = _max_scaled_error(
        replay["edge_couples"],
        built_in["edge_couples"],
        contract["admission"]["edge_couple_comparison_floor_m2"],
    )
    edge_node_error = _max_scaled_error(
        replay["edge_node_volumes"],
        built_in["edge_node_volumes"],
        contract["admission"]["node_volume_comparison_floor_m3"],
    )
    node_error = _max_scaled_error(
        replay["node_volumes"],
        built_in["node_volumes"],
        contract["admission"]["node_volume_comparison_floor_m3"],
    )
    built_in_couples = list(built_in["edge_couples"].values())
    nonfinite = sum(not math.isfinite(value) for value in built_in_couples)
    if nonfinite:
        raise GeometryDiscriminatorError("DEVSIM produced non-finite EdgeCouple")
    physical_volume = replay["mesh"]["physical_volume_m3"]
    candidate = {
        "arrangement": arrangement,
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
            "edge_couple_builtin_replay_max_scaled_error": edge_error,
            "edge_node_volume_builtin_replay_max_scaled_error": edge_node_error,
            "node_volume_builtin_replay_max_scaled_error": node_error,
            "nonfinite_edge_couple_count": nonfinite,
            "negative_edge_couple_count": sum(
                value < 0.0 for value in built_in_couples
            ),
            "minimum_edge_couple_m2": min(built_in_couples),
        },
        "row_invariance": _row_invariance(
            source, built_in["edge_couples"], built_in["node_volumes"], contract
        ),
        "quality": replay["quality"],
        "automorphisms": replay["automorphisms"],
    }
    candidate["gates"] = _candidate_gates(candidate, contract)
    candidate["status"] = (
        "admitted" if all(gate["passed"] for gate in candidate["gates"]) else "rejected"
    )
    return candidate, log, solver_info


def _write_text(path: Path, value: str) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(value, encoding="utf-8")
    return _sha256_file(path)


def _report_file(root: Path, path: Path, role: str) -> dict[str, str]:
    return {
        "path": str(path.relative_to(root)),
        "sha256": _sha256_file(path),
        "role": role,
    }


def _project_source_hashes() -> dict[str, str]:
    return {
        "discriminator_source_sha256": _sha256_file(DISCRIMINATOR_SOURCE),
        "gmsh_adapter_source_sha256": _sha256_file(GMSH_ADAPTER_SOURCE),
        "devsim_mesh_adapter_source_sha256": _sha256_file(DEVSIM_MESH_ADAPTER_SOURCE),
        "benchmark_schema_sha256": _sha256_file(BENCHMARK_SCHEMA),
        "report_schema_sha256": _sha256_file(REPORT_SCHEMA),
    }


def generate(benchmark_path: Path, output_dir: Path) -> dict[str, Any]:
    contract, contract_hash = load_contract(benchmark_path)
    if output_dir.exists() and any(output_dir.iterdir()):
        raise GeometryDiscriminatorError(
            f"refusing to overwrite non-empty output directory {output_dir}"
        )
    output_dir.mkdir(parents=True, exist_ok=True)
    meshes_dir = output_dir / "meshes"
    logs_dir = output_dir / "logs"
    meshes_dir.mkdir()
    logs_dir.mkdir()
    shutil.copy2(benchmark_path, output_dir / "benchmark.json")
    candidates = []
    files = [_report_file(output_dir, output_dir / "benchmark.json", "benchmark")]
    solver_info = None
    import devsim
    import gmsh

    if gmsh.__version__ != contract["dependencies"]["gmsh"]["required_version"]:
        raise GeometryDiscriminatorError(f"Gmsh version changed: {gmsh.__version__}")
    for arrangement in contract["mesh"]["surface_arrangements"]:
        stem = arrangement.lower()
        source_path = meshes_dir / f"{stem}.si.msh"
        native_path = meshes_dir / f"{stem}.native-cm.msh"
        gmsh_log_path = logs_dir / f"{stem}.gmsh.log"
        devsim_log_path = logs_dir / f"{stem}.devsim.log"
        _, gmsh_messages = generate_gmsh_mesh(
            _candidate_spec(contract, arrangement), source_path
        )
        _write_text(gmsh_log_path, "\n".join(gmsh_messages) + "\n")
        create_solver_native_mesh(
            source_path,
            native_path,
            contract["unit_boundary"]["coordinate_m_to_cm_factor"],
            contract["mesh"]["coordinate_identity_tolerance_m"],
        )
        candidate, devsim_log, current_solver_info = audit_candidate(
            arrangement, source_path, native_path, contract
        )
        solver_info = current_solver_info
        _write_text(devsim_log_path, devsim_log)
        candidates.append(candidate)
        files.extend(
            [
                _report_file(output_dir, source_path, "candidate-si-mesh"),
                _report_file(output_dir, native_path, "candidate-devsim-mesh"),
                _report_file(output_dir, gmsh_log_path, "gmsh-log"),
                _report_file(output_dir, devsim_log_path, "devsim-import-log"),
            ]
        )
    if solver_info is None:
        raise GeometryDiscriminatorError("no candidate was audited")
    admitted = [
        candidate["arrangement"]
        for candidate in candidates
        if candidate["status"] == "admitted"
    ]
    report = {
        "$schema": REPORT_SCHEMA_URI,
        "schema_version": "direct3d-geometry-discriminator-report/v2",
        "benchmark": {
            "id": contract["id"],
            "schema_version": contract["schema_version"],
            "sha256": contract_hash,
        },
        "claim_level": "geometry-only-no-pde",
        "pde_solve_performed": False,
        "dependencies": {
            "gmsh_version": gmsh.__version__,
            "devsim_version": solver_info["version"],
            "devsim_extended_precision": solver_info["extended_precision"],
            **_project_source_hashes(),
        },
        "retained_v1_evidence": {
            "hashes_verified": True,
            "decision": contract["retained_v1_evidence"]["required_decision"],
            "levels": copy.deepcopy(contract["retained_v1_evidence"]["levels"]),
        },
        "precision_successor_policy": copy.deepcopy(
            contract["precision_successor_policy"]
        ),
        "candidates": candidates,
        "admitted_arrangements": admitted,
        "status": "admitted" if admitted else "rejected",
        "files": files,
        "limitations": copy.deepcopy(contract["limitations"]),
    }
    errors = _schema_errors(report, REPORT_SCHEMA)
    if errors:
        raise GeometryDiscriminatorError(f"report schema violation: {errors[0]}")
    write_json(output_dir / "report.json", report)
    environment = {
        "python": platform.python_version(),
        "gmsh": gmsh.__version__,
        "devsim": devsim.get_parameter(name="info")["version"],
        "pde_solve_performed": False,
    }
    write_json(output_dir / "environment.json", environment)
    readme = (
        "# Direct-3D v2 D0 geometry discriminator\n\n"
        "This immutable run asks whether any enumerated tiny Gmsh transfinite "
        "topology is admissible for a later DEVSIM x-only symmetry solve. No "
        "equation or PDE solve was created.\n\n"
        f"Result: **{report['status']}**. Admitted arrangements: "
        f"{', '.join(admitted) if admitted else 'none'}.\n\n"
        "The report separates necessary dual-volume, topology, coefficient-row, "
        "and quality gates from diagnostic well-centredness and automorphisms.\n"
    )
    _write_text(output_dir / "README.md", readme)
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
            raise GeometryDiscriminatorError(f"{path} keys changed")
        for key in first:
            _compare_values(first[key], second[key], f"{path}.{key}")
        return
    if isinstance(first, list) and isinstance(second, list):
        if len(first) != len(second):
            raise GeometryDiscriminatorError(f"{path} length changed")
        for index, (left, right) in enumerate(zip(first, second, strict=True)):
            _compare_values(left, right, f"{path}[{index}]")
        return
    if isinstance(first, (float, int)) and isinstance(second, (float, int)):
        if isinstance(first, bool) or isinstance(second, bool):
            if first != second:
                raise GeometryDiscriminatorError(f"{path} changed")
            return
        if not math.isclose(float(first), float(second), rel_tol=1e-12, abs_tol=1e-30):
            raise GeometryDiscriminatorError(
                f"{path} changed: retained={first}, recomputed={second}"
            )
        return
    if first != second:
        raise GeometryDiscriminatorError(f"{path} changed")


def validate(benchmark_path: Path, report_path: Path) -> dict[str, Any]:
    contract, contract_hash = load_contract(benchmark_path)
    report = load_json(report_path)
    errors = _schema_errors(report, REPORT_SCHEMA)
    if errors:
        raise GeometryDiscriminatorError(f"report schema violation: {errors[0]}")
    if report["benchmark"]["sha256"] != contract_hash:
        raise GeometryDiscriminatorError("report benchmark hash changed")
    for name, expected in _project_source_hashes().items():
        if report["dependencies"][name] != expected:
            raise GeometryDiscriminatorError(f"project source hash changed: {name}")
    root = report_path.parent
    for file in report["files"]:
        path = (root / file["path"]).resolve()
        if not path.is_relative_to(root.resolve()):
            raise GeometryDiscriminatorError("report file escapes run directory")
        if not path.is_file() or _sha256_file(path) != file["sha256"]:
            raise GeometryDiscriminatorError(
                f"report file hash mismatch: {file['path']}"
            )
    expected_arrangements = contract["mesh"]["surface_arrangements"]
    if [
        value["arrangement"] for value in report["candidates"]
    ] != expected_arrangements:
        raise GeometryDiscriminatorError("candidate arrangement order changed")
    for retained in report["candidates"]:
        stem = retained["arrangement"].lower()
        recomputed, _, _ = audit_candidate(
            retained["arrangement"],
            root / "meshes" / f"{stem}.si.msh",
            root / "meshes" / f"{stem}.native-cm.msh",
            contract,
        )
        _compare_values(retained, recomputed, f"candidate.{stem}")
    admitted = [
        candidate["arrangement"]
        for candidate in report["candidates"]
        if candidate["status"] == "admitted"
    ]
    if report["admitted_arrangements"] != admitted:
        raise GeometryDiscriminatorError("admitted arrangement inventory changed")
    expected_status = "admitted" if admitted else "rejected"
    if report["status"] != expected_status:
        raise GeometryDiscriminatorError("overall discriminator status changed")
    checksums_path = root / "SHA256SUMS"
    if checksums_path.is_file():
        for line in checksums_path.read_text(encoding="utf-8").splitlines():
            expected_hash, relative = line.split("  ", 1)
            path = root / relative
            if not path.is_file() or _sha256_file(path) != expected_hash:
                raise GeometryDiscriminatorError(f"checksum mismatch: {relative}")
    return report


def preflight(benchmark_path: Path) -> dict[str, Any]:
    contract, contract_hash = load_contract(benchmark_path)
    import devsim
    import gmsh

    info = devsim.get_parameter(name="info")
    if gmsh.__version__ != contract["dependencies"]["gmsh"]["required_version"]:
        raise GeometryDiscriminatorError("Gmsh version changed")
    if info["version"] != contract["dependencies"]["devsim"]["required_version"]:
        raise GeometryDiscriminatorError("DEVSIM version changed")
    return {
        "benchmark": contract["id"],
        "benchmark_sha256": contract_hash,
        "gmsh": gmsh.__version__,
        "devsim": info["version"],
        "project_source_sha256": _project_source_hashes(),
        "retained_v1_hashes_verified": True,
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
                f"{report['status']}: admitted arrangements "
                f"{report['admitted_arrangements']}"
            )
        else:
            report = validate(args.benchmark, args.report)
            print(
                f"validated {report['status']} discriminator: admitted arrangements "
                f"{report['admitted_arrangements']}"
            )
    except GeometryDiscriminatorError as error:
        parser.exit(1, f"geometry discriminator failed: {error}\n")


if __name__ == "__main__":
    main()
