"""Deterministic Gmsh topology seam for the frozen closed current circuit.

The adapter creates geometry, physical groups, and a first-order tetrahedral
mesh, then independently audits the MSH 2.2 file.  It never creates a current
field, finite-element space, semiconductor model, or magnetic solve.
"""

from __future__ import annotations

import argparse
import hashlib
import math
import platform
import shutil
from itertools import combinations
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator

from .current_transfer import load_current_transfer_contract
from .gmsh_mesh_3d import (
    Mesh3DContractError,
    MeshElement,
    ParsedMsh22,
    parse_msh22,
)
from .io import load_json, sha256_json, write_json

ROOT = Path(__file__).resolve().parents[2]
SPEC_SCHEMA_PATH = ROOT / "schemas" / "closed-circuit-mesh-spec.schema.json"
MANIFEST_SCHEMA_PATH = ROOT / "schemas" / "closed-circuit-mesh-manifest.schema.json"
DEFAULT_SPEC_PATH = ROOT / "benchmarks" / "pn-junction-closed-circuit-mesh-v0.json"
CANONICAL_OUTPUT_DIR = ROOT / "runs" / "2026-07-16-closed-circuit-mesh-seam"
_PROJECT_SOURCE_PATHS = {
    "current_transfer_mesh.py": Path(__file__),
    "gmsh_mesh_3d.py": ROOT / "src" / "physics_visualisations" / "gmsh_mesh_3d.py",
    "current_transfer.py": (
        ROOT / "src" / "physics_visualisations" / "current_transfer.py"
    ),
    "io.py": ROOT / "src" / "physics_visualisations" / "io.py",
}

_FROZEN_ACCEPTANCE = {
    "expected_conductor_volume_count": 12,
    "expected_air_volume_count": 1,
    "expected_interface_count": 12,
    "expected_air_outer_surface_count": 6,
    "expected_conductor_exterior_surface_count": 48,
    "coordinate_tolerance_m": 1e-14,
    "volume_relative_tolerance": 1e-10,
    "interface_area_relative_tolerance": 1e-10,
    "minimum_signed_six_volume_m3": 0.0,
    "interface_tetrahedron_owners": 2,
    "conductor_exterior_tetrahedron_owners": 2,
    "air_outer_tetrahedron_owners": 1,
    "deterministic_raw_msh_required": True,
}


class ClosedCircuitMeshError(RuntimeError):
    """The mesh specification, topology, or generated artifact is invalid."""


def _raw_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _project_path(relative: str) -> Path:
    path = (ROOT / relative).resolve()
    try:
        path.relative_to(ROOT.resolve())
    except ValueError as error:
        raise ClosedCircuitMeshError("referenced path escapes the project") from error
    return path


def load_closed_circuit_mesh_spec(
    path: Path = DEFAULT_SPEC_PATH,
) -> tuple[dict[str, Any], dict[str, Any], str]:
    """Load the mesh spec and its exact frozen geometry dependency."""
    spec = load_json(path)
    Draft202012Validator(load_json(SPEC_SCHEMA_PATH)).validate(spec)
    reference = spec["geometry_contract"]
    contract_path = _project_path(reference["path"])
    if not contract_path.is_file():
        raise ClosedCircuitMeshError("closed-circuit geometry contract is absent")
    if _raw_sha256(contract_path) != reference["sha256"]:
        raise ClosedCircuitMeshError("closed-circuit geometry contract hash mismatch")
    contract = load_current_transfer_contract(contract_path)
    if (
        contract["id"] != reference["id"]
        or contract["schema_version"] != reference["schema_version"]
    ):
        raise ClosedCircuitMeshError("closed-circuit geometry identity mismatch")
    _validate_mesh_spec_semantics(spec, contract)
    return spec, contract, _raw_sha256(path)


def _validate_mesh_spec_semantics(
    spec: dict[str, Any], contract: dict[str, Any]
) -> None:
    groups = spec["physical_groups"]
    volume_groups = groups["conductor_volumes"]
    interface_groups = groups["interfaces"]
    expected_regions = [region["id"] for region in contract["geometry"]["regions"]]
    expected_interfaces = [
        interface["id"] for interface in contract["topology"]["interfaces"]
    ]
    if [group["owner_id"] for group in volume_groups] != expected_regions:
        raise ClosedCircuitMeshError("physical volume groups changed region order")
    if [group["owner_id"] for group in interface_groups] != expected_interfaces:
        raise ClosedCircuitMeshError("physical surface groups changed interface order")
    all_groups = [
        groups["air_volume"],
        *volume_groups,
        *interface_groups,
        groups["conductor_exterior"],
        groups["air_outer_boundary"],
    ]
    identities = [(group["dimension"], group["tag"]) for group in all_groups]
    if len(set(identities)) != len(identities):
        raise ClosedCircuitMeshError("physical tags must be unique per dimension")
    names = [group["name"] for group in all_groups]
    if len(set(names)) != len(names):
        raise ClosedCircuitMeshError("physical group names must be unique")
    if any(group["dimension"] != 3 for group in [groups["air_volume"], *volume_groups]):
        raise ClosedCircuitMeshError("air and conductor groups must be volumes")
    if any(
        group["dimension"] != 2
        for group in [
            *interface_groups,
            groups["conductor_exterior"],
            groups["air_outer_boundary"],
        ]
    ):
        raise ClosedCircuitMeshError("interface and exterior groups must be surfaces")
    if spec["acceptance"] != _FROZEN_ACCEPTANCE:
        raise ClosedCircuitMeshError("frozen mesh acceptance policy changed")
    domain_ids = [domain["id"] for domain in contract["geometry"]["air_domains"]]
    if domain_ids != spec["domain_policy"]["allowed_domain_ids"]:
        raise ClosedCircuitMeshError(
            "mesh domain ids differ from the geometry contract"
        )
    if spec["export_boundary"]["project_m_to_native_factor"] != 1.0:
        raise ClosedCircuitMeshError("the SI-to-MFEM coordinate boundary changed")


def _box_volume(box: dict[str, Any]) -> float:
    return math.prod(
        maximum - minimum
        for minimum, maximum in zip(box["min_m"], box["max_m"], strict=True)
    )


def _boundary_surfaces(gmsh: Any, volume_tag: int) -> set[int]:
    return {
        abs(tag)
        for dimension, tag in gmsh.model.getBoundary(
            [(3, volume_tag)], combined=False, oriented=False, recursive=False
        )
        if dimension == 2
    }


def _all_boundary_points(gmsh: Any, volume_tags: list[int]) -> set[int]:
    points: set[int] = set()
    for volume in volume_tags:
        points.update(
            abs(tag)
            for dimension, tag in gmsh.model.getBoundary(
                [(3, volume)], combined=False, oriented=False, recursive=True
            )
            if dimension == 0
        )
    return points


def _domain(contract: dict[str, Any], domain_id: str) -> dict[str, Any]:
    match = next(
        (
            domain
            for domain in contract["geometry"]["air_domains"]
            if domain["id"] == domain_id
        ),
        None,
    )
    if match is None:
        raise ClosedCircuitMeshError(f"unsupported air domain {domain_id}")
    return match


def generate_closed_circuit_mesh(
    spec: dict[str, Any],
    contract: dict[str, Any],
    output_path: Path,
    *,
    domain_id: str,
) -> tuple[str, list[str]]:
    """Generate one conformal topology mesh using only the Gmsh API."""
    import gmsh

    required_version = spec["generator"]["required_version"]
    if gmsh.__version__ != required_version:
        raise ClosedCircuitMeshError(
            f"Gmsh {required_version} required; found {gmsh.__version__}"
        )
    if domain_id not in spec["domain_policy"]["allowed_domain_ids"]:
        raise ClosedCircuitMeshError(f"domain {domain_id} is outside the mesh spec")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    gmsh.initialize(["physics-vis-closed-circuit-mesh"], readConfigFiles=False)
    warnings: list[str] = []
    try:
        gmsh.logger.start()
        options = {
            "General.Terminal": 0,
            "General.NumThreads": 1,
            "Mesh.MaxNumThreads1D": 1,
            "Mesh.MaxNumThreads2D": 1,
            "Mesh.MaxNumThreads3D": 1,
            "Geometry.Tolerance": spec["generator"]["geometry_tolerance_m"],
            "Geometry.ToleranceBoolean": spec["generator"]["boolean_tolerance_m"],
            "Mesh.MshFileVersion": float(spec["export_boundary"]["version"]),
            "Mesh.Binary": 0,
            "Mesh.SaveAll": 0,
            "Mesh.ElementOrder": spec["mesh_policy"]["order"],
            "Mesh.RandomFactor": spec["generator"]["random_factor"],
            "Mesh.RandomSeed": spec["generator"]["random_seed"],
            "Mesh.Algorithm3D": spec["generator"]["algorithm_3d"],
            "Mesh.MeshSizeMin": spec["mesh_policy"]["conductor_boundary_size_m"],
            "Mesh.MeshSizeMax": spec["mesh_policy"]["air_size_m"],
            "Mesh.MeshSizeFromCurvature": 0,
            "Mesh.MeshSizeFromPoints": 1,
            "Mesh.MeshSizeExtendFromBoundary": 1,
        }
        for name, value in options.items():
            gmsh.option.setNumber(name, value)

        gmsh.model.add(f"{spec['id']}-{domain_id}")
        air = _domain(contract, domain_id)
        air_size = [
            maximum - minimum
            for minimum, maximum in zip(air["min_m"], air["max_m"], strict=True)
        ]
        air_input = gmsh.model.occ.addBox(*air["min_m"], *air_size)
        conductor_inputs: list[int] = []
        for region in contract["geometry"]["regions"]:
            size = [
                maximum - minimum
                for minimum, maximum in zip(
                    region["min_m"], region["max_m"], strict=True
                )
            ]
            conductor_inputs.append(gmsh.model.occ.addBox(*region["min_m"], *size))
        _, input_maps = gmsh.model.occ.fragment(
            [(3, air_input)], [(3, tag) for tag in conductor_inputs]
        )
        gmsh.model.occ.synchronize()

        region_ids = [region["id"] for region in contract["geometry"]["regions"]]
        region_volumes: dict[str, int] = {}
        for region_id, output_map in zip(region_ids, input_maps[1:], strict=True):
            volume_tags = [tag for dimension, tag in output_map if dimension == 3]
            if len(volume_tags) != 1:
                raise ClosedCircuitMeshError(
                    f"OCC fragmentation did not preserve region {region_id}"
                )
            region_volumes[region_id] = volume_tags[0]
        all_volumes = {tag for _, tag in gmsh.model.getEntities(3)}
        air_volumes = all_volumes - set(region_volumes.values())
        if len(air_volumes) != 1:
            raise ClosedCircuitMeshError(
                "OCC fragmentation did not preserve one air volume"
            )
        air_volume = air_volumes.pop()

        region_surfaces = {
            region_id: _boundary_surfaces(gmsh, volume)
            for region_id, volume in region_volumes.items()
        }
        air_surfaces = _boundary_surfaces(gmsh, air_volume)
        interface_surfaces: dict[str, set[int]] = {}
        for interface in contract["topology"]["interfaces"]:
            surfaces = (
                region_surfaces[interface["from_region"]]
                & region_surfaces[interface["to_region"]]
            )
            if len(surfaces) != 1:
                raise ClosedCircuitMeshError(
                    f"OCC did not preserve one full face for {interface['id']}"
                )
            surface = next(iter(surfaces))
            area = gmsh.model.occ.getMass(2, surface)
            if not math.isclose(
                area,
                interface["area_m2"],
                rel_tol=spec["acceptance"]["interface_area_relative_tolerance"],
                abs_tol=0.0,
            ):
                raise ClosedCircuitMeshError(
                    f"OCC interface area mismatch for {interface['id']}"
                )
            interface_surfaces[interface["id"]] = surfaces
        conductor_boundary = set().union(*region_surfaces.values())
        conductor_exterior = conductor_boundary & air_surfaces
        outer_air = air_surfaces - conductor_exterior
        if (
            len(conductor_exterior)
            != spec["acceptance"]["expected_conductor_exterior_surface_count"]
            or len(outer_air) != spec["acceptance"]["expected_air_outer_surface_count"]
        ):
            raise ClosedCircuitMeshError("OCC exterior surface count changed")

        groups = spec["physical_groups"]
        air_group = groups["air_volume"]
        gmsh.model.addPhysicalGroup(
            3, [air_volume], tag=air_group["tag"], name=air_group["name"]
        )
        for group in groups["conductor_volumes"]:
            gmsh.model.addPhysicalGroup(
                3,
                [region_volumes[group["owner_id"]]],
                tag=group["tag"],
                name=group["name"],
            )
        for group in groups["interfaces"]:
            gmsh.model.addPhysicalGroup(
                2,
                sorted(interface_surfaces[group["owner_id"]]),
                tag=group["tag"],
                name=group["name"],
            )
        exterior_group = groups["conductor_exterior"]
        gmsh.model.addPhysicalGroup(
            2,
            sorted(conductor_exterior),
            tag=exterior_group["tag"],
            name=exterior_group["name"],
        )
        outer_group = groups["air_outer_boundary"]
        gmsh.model.addPhysicalGroup(
            2,
            sorted(outer_air),
            tag=outer_group["tag"],
            name=outer_group["name"],
        )

        gmsh.model.mesh.setSize(
            gmsh.model.getEntities(0), spec["mesh_policy"]["air_size_m"]
        )
        conductor_points = _all_boundary_points(gmsh, list(region_volumes.values()))
        gmsh.model.mesh.setSize(
            [(0, tag) for tag in sorted(conductor_points)],
            spec["mesh_policy"]["conductor_boundary_size_m"],
        )
        gmsh.model.mesh.generate(3)
        gmsh.write(str(output_path))
        for message in gmsh.logger.get():
            if not message.startswith("Warning:"):
                continue
            if "BOPAlgo_AlertNotSplittableEdge" in message:
                normalized = (
                    "Gmsh OCC reported BOPAlgo_AlertNotSplittableEdge while "
                    "fragmenting already face-matched boxes; topology audits are "
                    "decisive."
                )
                if normalized not in warnings:
                    warnings.append(normalized)
            else:
                raise ClosedCircuitMeshError(f"unexpected Gmsh warning: {message}")
    finally:
        if gmsh.isInitialized():
            try:
                gmsh.logger.stop()
            finally:
                gmsh.finalize()
    return required_version, warnings


def _signed_six_volume(mesh: ParsedMsh22, tetrahedron: MeshElement) -> float:
    first, second, third, fourth = (mesh.nodes[tag] for tag in tetrahedron.node_tags)
    ab = [second[index] - first[index] for index in range(3)]
    ac = [third[index] - first[index] for index in range(3)]
    ad = [fourth[index] - first[index] for index in range(3)]
    return (
        ab[0] * (ac[1] * ad[2] - ac[2] * ad[1])
        - ab[1] * (ac[0] * ad[2] - ac[2] * ad[0])
        + ab[2] * (ac[0] * ad[1] - ac[1] * ad[0])
    )


def _triangle_area(mesh: ParsedMsh22, triangle: MeshElement) -> float:
    first, second, third = (mesh.nodes[tag] for tag in triangle.node_tags)
    ab = [second[index] - first[index] for index in range(3)]
    ac = [third[index] - first[index] for index in range(3)]
    cross = (
        ab[1] * ac[2] - ab[2] * ac[1],
        ab[2] * ac[0] - ab[0] * ac[2],
        ab[0] * ac[1] - ab[1] * ac[0],
    )
    return 0.5 * math.sqrt(sum(value * value for value in cross))


def _tetrahedron_faces(element: MeshElement) -> list[tuple[int, int, int]]:
    return [tuple(sorted(face)) for face in combinations(element.node_tags, 3)]


def _expected_group_map(spec: dict[str, Any]) -> dict[str, dict[str, Any]]:
    groups = spec["physical_groups"]
    return {
        group["name"]: group
        for group in [
            groups["air_volume"],
            *groups["conductor_volumes"],
            *groups["interfaces"],
            groups["conductor_exterior"],
            groups["air_outer_boundary"],
        ]
    }


def _canonical_topology_hash(
    mesh: ParsedMsh22, name_by_identity: dict[tuple[int, int], str]
) -> str:
    records = []
    for element in mesh.elements:
        dimension = 2 if element.element_type == 2 else 3
        records.append(
            {
                "dimension": dimension,
                "group": name_by_identity[(dimension, element.physical_tag)],
                "nodes": sorted(mesh.nodes[tag] for tag in element.node_tags),
            }
        )
    records.sort(key=repr)
    return sha256_json(records)


def audit_closed_circuit_mesh(
    path: Path,
    spec: dict[str, Any],
    contract: dict[str, Any],
    *,
    domain_id: str,
) -> dict[str, Any]:
    """Recompute topology, ownership, orientation, volume, area, and unit gates."""
    lines = path.read_text(encoding="utf-8").splitlines()
    try:
        format_index = lines.index("$MeshFormat")
        observed_format = lines[format_index + 1]
    except (ValueError, IndexError) as error:
        raise ClosedCircuitMeshError("MSH MeshFormat section is absent") from error
    if observed_format != "2.2 0 8":
        raise ClosedCircuitMeshError(
            "MFEM 4.9 export boundary requires ASCII MSH 2.2 (2.2 0 8); "
            f"found {observed_format}"
        )
    try:
        mesh = parse_msh22(path)
    except Mesh3DContractError as error:
        raise ClosedCircuitMeshError("MSH 2.2 topology parser rejected mesh") from error
    expected = _expected_group_map(spec)
    actual = {group.name: group for group in mesh.physical_groups}
    if set(actual) != set(expected):
        raise ClosedCircuitMeshError(
            "physical-group identity mismatch; "
            f"missing={sorted(set(expected) - set(actual))}, "
            f"unexpected={sorted(set(actual) - set(expected))}"
        )
    for name, expected_group in expected.items():
        group = actual[name]
        if (group.dimension, group.tag) != (
            expected_group["dimension"],
            expected_group["tag"],
        ):
            raise ClosedCircuitMeshError(f"physical-group tag changed for {name}")

    tetrahedra = [element for element in mesh.elements if element.element_type == 4]
    triangles = [element for element in mesh.elements if element.element_type == 2]
    signed_volumes = [_signed_six_volume(mesh, element) for element in tetrahedra]
    if (
        not signed_volumes
        or min(signed_volumes) <= spec["acceptance"]["minimum_signed_six_volume_m3"]
    ):
        raise ClosedCircuitMeshError(
            "tetrahedron orientation/Jacobian must be strictly positive"
        )

    group_name_by_identity = {
        (group.dimension, group.tag): group.name for group in mesh.physical_groups
    }
    tetra_group_name = {
        element.tag: group_name_by_identity[(3, element.physical_tag)]
        for element in tetrahedra
    }
    face_owners: dict[tuple[int, int, int], list[MeshElement]] = {}
    for element in tetrahedra:
        for face in _tetrahedron_faces(element):
            face_owners.setdefault(face, []).append(element)
    nonmanifold_faces = [
        face for face, owners in face_owners.items() if len(owners) > 2
    ]
    if nonmanifold_faces:
        raise ClosedCircuitMeshError(
            "tetrahedral mesh is nonmanifold: "
            f"{len(nonmanifold_faces)} face(s) have more than two owners"
        )

    triangles_by_group: dict[str, list[MeshElement]] = {
        name: [] for name, group in expected.items() if group["dimension"] == 2
    }
    volumes_by_group: dict[str, float] = {
        name: 0.0 for name, group in expected.items() if group["dimension"] == 3
    }
    tetra_counts: dict[str, int] = {name: 0 for name in volumes_by_group}
    for element, signed in zip(tetrahedra, signed_volumes, strict=True):
        name = tetra_group_name[element.tag]
        volumes_by_group[name] += signed / 6.0
        tetra_counts[name] += 1
    seen_surface_faces: set[tuple[int, int, int]] = set()
    for triangle in triangles:
        name = group_name_by_identity[(2, triangle.physical_tag)]
        face = tuple(sorted(triangle.node_tags))
        if face in seen_surface_faces:
            raise ClosedCircuitMeshError("surface triangle belongs to multiple groups")
        seen_surface_faces.add(face)
        if face not in face_owners:
            raise ClosedCircuitMeshError(
                "surface triangle is not a face of the tetrahedral mesh"
            )
        triangles_by_group[name].append(triangle)

    groups = spec["physical_groups"]
    air_name = groups["air_volume"]["name"]
    region_group = {group["owner_id"]: group for group in groups["conductor_volumes"]}
    interface_group = {group["owner_id"]: group for group in groups["interfaces"]}
    interface_audit = []
    expected_interface_faces: set[tuple[int, int, int]] = set()
    for interface in contract["topology"]["interfaces"]:
        group = interface_group[interface["id"]]
        members = triangles_by_group[group["name"]]
        if not members:
            raise ClosedCircuitMeshError(
                f"interface {interface['id']} contains no triangles"
            )
        expected_owners = {
            region_group[interface["from_region"]]["name"],
            region_group[interface["to_region"]]["name"],
        }
        for triangle in members:
            face = tuple(sorted(triangle.node_tags))
            owners = face_owners[face]
            owner_names = {tetra_group_name[owner.tag] for owner in owners}
            if (
                len(owners) != spec["acceptance"]["interface_tetrahedron_owners"]
                or owner_names != expected_owners
            ):
                raise ClosedCircuitMeshError(
                    f"interface {interface['id']} does not share the two "
                    "declared volumes"
                )
            expected_interface_faces.add(face)
        area = sum(_triangle_area(mesh, member) for member in members)
        relative_error = abs(area - interface["area_m2"]) / interface["area_m2"]
        if relative_error > spec["acceptance"]["interface_area_relative_tolerance"]:
            raise ClosedCircuitMeshError(
                f"interface {interface['id']} does not retain its full area"
            )
        interface_audit.append(
            {
                "id": interface["id"],
                "physical_group_name": group["name"],
                "physical_tag": group["tag"],
                "triangle_count": len(members),
                "area_m2": area,
                "relative_area_error": relative_error,
                "tetrahedron_owners_per_triangle": 2,
                "owner_region_ids": [interface["from_region"], interface["to_region"]],
            }
        )

    exterior_name = groups["conductor_exterior"]["name"]
    exterior_faces = {
        tuple(sorted(member.node_tags)) for member in triangles_by_group[exterior_name]
    }
    for face in exterior_faces:
        owners = face_owners[face]
        owner_names = {tetra_group_name[owner.tag] for owner in owners}
        if (
            len(owners) != spec["acceptance"]["conductor_exterior_tetrahedron_owners"]
            or air_name not in owner_names
            or len(owner_names) != 2
        ):
            raise ClosedCircuitMeshError(
                "conductor exterior does not share one conductor and the air"
            )

    outer_name = groups["air_outer_boundary"]["name"]
    outer_faces = {
        tuple(sorted(member.node_tags)) for member in triangles_by_group[outer_name]
    }
    for face in outer_faces:
        owners = face_owners[face]
        if (
            len(owners) != spec["acceptance"]["air_outer_tetrahedron_owners"]
            or tetra_group_name[owners[0].tag] != air_name
        ):
            raise ClosedCircuitMeshError("outer air face ownership is invalid")

    different_attribute_faces = {
        face
        for face, owners in face_owners.items()
        if len(owners) == 1
        or len({tetra_group_name[owner.tag] for owner in owners}) == 2
    }
    classified_faces = expected_interface_faces | exterior_faces | outer_faces
    if classified_faces != different_attribute_faces:
        raise ClosedCircuitMeshError(
            "physical surfaces do not exactly classify every material/boundary face"
        )

    region_by_id = {region["id"]: region for region in contract["geometry"]["regions"]}
    volume_audit: dict[str, dict[str, float | int]] = {}
    for owner_id, group in region_group.items():
        expected_volume = _box_volume(region_by_id[owner_id])
        observed_volume = volumes_by_group[group["name"]]
        relative_error = abs(observed_volume - expected_volume) / expected_volume
        if relative_error > spec["acceptance"]["volume_relative_tolerance"]:
            raise ClosedCircuitMeshError(f"volume mismatch for region {owner_id}")
        volume_audit[owner_id] = {
            "physical_tag": group["tag"],
            "tetrahedron_count": tetra_counts[group["name"]],
            "volume_m3": observed_volume,
            "relative_volume_error": relative_error,
        }
    air = _domain(contract, domain_id)
    expected_air_volume = _box_volume(air) - sum(
        _box_volume(region) for region in contract["geometry"]["regions"]
    )
    observed_air_volume = volumes_by_group[air_name]
    air_volume_error = (
        abs(observed_air_volume - expected_air_volume) / expected_air_volume
    )
    if air_volume_error > spec["acceptance"]["volume_relative_tolerance"]:
        raise ClosedCircuitMeshError("fragmented air volume mismatch")

    coordinates = list(mesh.nodes.values())
    bounds = {
        axis: [
            min(point[index] for point in coordinates),
            max(point[index] for point in coordinates),
        ]
        for index, axis in enumerate(("x", "y", "z"))
    }
    for index, axis in enumerate(("x", "y", "z")):
        for observed, expected_bound in zip(
            bounds[axis], [air["min_m"][index], air["max_m"][index]], strict=True
        ):
            if not math.isclose(
                observed,
                expected_bound,
                rel_tol=0.0,
                abs_tol=spec["acceptance"]["coordinate_tolerance_m"],
            ):
                raise ClosedCircuitMeshError(
                    f"mesh {axis} bound is not the selected SI air domain"
                )

    group_manifest = {}
    for name, group in expected.items():
        members = (
            triangles_by_group[name]
            if group["dimension"] == 2
            else [
                element
                for element in tetrahedra
                if tetra_group_name[element.tag] == name
            ]
        )
        group_manifest[name] = {
            "dimension": group["dimension"],
            "tag": group["tag"],
            "entity_tags": sorted({element.entity_tag for element in members}),
            "element_count": len(members),
            "meaning": group["meaning"],
        }

    return {
        "physical_groups": group_manifest,
        "interface_audit": interface_audit,
        "volume_audit": volume_audit,
        "air_volume_audit": {
            "physical_tag": groups["air_volume"]["tag"],
            "tetrahedron_count": tetra_counts[air_name],
            "volume_m3": observed_air_volume,
            "relative_volume_error": air_volume_error,
        },
        "metrics": {
            "node_count": len(mesh.nodes),
            "triangle_count": len(triangles),
            "tetrahedron_count": len(tetrahedra),
            "minimum_signed_six_volume_m3": min(signed_volumes),
            "maximum_signed_six_volume_m3": max(signed_volumes),
            "bounding_box_m": bounds,
            "classified_interface_triangle_count": len(expected_interface_faces),
            "classified_conductor_exterior_triangle_count": len(exterior_faces),
            "classified_air_outer_triangle_count": len(outer_faces),
        },
        "topology": {
            "conductor_volume_count": len(region_group),
            "air_volume_count": 1,
            "interface_count": len(interface_audit),
            "all_material_and_boundary_faces_classified": True,
            "internal_interface_triangles_are_shared_tetrahedron_faces": True,
            "current_field_generated": False,
            "magnetic_field_generated": False,
        },
        "topology_sha256": _canonical_topology_hash(mesh, group_name_by_identity),
    }


def _canonical_command(spec_path: Path, output_dir: Path, domain_id: str) -> str:
    try:
        spec_display = spec_path.resolve().relative_to(ROOT)
        output_display = output_dir.resolve().relative_to(ROOT)
    except ValueError:
        spec_display = spec_path
        output_display = output_dir
    return (
        "uv run --group geometry --frozen python -m "
        "physics_visualisations.current_transfer_mesh build "
        f"--spec {spec_display} --output-dir {output_display} --domain {domain_id}"
    )


def build_closed_circuit_mesh_run(
    spec_path: Path, output_dir: Path, *, domain_id: str
) -> dict[str, Any]:
    """Generate and package one immutable topology-only mesh evidence bundle."""
    spec, contract, spec_hash = load_closed_circuit_mesh_spec(spec_path)
    if domain_id not in spec["domain_policy"]["allowed_domain_ids"]:
        raise ClosedCircuitMeshError(f"domain {domain_id} is outside the mesh spec")
    output_dir.mkdir(parents=True, exist_ok=True)
    copied_spec = output_dir / "mesh-spec.json"
    mesh_path = output_dir / f"closed-circuit-{domain_id}.msh"
    manifest_path = output_dir / "mesh-manifest.json"
    environment_path = output_dir / "environment.json"
    log_path = output_dir / "mesh-generation.log"
    readme_path = output_dir / "README.md"
    shutil.copyfile(spec_path, copied_spec)

    gmsh_version, warnings = generate_closed_circuit_mesh(
        spec, contract, mesh_path, domain_id=domain_id
    )
    audit = audit_closed_circuit_mesh(mesh_path, spec, contract, domain_id=domain_id)
    command = _canonical_command(spec_path, output_dir, domain_id)
    manifest = {
        "$schema": "../../schemas/closed-circuit-mesh-manifest.schema.json",
        "schema_version": "closed-circuit-mesh-manifest/v0",
        "status": "topology-compatible",
        "claim_level": "no-physics-topology-only",
        "mesh_spec": {
            "id": spec["id"],
            "schema_version": spec["schema_version"],
            "sha256": spec_hash,
        },
        "geometry_contract": spec["geometry_contract"],
        "domain": {
            "id": domain_id,
            "bounds_m": {
                key: _domain(contract, domain_id)[key] for key in ("min_m", "max_m")
            },
        },
        "generator": {
            "name": "Gmsh",
            "version": gmsh_version,
            "api": "python",
            "kernel": "OpenCASCADE",
            "license": spec["generator"]["license"],
            "threads": 1,
            "random_factor": spec["generator"]["random_factor"],
            "random_seed": spec["generator"]["random_seed"],
            "algorithm_3d": spec["generator"]["algorithm_3d"],
        },
        "export_boundary": spec["export_boundary"],
        "physical_groups": audit["physical_groups"],
        "interface_audit": audit["interface_audit"],
        "volume_audit": audit["volume_audit"],
        "air_volume_audit": audit["air_volume_audit"],
        "metrics": audit["metrics"],
        "topology": audit["topology"],
        "hashes": {
            "mesh_spec_sha256": spec_hash,
            "geometry_contract_sha256": spec["geometry_contract"]["sha256"],
            "adapter_sha256": _raw_sha256(Path(__file__)),
            "project_source_sha256": {
                name: _raw_sha256(path)
                for name, path in sorted(_PROJECT_SOURCE_PATHS.items())
            },
            "msh_sha256": _raw_sha256(mesh_path),
            "topology_sha256": audit["topology_sha256"],
            "uv_lock_sha256": _raw_sha256(ROOT / "uv.lock"),
        },
        "canonical_command": command,
        "claims": {
            "semiconductor_solve": False,
            "current_transfer": False,
            "hdiv_field": False,
            "magnetic_solve": False,
            "diode_magnetic_field": False,
        },
        "warnings": warnings,
        "limitations": spec["limitations"],
    }
    Draft202012Validator(load_json(MANIFEST_SCHEMA_PATH)).validate(manifest)
    write_json(manifest_path, manifest)
    write_json(
        environment_path,
        {
            "schema_version": "closed-circuit-mesh-environment/v0",
            "python_version": platform.python_version(),
            "python_implementation": platform.python_implementation(),
            "platform": platform.platform(),
            "gmsh_version": gmsh_version,
            "geometry_dependency_group": "geometry",
            "thread_count": 1,
            "uv_lock_sha256": manifest["hashes"]["uv_lock_sha256"],
            "adapter_sha256": manifest["hashes"]["adapter_sha256"],
            "project_source_sha256": manifest["hashes"]["project_source_sha256"],
            "canonical_command": command,
            "physics_solve_performed": False,
        },
    )
    log_path.write_text(
        "\n".join(
            [
                f"Gmsh version: {gmsh_version}",
                f"Domain: {domain_id}",
                "OpenCASCADE fragments: 12 conductor volumes + 1 air volume",
                "Export: MSH 2.2 ASCII, first-order tetrahedra, metres, one thread",
                *(
                    [f"Warning: {warning}" for warning in warnings]
                    or ["Warnings: none"]
                ),
                f"Nodes: {audit['metrics']['node_count']}",
                f"Tetrahedra: {audit['metrics']['tetrahedron_count']}",
                "All 12 full-face interfaces have two tetrahedron owners.",
                "No semiconductor, current-transfer, H(div), or magnetic solve ran.",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    readme_path.write_text(
        "# Closed-circuit Gmsh mesh seam\n\n"
        "Status: **topology-compatible; no physics**.\n\n"
        "This bundle asks only whether Gmsh 4.15.2 can fragment the frozen "
        "twelve-region diode/contact/lead/return conductor and surrounding air "
        "into one conformal, positively oriented tetrahedral mesh with stable "
        "volume, interface, conductor-exterior, and outer-air physical tags. "
        f"The {domain_id} mesh has {audit['metrics']['node_count']:,} nodes and "
        f"{audit['metrics']['tetrahedron_count']:,} tetrahedra. Every named "
        "internal interface is a shared tetrahedron face with the two declared "
        "region owners.\n\n"
        "The file is MSH 2.2 ASCII for the frozen MFEM 4.9 reader boundary. "
        "MFEM was not invoked. No semiconductor model, current, H(div) field, "
        "vector potential, magnetic flux, or diode magnetic result exists here.\n\n"
        f"Reproduce with `{command}`.\n",
        encoding="utf-8",
    )
    artifacts = (
        copied_spec,
        mesh_path,
        manifest_path,
        environment_path,
        log_path,
        readme_path,
    )
    (output_dir / "SHA256SUMS").write_text(
        "\n".join(f"{_raw_sha256(artifact)}  {artifact.name}" for artifact in artifacts)
        + "\n",
        encoding="utf-8",
    )
    return manifest


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="python -m physics_visualisations.current_transfer_mesh"
    )
    commands = parser.add_subparsers(dest="command", required=True)
    build = commands.add_parser("build", help="build the topology-only mesh bundle")
    build.add_argument("--spec", type=Path, required=True)
    build.add_argument("--output-dir", type=Path, required=True)
    build.add_argument("--domain", choices=("nominal", "large"), default="nominal")
    audit = commands.add_parser("audit", help="audit an existing topology mesh")
    audit.add_argument("--spec", type=Path, required=True)
    audit.add_argument("--mesh", type=Path, required=True)
    audit.add_argument("--domain", choices=("nominal", "large"), required=True)
    return parser


def main() -> None:
    args = _parser().parse_args()
    spec, contract, _ = load_closed_circuit_mesh_spec(args.spec)
    if args.command == "build":
        manifest = build_closed_circuit_mesh_run(
            args.spec, args.output_dir, domain_id=args.domain
        )
        print(
            f"{manifest['status']}: {manifest['metrics']['node_count']} nodes, "
            f"{manifest['metrics']['tetrahedron_count']} tetrahedra; no physics"
        )
        return
    if args.command == "audit":
        audit = audit_closed_circuit_mesh(
            args.mesh, spec, contract, domain_id=args.domain
        )
        print(
            f"topology-compatible: {audit['metrics']['node_count']} nodes, "
            f"{audit['metrics']['tetrahedron_count']} tetrahedra; no physics"
        )
        return
    raise AssertionError(f"unhandled command {args.command}")


if __name__ == "__main__":
    main()
