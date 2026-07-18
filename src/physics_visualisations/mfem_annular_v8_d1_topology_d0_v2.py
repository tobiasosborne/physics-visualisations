"""No-solve topology/resource evidence for the annular MFEM D1 successor.

This module deliberately stops before loading the production mesh in MFEM and
before constructing any field, form, operator, or solver.  It pre-registers
the future producer-side D1 path, generates the conforming Gmsh topology, and
independently audits the exact mesh associations and bounded resources.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import resource
import shutil
import signal
import subprocess
import sys
import time
from collections import Counter, defaultdict
from collections.abc import Iterable
from pathlib import Path
from typing import Any

import mpmath
from jsonschema import Draft202012Validator
from jsonschema.exceptions import ValidationError

from .gmsh_mesh_3d import MeshElement, ParsedMsh22, parse_msh22
from .io import load_json, sha256_bytes, sha256_json, write_json

ROOT = Path(__file__).resolve().parents[2]
CONTRACT_PATH = ROOT / "benchmarks" / "mfem-annular-loop-v8-d1-topology-d0-v2.json"
CONTRACT_SCHEMA_PATH = (
    ROOT / "schemas" / "mfem-annular-v8-d1-topology-d0-v2.schema.json"
)
API_SCHEMA_PATH = ROOT / "schemas" / "mfem-annular-v8-d1-api-native.schema.json"
REPORT_SCHEMA_PATH = (
    ROOT / "schemas" / "mfem-annular-v8-d1-topology-d0-v2-report.schema.json"
)
VALIDATION_SCHEMA_PATH = (
    ROOT / "schemas" / "mfem-annular-v8-d1-topology-d0-v2-validation.schema.json"
)
GMSH_VERSION = "4.15.2"
CANONICAL_COMMAND = (
    "uv run --group geometry --frozen python -m "
    "physics_visualisations.mfem_annular_v8_d1_topology_d0_v2 build "
    "--output-dir runs/2026-07-16-mfem-annular-loop-v8-d1-topology-d0-v2"
)
MODULE_NAME = "physics_visualisations.mfem_annular_v8_d1_topology_d0_v2"
PRODUCER_FILES = {
    "README.md",
    "annular-v8-d1-topology.msh",
    "benchmark.json",
    "topology-report.json",
    "worker.log",
}


class D1TopologyError(RuntimeError):
    """The D1 topology/resource contract or its no-solve evidence is invalid."""


def _sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def _validate_schema(value: dict[str, Any], path: Path, label: str) -> None:
    try:
        Draft202012Validator(load_json(path)).validate(value)
    except ValidationError as error:
        location = "/".join(str(part) for part in error.absolute_path)
        raise D1TopologyError(
            f"{label} schema violation at {location or '<root>'}: {error.message}"
        ) from error


def _resolve(reference: dict[str, Any], label: str) -> Path:
    relative = Path(reference["path"])
    if relative.is_absolute() or ".." in relative.parts:
        raise D1TopologyError(f"{label} path is not repository-relative")
    path = (ROOT / relative).resolve()
    try:
        path.relative_to(ROOT.resolve())
    except ValueError as error:
        raise D1TopologyError(f"{label} path escapes the repository") from error
    if not path.is_file():
        raise D1TopologyError(f"{label} is missing: {path}")
    if path.stat().st_size != reference["byte_length"]:
        raise D1TopologyError(f"{label} byte length changed")
    if _sha256_file(path) != reference["sha256"]:
        raise D1TopologyError(f"{label} SHA-256 changed")
    return path


def load_contract(path: Path = CONTRACT_PATH) -> dict[str, Any]:
    contract = load_json(path)
    _validate_schema(contract, CONTRACT_SCHEMA_PATH, "D1 topology contract")
    predecessor_paths: dict[str, Path] = {}
    for reference in contract["predecessor_identities"]:
        predecessor_paths[reference["id"]] = _resolve(reference, reference["id"])
    v1 = load_json(predecessor_paths["v8-d0-v1-contract"])
    for field in (
        "claim",
        "dependency",
        "physics",
        "source",
        "geometry",
        "mesh_policy",
        "physical_attributes",
        "production_d1",
        "future_refinement",
        "operations",
    ):
        if contract[field] != v1[field]:
            raise D1TopologyError(f"v2 changed preserved v1 field: {field}")
    for field in ("source", "dockerfile"):
        _resolve(contract["api_compile_probe"][field], f"API probe {field}")
    for field in (
        "runner",
        "contract_schema",
        "api_schema",
        "report_schema",
        "validation_schema",
    ):
        _resolve(contract["execution"][field], f"v2 {field}")
    expected_runner = "src/physics_visualisations/mfem_annular_v8_d1_topology_d0_v2.py"
    if contract["execution"]["runner"]["path"] != expected_runner:
        raise D1TopologyError("execution does not bind the v2 runner")
    dockerfile = _resolve(
        contract["api_compile_probe"]["dockerfile"], "API probe Dockerfile"
    ).read_text(encoding="utf-8")
    base_reference = "physics-visualisations-mfem:4.9"
    if f"ARG MFEM_BASE_IMAGE={base_reference}" not in dockerfile:
        raise D1TopologyError("API Dockerfile base tag changed")
    build_script = _resolve(
        contract["api_compile_probe"]["build_script"], "API probe build script"
    ).read_text(encoding="utf-8")
    if (
        "sha256:2255cb24d160aa61ade1e305a3ba1cba965a86c3ae044169e154c09d4130c5f5"
        not in build_script
        or "--network none --provenance=false" not in build_script
    ):
        raise D1TopologyError("API build script lost its exact offline base proof")

    if contract["claim"] != "topology-resource-and-api-only-no-pde":
        raise D1TopologyError("contract broadened the no-PDE claim")
    if contract["production_d1"]["status"] != "pre-registered-not-authorized":
        raise D1TopologyError("production D1 authorization changed")
    if any(contract["operations"].values()):
        raise D1TopologyError("a forbidden production operation is enabled")
    if contract["physical_attributes"] != {
        "volumes": {"Air": 1, "Source": 2},
        "surfaces": {
            "Outer": 1,
            "SourceCrossSection": 101,
            "ObservationDiskZ0": 102,
            "ObservationDiskZ0p1": 103,
            "ObservationDiskZ0p2": 104,
        },
    }:
        raise D1TopologyError("positive physical-attribute map changed")
    if contract["production_d1"]["tesla_essential_boundary_attributes"] != [1]:
        raise D1TopologyError("Tesla essential marker is not Outer-only")
    required_apis = {
        "mfem::common::ParDiscreteCurlOperator",
        "mfem::ParLinearForm",
        "mfem::VectorFEBoundaryFluxLFIntegrator",
        "mfem::LinearForm::AddBoundaryIntegrator(marker)",
        "mfem::LinearForm::operator()(GridFunction)",
    }
    if set(contract["production_d1"]["required_mfem_apis"]) != required_apis:
        raise D1TopologyError("future producer API set changed")
    if contract["future_refinement"]["part_of_d0"]:
        raise D1TopologyError("future refinement was folded into D0")
    acceptance = contract["acceptance"]
    if acceptance["tetrahedron_mean_ratio_minimum"] != 0.1:
        raise D1TopologyError("tetrahedron quality threshold changed")
    if acceptance["coordinate_absolute_tolerance_m"] != 1e-12:
        raise D1TopologyError("geometric coordinate tolerance changed")
    caps = acceptance["resource_caps"]
    if caps["wall_timeout_s"] != 600 or caps["memory_bytes"] != 12884901888:
        raise D1TopologyError("whole-worker resource caps changed")
    if caps["mpi_ranks"] != 1 or caps["threads"] != 1:
        raise D1TopologyError("D0 is not frozen to one rank and one thread")
    oracle = contract["oracle"]
    for field in (
        "route_absolute_tolerance_t",
        "repeat_absolute_tolerance_t",
        "reference_absolute_tolerance_t",
    ):
        if oracle[field] != 1e-18:
            raise D1TopologyError(f"oracle {field} changed")
    for field in (
        "route_relative_tolerance",
        "repeat_relative_tolerance",
        "reference_relative_tolerance",
    ):
        if oracle[field] != 1e-12:
            raise D1TopologyError(f"oracle {field} changed")
    return contract


def _triangle_vector(
    nodes: dict[int, tuple[float, float, float]], element: MeshElement
) -> tuple[float, float, float]:
    a, b, c = (nodes[tag] for tag in element.node_tags)
    ab = tuple(b[i] - a[i] for i in range(3))
    ac = tuple(c[i] - a[i] for i in range(3))
    return (
        ab[1] * ac[2] - ab[2] * ac[1],
        ab[2] * ac[0] - ab[0] * ac[2],
        ab[0] * ac[1] - ab[1] * ac[0],
    )


def _signed_six_volume(
    nodes: dict[int, tuple[float, float, float]], element: MeshElement
) -> float:
    a, b, c, d = (nodes[tag] for tag in element.node_tags)
    ab = tuple(b[i] - a[i] for i in range(3))
    ac = tuple(c[i] - a[i] for i in range(3))
    ad = tuple(d[i] - a[i] for i in range(3))
    return (
        ab[0] * (ac[1] * ad[2] - ac[2] * ad[1])
        - ab[1] * (ac[0] * ad[2] - ac[2] * ad[0])
        + ab[2] * (ac[0] * ad[1] - ac[1] * ad[0])
    )


def _tetrahedron_mean_ratio(
    nodes: dict[int, tuple[float, float, float]], element: MeshElement
) -> float:
    points = [nodes[tag] for tag in element.node_tags]
    edge_squared_sum = sum(
        sum((points[first][axis] - points[second][axis]) ** 2 for axis in range(3))
        for first, second in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
    )
    volume = _signed_six_volume(nodes, element) / 6.0
    if volume <= 0.0 or edge_squared_sum <= 0.0:
        return 0.0
    return 12.0 * (3.0 * volume) ** (2.0 / 3.0) / edge_squared_sum


def _entity_descendants(
    mapping: list[list[tuple[int, int]]], index: int, dimension: int
) -> list[int]:
    return sorted({tag for dim, tag in mapping[index] if dim == dimension})


def _surface_normal_sign(
    gmsh: Any, surface_tags: Iterable[int], normal: list[float]
) -> float:
    total = 0.0
    for surface in surface_tags:
        types, _, connectivity = gmsh.model.mesh.getElements(2, surface)
        for element_type, nodes in zip(types, connectivity, strict=True):
            name, _, _, node_count, _, _ = gmsh.model.mesh.getElementProperties(
                element_type
            )
            if name != "Triangle 3" or node_count != 3:
                raise D1TopologyError("D0 requires first-order triangles")
            for start in range(0, len(nodes), 3):
                points = [
                    gmsh.model.mesh.getNode(int(nodes[start + i]))[0] for i in range(3)
                ]
                ab = [points[1][i] - points[0][i] for i in range(3)]
                ac = [points[2][i] - points[0][i] for i in range(3)]
                cross = (
                    ab[1] * ac[2] - ab[2] * ac[1],
                    ab[2] * ac[0] - ab[0] * ac[2],
                    ab[0] * ac[1] - ab[1] * ac[0],
                )
                total += sum(cross[i] * normal[i] for i in range(3))
    return total


def _radial_surface_normal_sign(gmsh: Any, surface_tags: Iterable[int]) -> float:
    total = 0.0
    for surface in surface_tags:
        types, _, connectivity = gmsh.model.mesh.getElements(2, surface)
        for element_type, nodes in zip(types, connectivity, strict=True):
            name, _, _, node_count, _, _ = gmsh.model.mesh.getElementProperties(
                element_type
            )
            if name != "Triangle 3" or node_count != 3:
                raise D1TopologyError("D0 requires first-order outer triangles")
            for start in range(0, len(nodes), 3):
                points = [
                    gmsh.model.mesh.getNode(int(nodes[start + offset]))[0]
                    for offset in range(3)
                ]
                ab = [points[1][axis] - points[0][axis] for axis in range(3)]
                ac = [points[2][axis] - points[0][axis] for axis in range(3)]
                cross = (
                    ab[1] * ac[2] - ab[2] * ac[1],
                    ab[2] * ac[0] - ab[0] * ac[2],
                    ab[0] * ac[1] - ab[1] * ac[0],
                )
                centroid = [
                    sum(point[axis] for point in points) / 3.0 for axis in range(3)
                ]
                total += sum(cross[axis] * centroid[axis] for axis in range(3))
    return total


def generate_mesh(contract: dict[str, Any], path: Path) -> dict[str, Any]:
    """Generate the production topology only; no MFEM executable sees this mesh."""
    import gmsh

    if gmsh.__version__ != GMSH_VERSION:
        raise D1TopologyError(f"Gmsh {GMSH_VERSION} required; found {gmsh.__version__}")
    geometry = contract["geometry"]
    mesh = contract["mesh_policy"]
    attributes = contract["physical_attributes"]
    surfaces = attributes["surfaces"]
    path.parent.mkdir(parents=True, exist_ok=True)
    gmsh.initialize(["mfem-annular-v8-d1-topology-d0"], readConfigFiles=False)
    started = time.monotonic()
    try:
        for option, value in (
            ("General.Terminal", 0),
            ("General.NumThreads", 1),
            ("Mesh.MaxNumThreads1D", 1),
            ("Mesh.MaxNumThreads2D", 1),
            ("Mesh.MaxNumThreads3D", 1),
            ("Mesh.MshFileVersion", 2.2),
            ("Mesh.Binary", 0),
            ("Mesh.SaveAll", 0),
            ("Mesh.ElementOrder", 1),
            ("Mesh.RandomFactor", 1e-12),
            ("Mesh.RandomSeed", 1),
            ("Mesh.Algorithm3D", 1),
            ("Mesh.MeshSizeFromPoints", 0),
            ("Mesh.MeshSizeExtendFromBoundary", 0),
            ("Mesh.MeshSizeFromCurvature", 0),
            ("Mesh.MinimumCirclePoints", mesh["minimum_circle_points"]),
            ("Mesh.MeshSizeMin", mesh["observation_size_m"]),
            ("Mesh.MeshSizeMax", mesh["air_size_m"]),
        ):
            gmsh.option.setNumber(option, value)

        gmsh.model.add("mfem-annular-v8-d1")
        sphere = gmsh.model.occ.addSphere(0.0, 0.0, 0.0, geometry["air_radius_m"])
        outer = gmsh.model.occ.addCylinder(
            0.0,
            0.0,
            geometry["axial_min_m"],
            0.0,
            0.0,
            geometry["axial_max_m"] - geometry["axial_min_m"],
            geometry["outer_radius_m"],
        )
        inner = gmsh.model.occ.addCylinder(
            0.0,
            0.0,
            geometry["axial_min_m"],
            0.0,
            0.0,
            geometry["axial_max_m"] - geometry["axial_min_m"],
            geometry["inner_radius_m"],
        )
        annulus, _ = gmsh.model.occ.cut([(3, outer)], [(3, inner)])
        if len(annulus) != 1:
            raise D1TopologyError("OCC annular source construction changed")

        # Rectangle initially has +z normal.  Rotate -pi/2 about +x, yielding +y.
        source_surface = gmsh.model.occ.addRectangle(
            geometry["inner_radius_m"],
            geometry["axial_min_m"],
            0.0,
            geometry["outer_radius_m"] - geometry["inner_radius_m"],
            geometry["axial_max_m"] - geometry["axial_min_m"],
        )
        gmsh.model.occ.rotate(
            [(2, source_surface)], 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, -math.pi / 2
        )
        disk_tags = [
            gmsh.model.occ.addDisk(
                0.0, 0.0, z, geometry["disk_radius_m"], geometry["disk_radius_m"]
            )
            for z in geometry["disk_z_m"]
        ]
        tools = [(3, annulus[0][1]), (2, source_surface)] + [
            (2, tag) for tag in disk_tags
        ]
        _, mapping = gmsh.model.occ.fragment([(3, sphere)], tools)
        gmsh.model.occ.removeAllDuplicates()
        gmsh.model.occ.synchronize()

        source_volumes = _entity_descendants(mapping, 1, 3)
        if not source_volumes:
            raise D1TopologyError("OCC mapping lost the source volume")
        all_volumes = sorted(tag for _, tag in gmsh.model.getEntities(3))
        air_volumes = sorted(set(all_volumes) - set(source_volumes))
        if not air_volumes:
            raise D1TopologyError("OCC mapping lost the air volume")

        source_cross_sections = _entity_descendants(mapping, 2, 2)
        observation_surfaces = [
            _entity_descendants(mapping, 3 + index, 2)
            for index in range(len(disk_tags))
        ]
        if not source_cross_sections or any(
            not values for values in observation_surfaces
        ):
            raise D1TopologyError("OCC mapping lost an embedded observation surface")

        boundary_counts: Counter[int] = Counter()
        for volume in all_volumes:
            boundary_counts.update(
                abs(tag)
                for dim, tag in gmsh.model.getBoundary(
                    [(3, volume)], combined=False, oriented=False, recursive=False
                )
                if dim == 2
            )
        excluded = set(source_cross_sections)
        for values in observation_surfaces:
            excluded.update(values)
        outer_surfaces = sorted(
            tag
            for tag, count in boundary_counts.items()
            if count == 1 and tag not in excluded
        )
        if not outer_surfaces:
            raise D1TopologyError("could not identify the external sphere")

        gmsh.model.addPhysicalGroup(
            3, air_volumes, tag=attributes["volumes"]["Air"], name="Air"
        )
        gmsh.model.addPhysicalGroup(
            3, source_volumes, tag=attributes["volumes"]["Source"], name="Source"
        )
        gmsh.model.addPhysicalGroup(
            2, outer_surfaces, tag=surfaces["Outer"], name="Outer"
        )
        gmsh.model.addPhysicalGroup(
            2,
            source_cross_sections,
            tag=surfaces["SourceCrossSection"],
            name="SourceCrossSection",
        )
        for name, values in zip(
            ("ObservationDiskZ0", "ObservationDiskZ0p1", "ObservationDiskZ0p2"),
            observation_surfaces,
            strict=True,
        ):
            gmsh.model.addPhysicalGroup(2, values, tag=surfaces[name], name=name)

        source_field = gmsh.model.mesh.field.add("Constant")
        gmsh.model.mesh.field.setNumbers(source_field, "VolumesList", source_volumes)
        gmsh.model.mesh.field.setNumber(source_field, "VIn", mesh["source_size_m"])
        gmsh.model.mesh.field.setNumber(source_field, "VOut", mesh["air_size_m"])
        gmsh.model.mesh.field.setNumber(source_field, "IncludeBoundary", 1)
        observation_field = gmsh.model.mesh.field.add("Constant")
        all_observation_surfaces = source_cross_sections + [
            tag for values in observation_surfaces for tag in values
        ]
        gmsh.model.mesh.field.setNumbers(
            observation_field, "SurfacesList", all_observation_surfaces
        )
        gmsh.model.mesh.field.setNumber(
            observation_field, "VIn", mesh["observation_size_m"]
        )
        gmsh.model.mesh.field.setNumber(observation_field, "VOut", mesh["air_size_m"])
        gmsh.model.mesh.field.setNumber(observation_field, "IncludeBoundary", 1)
        minimum = gmsh.model.mesh.field.add("Min")
        gmsh.model.mesh.field.setNumbers(
            minimum, "FieldsList", [source_field, observation_field]
        )
        gmsh.model.mesh.field.setAsBackgroundMesh(minimum)

        gmsh.model.mesh.generate(3)
        oriented = [(source_cross_sections, [0.0, 1.0, 0.0])] + [
            (values, [0.0, 0.0, 1.0]) for values in observation_surfaces
        ]
        reversed_groups: list[list[int]] = []
        for values, normal in oriented:
            if _surface_normal_sign(gmsh, values, normal) < 0.0:
                gmsh.model.mesh.reverse([(2, tag) for tag in values])
                reversed_groups.append(values)
            if _surface_normal_sign(gmsh, values, normal) <= 0.0:
                raise D1TopologyError("could not orient an embedded surface positively")
        if _radial_surface_normal_sign(gmsh, outer_surfaces) < 0.0:
            gmsh.model.mesh.reverse([(2, tag) for tag in outer_surfaces])
            reversed_groups.append(outer_surfaces)
        if _radial_surface_normal_sign(gmsh, outer_surfaces) <= 0.0:
            raise D1TopologyError("could not orient the outer surface radially")
        gmsh.write(str(path))
        return {
            "gmsh_version": gmsh.__version__,
            "elapsed_s": time.monotonic() - started,
            "occ_volume_entity_count": len(all_volumes),
            "occ_air_entities": air_volumes,
            "occ_source_entities": source_volumes,
            "occ_surface_entities": {
                "Outer": outer_surfaces,
                "SourceCrossSection": source_cross_sections,
                "ObservationDiskZ0": observation_surfaces[0],
                "ObservationDiskZ0p1": observation_surfaces[1],
                "ObservationDiskZ0p2": observation_surfaces[2],
            },
            "orientation_reversed_entity_groups": reversed_groups,
        }
    finally:
        gmsh.finalize()


def _edge_key(a: int, b: int) -> tuple[int, int]:
    return (a, b) if a < b else (b, a)


def _face_key(values: tuple[int, int, int]) -> tuple[int, int, int]:
    return tuple(sorted(values))


def audit_mesh(mesh: ParsedMsh22, contract: dict[str, Any]) -> dict[str, Any]:
    """Audit topology from the written MSH 2.2 bytes, not the live Gmsh model."""
    tetrahedra = [element for element in mesh.elements if element.element_type == 4]
    triangles = [element for element in mesh.elements if element.element_type == 2]
    if not tetrahedra or not triangles:
        raise D1TopologyError("written topology lacks tetrahedra or physical triangles")
    physical = {
        (group.dimension, group.tag): group.name for group in mesh.physical_groups
    }
    expected = contract["physical_attributes"]
    expected_physical = {
        **{(3, value): name for name, value in expected["volumes"].items()},
        **{(2, value): name for name, value in expected["surfaces"].items()},
    }
    if physical != expected_physical:
        raise D1TopologyError(f"written physical groups differ: {physical!r}")

    face_owners: dict[tuple[int, int, int], list[MeshElement]] = defaultdict(list)
    edges: set[tuple[int, int]] = set()
    signed_volumes: list[float] = []
    tetrahedron_mean_ratios: list[float] = []
    volume_counts: Counter[int] = Counter()
    for tet in tetrahedra:
        volume_counts[tet.physical_tag] += 1
        n = tet.node_tags
        for a, b in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)):
            edges.add(_edge_key(n[a], n[b]))
        for face in (
            (n[0], n[1], n[2]),
            (n[0], n[1], n[3]),
            (n[0], n[2], n[3]),
            (n[1], n[2], n[3]),
        ):
            face_owners[_face_key(face)].append(tet)
        signed_volumes.append(_signed_six_volume(mesh.nodes, tet) / 6.0)
        tetrahedron_mean_ratios.append(_tetrahedron_mean_ratio(mesh.nodes, tet))
    if set(volume_counts) != {1, 2}:
        raise D1TopologyError("written tetrahedron volume attributes changed")
    if any(value <= 0.0 for value in signed_volumes):
        raise D1TopologyError("written mesh contains a non-positive tetrahedron")

    expected_normals = {
        101: (0.0, 1.0, 0.0),
        102: (0.0, 0.0, 1.0),
        103: (0.0, 0.0, 1.0),
        104: (0.0, 0.0, 1.0),
    }
    source_tag = expected["volumes"]["Source"]
    air_tag = expected["volumes"]["Air"]
    surface_audits: dict[str, Any] = {}
    surface_node_tags: dict[str, set[int]] = {}
    duplicate_faces: Counter[tuple[int, int, int]] = Counter()
    for triangle in triangles:
        duplicate_faces[_face_key(triangle.node_tags)] += 1
    if max(duplicate_faces.values(), default=0) != 1:
        raise D1TopologyError("a physical face is duplicated in the MSH file")

    for name, attribute in expected["surfaces"].items():
        selected = [
            triangle for triangle in triangles if triangle.physical_tag == attribute
        ]
        owner_counts = Counter()
        owner_regions = Counter()
        signed_area = 0.0
        area = 0.0
        minimum_dot = math.inf
        surface_nodes: set[int] = set()
        for triangle in selected:
            surface_nodes.update(triangle.node_tags)
            owners = face_owners.get(_face_key(triangle.node_tags), [])
            owner_counts[len(owners)] += 1
            owner_regions[tuple(sorted(owner.physical_tag for owner in owners))] += 1
            vector = _triangle_vector(mesh.nodes, triangle)
            triangle_area = 0.5 * math.sqrt(sum(value * value for value in vector))
            area += triangle_area
            if attribute in expected_normals:
                dot = sum(vector[i] * expected_normals[attribute][i] for i in range(3))
                signed_area += 0.5 * dot
                minimum_dot = min(minimum_dot, dot)
        if not selected:
            raise D1TopologyError(f"surface {name} has no retained triangles")
        surface_node_tags[name] = surface_nodes
        surface_audits[name] = {
            "attribute": attribute,
            "triangle_count": len(selected),
            "area_m2": area,
            "signed_area_m2": signed_area if attribute in expected_normals else None,
            "minimum_declared_normal_dot_m2": minimum_dot
            if attribute in expected_normals
            else None,
            "owner_count_histogram": {
                str(key): value for key, value in sorted(owner_counts.items())
            },
            "owner_region_histogram": {
                ",".join(str(value) for value in key): count
                for key, count in sorted(owner_regions.items())
            },
        }

    source_surface = surface_audits["SourceCrossSection"]
    disks = [
        surface_audits[name]
        for name in ("ObservationDiskZ0", "ObservationDiskZ0p1", "ObservationDiskZ0p2")
    ]
    source_area_expected = (
        contract["geometry"]["outer_radius_m"] - contract["geometry"]["inner_radius_m"]
    ) * (contract["geometry"]["axial_max_m"] - contract["geometry"]["axial_min_m"])
    disk_area_expected = math.pi * contract["geometry"]["disk_radius_m"] ** 2
    source_area_relative_error = (
        abs(source_surface["area_m2"] - source_area_expected) / source_area_expected
    )
    disk_area_relative_errors = [
        abs(item["area_m2"] - disk_area_expected) / disk_area_expected for item in disks
    ]
    coordinate_tolerance = contract["acceptance"]["coordinate_absolute_tolerance_m"]
    geometry = contract["geometry"]
    source_points = [mesh.nodes[tag] for tag in surface_node_tags["SourceCrossSection"]]
    source_coordinate_maximum_error_m = max(
        [abs(point[1]) for point in source_points]
        + [max(0.0, geometry["inner_radius_m"] - point[0]) for point in source_points]
        + [max(0.0, point[0] - geometry["outer_radius_m"]) for point in source_points]
        + [max(0.0, geometry["axial_min_m"] - point[2]) for point in source_points]
        + [max(0.0, point[2] - geometry["axial_max_m"]) for point in source_points]
    )
    disk_geometry_audits: list[dict[str, Any]] = []
    for item, z_expected in zip(disks, geometry["disk_z_m"], strict=True):
        disk_name = physical[(2, item["attribute"])]
        points = [mesh.nodes[tag] for tag in surface_node_tags[disk_name]]
        maximum_plane_error = max(abs(point[2] - z_expected) for point in points)
        maximum_radial_excess = max(
            max(0.0, math.hypot(point[0], point[1]) - geometry["disk_radius_m"])
            for point in points
        )
        disk_geometry_audits.append(
            {
                "attribute": item["attribute"],
                "expected_z_m": z_expected,
                "maximum_plane_error_m": maximum_plane_error,
                "maximum_radial_excess_m": maximum_radial_excess,
                "matches_declared_disk": max(maximum_plane_error, maximum_radial_excess)
                <= coordinate_tolerance,
            }
        )

    outer_surface = surface_audits["Outer"]
    outer_faces = {
        _face_key(triangle.node_tags)
        for triangle in triangles
        if triangle.physical_tag == expected["surfaces"]["Outer"]
    }
    exterior_faces = {face for face, owners in face_owners.items() if len(owners) == 1}
    outer_points = [mesh.nodes[tag] for tag in surface_node_tags["Outer"]]
    outer_maximum_radius_error_m = max(
        abs(math.sqrt(sum(value * value for value in point)) - geometry["air_radius_m"])
        for point in outer_points
    )
    outer_minimum_outward_dot_m3 = math.inf
    for triangle in triangles:
        if triangle.physical_tag != expected["surfaces"]["Outer"]:
            continue
        vector = _triangle_vector(mesh.nodes, triangle)
        centroid = tuple(
            sum(mesh.nodes[tag][axis] for tag in triangle.node_tags) / 3.0
            for axis in range(3)
        )
        outer_minimum_outward_dot_m3 = min(
            outer_minimum_outward_dot_m3,
            sum(vector[axis] * centroid[axis] for axis in range(3)),
        )
    outer_only_marker = [0] * max(expected["surfaces"].values())
    outer_only_marker[expected["surfaces"]["Outer"] - 1] = 1
    return {
        "node_count": len(mesh.nodes),
        "tetrahedron_count": len(tetrahedra),
        "physical_triangle_count": len(triangles),
        "unique_edge_count": len(edges),
        "unique_face_count": len(face_owners),
        "predicted_serial_true_dofs": {
            "ND_P1_Hcurl": len(edges),
            "RT_P0_Hdiv": len(face_owners),
            "basis": (
                "exact conforming first-order tetrahedron topology count; "
                "no MFEM production-mesh load"
            ),
        },
        "tetrahedron_volume_attribute_counts": {
            str(key): value for key, value in sorted(volume_counts.items())
        },
        "minimum_tetrahedron_volume_m3": min(signed_volumes),
        "minimum_tetrahedron_mean_ratio": min(tetrahedron_mean_ratios),
        "tetrahedron_mean_ratio_definition": (
            "12*(3*V)^(2/3)/sum_of_six_squared_edge_lengths; "
            "one for an equilateral tetrahedron"
        ),
        "maximum_face_owner_count": max(len(owners) for owners in face_owners.values()),
        "surface_audits": surface_audits,
        "source_area_expected_m2": source_area_expected,
        "source_area_relative_error": source_area_relative_error,
        "disk_area_expected_m2": disk_area_expected,
        "disk_area_relative_errors": disk_area_relative_errors,
        "coordinate_absolute_tolerance_m": coordinate_tolerance,
        "source_coordinate_maximum_error_m": source_coordinate_maximum_error_m,
        "source_surface_matches_declared_rectangle": (
            source_coordinate_maximum_error_m <= coordinate_tolerance
        ),
        "disk_geometry_audits": disk_geometry_audits,
        "disk_attributes_match_declared_geometry": all(
            item["matches_declared_disk"] for item in disk_geometry_audits
        ),
        "outer_maximum_radius_error_m": outer_maximum_radius_error_m,
        "outer_minimum_outward_dot_m3": outer_minimum_outward_dot_m3,
        "outer_surface_one_air_owner": outer_surface["owner_region_histogram"]
        == {str(air_tag): outer_surface["triangle_count"]},
        "outer_surface_is_all_and_only_exterior_faces": outer_faces == exterior_faces,
        "outer_surface_matches_declared_sphere": (
            outer_maximum_radius_error_m <= coordinate_tolerance
        ),
        "outer_surface_normals_outward": outer_minimum_outward_dot_m3 > 0.0,
        "outer_only_essential_marker": outer_only_marker,
        "outer_only_essential_attribute_indices": [
            index + 1 for index, value in enumerate(outer_only_marker) if value
        ],
        "source_surface_two_source_owners": source_surface["owner_region_histogram"]
        == {f"{source_tag},{source_tag}": source_surface["triangle_count"]},
        "disk_surfaces_two_air_owners": all(
            item["owner_region_histogram"]
            == {f"{air_tag},{air_tag}": item["triangle_count"]}
            for item in disks
        ),
        "all_embedded_normals_positive": source_surface[
            "minimum_declared_normal_dot_m2"
        ]
        > 0.0
        and all(item["minimum_declared_normal_dot_m2"] > 0.0 for item in disks),
    }


def _gauss_legendre(order: int) -> tuple[list[float], list[float]]:
    nodes = [0.0] * order
    weights = [0.0] * order
    half = (order + 1) // 2
    for index in range(half):
        root = math.cos(math.pi * (index + 0.75) / (order + 0.5))
        derivative = 0.0
        for _ in range(30):
            p0, p1 = 1.0, root
            for degree in range(2, order + 1):
                p0, p1 = p1, ((2 * degree - 1) * root * p1 - (degree - 1) * p0) / degree
            derivative = order * (root * p1 - p0) / (root * root - 1.0)
            update = p1 / derivative
            root -= update
            if abs(update) < 2e-16:
                break
        weight = 2.0 / ((1.0 - root * root) * derivative * derivative)
        nodes[index], nodes[-index - 1] = -root, root
        weights[index] = weights[-index - 1] = weight
    return nodes, weights


def _mapped_rule(order: int, lower: float, upper: float) -> list[tuple[float, float]]:
    nodes, weights = _gauss_legendre(order)
    midpoint = 0.5 * (lower + upper)
    scale = 0.5 * (upper - lower)
    return [
        (midpoint + scale * node, scale * weight)
        for node, weight in zip(nodes, weights, strict=True)
    ]


def _j_phi(contract: dict[str, Any], radius: float, axial: float) -> float:
    source = contract["source"]
    radial_width = source["outer_radius_m"] - source["inner_radius_m"]
    axial_width = source["axial_max_m"] - source["axial_min_m"]
    scale = (
        source["normalization_coefficient"]
        * source["current_a"]
        / (radial_width**3 * axial_width**3)
    )
    return (
        scale
        * (radius - source["inner_radius_m"])
        * (source["outer_radius_m"] - radius)
        * (axial - source["axial_min_m"])
        * (source["axial_max_m"] - axial)
    )


def _disk_average_direct(contract: dict[str, Any], z_probe: float, order: int) -> float:
    source = contract["source"]
    radius_disk = contract["geometry"]["disk_radius_m"]
    mu0 = contract["physics"]["permeability_h_per_m"]
    radial = _mapped_rule(order, source["inner_radius_m"], source["outer_radius_m"])
    axial = _mapped_rule(order, source["axial_min_m"], source["axial_max_m"])
    disk = _mapped_rule(order, 0.0, radius_disk)
    azimuth = _mapped_rule(2 * order, 0.0, 2.0 * math.pi)
    total = 0.0
    for obs_r, obs_weight in disk:
        disk_weight = 2.0 * obs_r * obs_weight / (radius_disk * radius_disk)
        for source_r, source_weight in radial:
            for source_z, z_weight in axial:
                dz = z_probe - source_z
                azimuth_integral = 0.0
                for phi, phi_weight in azimuth:
                    denominator = (
                        source_r * source_r
                        + obs_r * obs_r
                        - 2.0 * source_r * obs_r * math.cos(phi)
                        + dz * dz
                    ) ** 1.5
                    azimuth_integral += (
                        phi_weight
                        * source_r
                        * (source_r - obs_r * math.cos(phi))
                        / denominator
                    )
                total += (
                    disk_weight
                    * source_weight
                    * z_weight
                    * _j_phi(contract, source_r, source_z)
                    * azimuth_integral
                )
    return mu0 * total / (4.0 * math.pi)


def _disk_average_elliptic(
    contract: dict[str, Any], z_probe: float, order: int
) -> float:
    source = contract["source"]
    radius_disk = contract["geometry"]["disk_radius_m"]
    mu0 = contract["physics"]["permeability_h_per_m"]
    radial = _mapped_rule(order, source["inner_radius_m"], source["outer_radius_m"])
    axial = _mapped_rule(order, source["axial_min_m"], source["axial_max_m"])
    disk = _mapped_rule(order, 0.0, radius_disk)
    total = mpmath.mpf("0")
    with mpmath.workdps(contract["oracle"]["working_decimal_digits"]):
        for obs_r, obs_weight in disk:
            disk_weight = 2.0 * obs_r * obs_weight / (radius_disk * radius_disk)
            for source_r, source_weight in radial:
                for source_z, z_weight in axial:
                    dz = z_probe - source_z
                    root = math.sqrt((source_r + obs_r) ** 2 + dz * dz)
                    parameter = 4.0 * source_r * obs_r / (root * root)
                    denominator = (source_r - obs_r) ** 2 + dz * dz
                    kernel = (
                        mpmath.ellipk(parameter)
                        + (source_r * source_r - obs_r * obs_r - dz * dz)
                        / denominator
                        * mpmath.ellipe(parameter)
                    ) / root
                    total += (
                        disk_weight
                        * source_weight
                        * z_weight
                        * _j_phi(contract, source_r, source_z)
                        * kernel
                    )
        return float(mpmath.mpf(str(mu0)) * total / (2.0 * mpmath.pi))


def compute_oracle(contract: dict[str, Any]) -> dict[str, Any]:
    ordinary, high = contract["oracle"]["tensor_orders"]
    references = {
        item["z_m"]: item["value_t"]
        for item in contract["oracle"]["pre_registration_reference_t"]
    }
    points = []
    for z_probe in contract["geometry"]["disk_z_m"]:
        routes: dict[str, dict[str, float]] = {}
        for name, evaluator in (
            ("direct_azimuth_biot_savart", _disk_average_direct),
            ("complete_elliptic_integrals", _disk_average_elliptic),
        ):
            ordinary_value = evaluator(contract, z_probe, ordinary)
            high_value = evaluator(contract, z_probe, high)
            repeat_change = abs(high_value - ordinary_value)
            repeat_tolerance = max(
                contract["oracle"]["repeat_absolute_tolerance_t"],
                contract["oracle"]["repeat_relative_tolerance"] * abs(high_value),
            )
            routes[name] = {
                "ordinary_t": ordinary_value,
                "high_t": high_value,
                "ordinary_high_absolute_change_t": repeat_change,
                "ordinary_high_relative_change": repeat_change / abs(high_value),
                "ordinary_high_tolerance_t": repeat_tolerance,
                "ordinary_high_agree": repeat_change <= repeat_tolerance,
            }
        difference = abs(
            routes["direct_azimuth_biot_savart"]["high_t"]
            - routes["complete_elliptic_integrals"]["high_t"]
        )
        tolerance = max(
            contract["oracle"]["route_absolute_tolerance_t"],
            contract["oracle"]["route_relative_tolerance"]
            * abs(routes["complete_elliptic_integrals"]["high_t"]),
        )
        reference = references[z_probe]
        reference_difference = abs(
            routes["complete_elliptic_integrals"]["high_t"] - reference
        )
        reference_tolerance = max(
            contract["oracle"]["reference_absolute_tolerance_t"],
            contract["oracle"]["reference_relative_tolerance"] * abs(reference),
        )
        points.append(
            {
                "z_m": z_probe,
                "routes": routes,
                "high_order_route_absolute_difference_t": difference,
                "high_order_route_tolerance_t": tolerance,
                "high_order_routes_agree": difference <= tolerance,
                "pre_registration_reference_t": reference,
                "reference_absolute_difference_t": reference_difference,
                "reference_tolerance_t": reference_tolerance,
                "reference_agrees": reference_difference <= reference_tolerance,
            }
        )
    return {
        "method": "fixed-order tensor Gauss-Legendre; no adaptive stopping",
        "mpmath_version": mpmath.__version__,
        "tensor_orders": [ordinary, high],
        "direct_azimuth_orders": [2 * ordinary, 2 * high],
        "points": points,
    }


def run_api_probe(contract: dict[str, Any]) -> dict[str, Any]:
    probe = contract["api_compile_probe"]
    inspect = subprocess.run(
        ["docker", "image", "inspect", probe["image_tag"]],
        check=False,
        capture_output=True,
        text=True,
        timeout=30,
    )
    if inspect.returncode != 0:
        raise D1TopologyError("pinned API probe image is unavailable")
    image = json.loads(inspect.stdout)[0]
    if image["Id"] != probe["image_id"]:
        raise D1TopologyError("API probe image identity changed")
    labels = image["Config"]["Labels"]
    if (
        labels.get("org.physics-visualisations.annular-v8-d1-api.source-sha256")
        != probe["source"]["sha256"]
    ):
        raise D1TopologyError("API probe image source label changed")
    hash_result = subprocess.run(
        [
            "docker",
            "run",
            "--rm",
            "--memory",
            "12g",
            "--memory-swap",
            "12g",
            "--cpus",
            "1",
            "--pids-limit",
            "64",
            "--network",
            "none",
            "--read-only",
            "--entrypoint",
            "sha256sum",
            probe["image_id"],
            probe["container_executable"],
        ],
        check=False,
        capture_output=True,
        text=True,
        timeout=30,
    )
    if (
        hash_result.returncode != 0
        or hash_result.stdout.split(maxsplit=1)[0] != probe["executable_sha256"]
    ):
        raise D1TopologyError("API probe executable identity changed")
    command = [
        "docker",
        "run",
        "--rm",
        "--memory",
        "12g",
        "--memory-swap",
        "12g",
        "--cpus",
        "1",
        "--pids-limit",
        "64",
        "--network",
        "none",
        "--read-only",
        "--tmpfs",
        "/tmp:rw,nosuid,nodev,noexec,size=16m",
        probe["image_id"],
        probe["container_executable"],
    ]
    completed = subprocess.run(
        command,
        check=False,
        capture_output=True,
        text=True,
        timeout=30,
        env={**os.environ, "OMP_NUM_THREADS": "1"},
    )
    if completed.returncode != 0:
        raise D1TopologyError(f"API probe describe failed: {completed.stderr}")
    try:
        native = json.loads(completed.stdout)
    except json.JSONDecodeError as error:
        raise D1TopologyError("API probe describe output is malformed") from error
    _validate_schema(native, API_SCHEMA_PATH, "API probe native output")
    if any(native["operations"].values()):
        raise D1TopologyError("API probe performed a forbidden runtime operation")
    if not all(native["compiled_apis"].values()):
        raise D1TopologyError("API probe did not compile every proposed signature")
    return {
        "image_id": image["Id"],
        "executable_sha256": probe["executable_sha256"],
        "command": command,
        "native": native,
    }


def evaluate_gates(
    contract: dict[str, Any],
    topology: dict[str, Any],
    oracle: dict[str, Any],
    api: dict[str, Any],
    resources: dict[str, Any],
) -> dict[str, bool]:
    caps = contract["acceptance"]["resource_caps"]
    return {
        "api_signatures_compile_and_describe_without_runtime_assembly": all(
            api["native"]["compiled_apis"].values()
        )
        and not any(api["native"]["operations"].values()),
        "wall_time_within_cap": resources["wall_elapsed_s"] <= caps["wall_timeout_s"],
        "peak_rss_within_cap": resources["peak_rss_bytes"] <= caps["memory_bytes"],
        "address_space_cap_enforced": resources["address_space_limit_bytes"]
        == caps["memory_bytes"],
        "tetrahedra_within_cap": topology["tetrahedron_count"] <= caps["tetrahedra"],
        "hcurl_true_dofs_within_cap": topology["predicted_serial_true_dofs"][
            "ND_P1_Hcurl"
        ]
        <= caps["hcurl_true_dofs"],
        "hdiv_true_dofs_within_cap": topology["predicted_serial_true_dofs"][
            "RT_P0_Hdiv"
        ]
        <= caps["hdiv_true_dofs"],
        "tetrahedron_quality_within_gate": topology["minimum_tetrahedron_mean_ratio"]
        >= contract["acceptance"]["tetrahedron_mean_ratio_minimum"],
        "conforming_face_owner_count_valid": topology["maximum_face_owner_count"] <= 2,
        "source_surface_has_exactly_two_source_owners": topology[
            "source_surface_two_source_owners"
        ],
        "disk_surfaces_have_exactly_two_air_owners": topology[
            "disk_surfaces_two_air_owners"
        ],
        "embedded_surface_normals_are_positive": topology[
            "all_embedded_normals_positive"
        ],
        "source_surface_matches_declared_rectangle": topology[
            "source_surface_matches_declared_rectangle"
        ],
        "disk_attributes_match_declared_geometry": topology[
            "disk_attributes_match_declared_geometry"
        ],
        "outer_surface_has_one_air_owner": topology["outer_surface_one_air_owner"],
        "outer_surface_is_all_and_only_exterior_faces": topology[
            "outer_surface_is_all_and_only_exterior_faces"
        ],
        "outer_surface_matches_declared_sphere": topology[
            "outer_surface_matches_declared_sphere"
        ],
        "outer_surface_normals_are_outward": topology["outer_surface_normals_outward"],
        "source_area_within_tolerance": topology["source_area_relative_error"]
        <= contract["acceptance"]["source_area_relative_tolerance"],
        "disk_areas_within_polygon_tolerance": max(
            topology["disk_area_relative_errors"]
        )
        <= contract["acceptance"]["disk_area_relative_tolerance"],
        "outer_only_tesla_essential_marker": topology[
            "outer_only_essential_attribute_indices"
        ]
        == [1],
        "fixed_order_dual_route_oracle_agrees": all(
            point["high_order_routes_agree"] for point in oracle["points"]
        ),
        "fixed_order_ordinary_high_repeats_agree": all(
            route["ordinary_high_agree"]
            for point in oracle["points"]
            for route in point["routes"].values()
        ),
        "fixed_oracle_matches_pre_registration": all(
            point["reference_agrees"] for point in oracle["points"]
        ),
        "no_pde_or_production_mesh_mfem_operation": not any(
            api["native"]["operations"].values()
        ),
    }


def preflight(path: Path = CONTRACT_PATH) -> dict[str, Any]:
    contract = load_contract(path)
    for schema in (
        CONTRACT_SCHEMA_PATH,
        API_SCHEMA_PATH,
        REPORT_SCHEMA_PATH,
        VALIDATION_SCHEMA_PATH,
    ):
        Draft202012Validator.check_schema(load_json(schema))
    api_probe = run_api_probe(contract)
    return {
        "status": "ready-for-bounded-no-solve-topology-d0",
        "benchmark_id": contract["id"],
        "benchmark_semantic_sha256": sha256_json(contract),
        "predecessor_count": len(contract["predecessor_identities"]),
        "api_compile_probe_passed": all(api_probe["native"]["compiled_apis"].values()),
        "api_runtime_operations": api_probe["native"]["operations"],
        "production_d1_authorized": False,
        "pde_run": False,
    }


def _write_checksum_manifest(
    directory: Path, names: set[str], manifest_name: str
) -> None:
    lines = [f"{_sha256_file(directory / name)}  {name}\n" for name in sorted(names)]
    (directory / manifest_name).write_text("".join(lines), encoding="utf-8")


def _verify_checksum_manifest(
    directory: Path, expected_names: set[str], manifest_name: str
) -> None:
    manifest = directory / manifest_name
    if not manifest.is_file():
        raise D1TopologyError(f"{manifest_name} is missing")
    observed: dict[str, str] = {}
    for line in manifest.read_text(encoding="utf-8").splitlines():
        digest, separator, name = line.partition("  ")
        if separator != "  " or len(digest) != 64 or name in observed:
            raise D1TopologyError(f"{manifest_name} is malformed")
        observed[name] = digest
    if set(observed) != expected_names:
        raise D1TopologyError(f"{manifest_name} artifact inventory changed")
    actual_files = {path.name for path in directory.iterdir() if path.is_file()}
    actual_directories = [path.name for path in directory.iterdir() if path.is_dir()]
    if actual_files != expected_names | {manifest_name} or actual_directories:
        raise D1TopologyError("run directory contains unsealed producer artifacts")
    for name, digest in observed.items():
        path = directory / name
        if not path.is_file() or _sha256_file(path) != digest:
            raise D1TopologyError(f"sealed artifact changed: {name}")


def _worker_evidence(staging_dir: Path, contract_path: Path) -> None:
    contract = load_contract(contract_path)
    memory_cap = contract["acceptance"]["resource_caps"]["memory_bytes"]
    if resource.getrlimit(resource.RLIMIT_AS) != (memory_cap, memory_cap):
        raise D1TopologyError("hidden worker lacks the exact parent RLIMIT_AS cap")
    expected_staging_name = (
        ".2026-07-16-mfem-annular-loop-v8-d1-topology-d0-v2.in-progress"
    )
    if staging_dir.name != expected_staging_name:
        raise D1TopologyError("hidden worker received an unregistered staging path")
    mesh_path = staging_dir / "annular-v8-d1-topology.msh"
    evidence = {
        "generation": generate_mesh(contract, mesh_path),
        "topology": audit_mesh(parse_msh22(mesh_path), contract),
        "oracle": compute_oracle(contract),
        "api": run_api_probe(contract),
    }
    write_json(staging_dir / "worker-evidence.json", evidence)


def _address_space_limiter(limit_bytes: int) -> Any:
    def apply_limit() -> None:
        _, hard_limit = resource.getrlimit(resource.RLIMIT_AS)
        if hard_limit != resource.RLIM_INFINITY and hard_limit < limit_bytes:
            raise D1TopologyError("host hard address-space limit is below the contract")
        resource.setrlimit(resource.RLIMIT_AS, (limit_bytes, limit_bytes))

    return apply_limit


def _terminate_process_group(process: subprocess.Popen[Any]) -> None:
    os.killpg(process.pid, signal.SIGTERM)
    try:
        process.wait(timeout=5)
    except subprocess.TimeoutExpired:
        os.killpg(process.pid, signal.SIGKILL)
        process.wait(timeout=5)


def _read_worker_failure(log_path: Path) -> str:
    if not log_path.is_file():
        return "worker log is missing"
    text = log_path.read_text(encoding="utf-8", errors="replace")
    return text[-4000:]


def build(output_dir: Path, contract_path: Path = CONTRACT_PATH) -> dict[str, Any]:
    """Run a bounded worker, then atomically publish a fresh sealed D0 bundle."""
    contract = load_contract(contract_path)
    output_dir = output_dir.resolve()
    if output_dir.exists():
        raise D1TopologyError(f"output directory must be fresh: {output_dir}")
    output_dir.parent.mkdir(parents=True, exist_ok=True)
    staging_dir = output_dir.parent / f".{output_dir.name}.in-progress"
    if staging_dir.exists():
        raise D1TopologyError(f"stale staging directory must be audited: {staging_dir}")
    staging_dir.mkdir()
    caps = contract["acceptance"]["resource_caps"]
    log_path = staging_dir / "worker.log"
    worker_command = [
        sys.executable,
        "-m",
        MODULE_NAME,
        "_worker",
        "--benchmark",
        str(contract_path.resolve()),
        "--staging-dir",
        str(staging_dir),
    ]
    started = time.monotonic()
    try:
        with log_path.open("w", encoding="utf-8") as log:
            process = subprocess.Popen(
                worker_command,
                cwd=ROOT,
                env={
                    **os.environ,
                    "OMP_NUM_THREADS": "1",
                    "OPENBLAS_NUM_THREADS": "1",
                    "MKL_NUM_THREADS": "1",
                },
                stdout=log,
                stderr=subprocess.STDOUT,
                start_new_session=True,
                preexec_fn=_address_space_limiter(caps["memory_bytes"]),
            )
            try:
                return_code = process.wait(timeout=caps["wall_timeout_s"])
            except subprocess.TimeoutExpired as error:
                _terminate_process_group(process)
                raise D1TopologyError(
                    f"D0 worker exceeded {caps['wall_timeout_s']} s"
                ) from error
        wall_elapsed = time.monotonic() - started
        peak_rss_bytes = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss * 1024
        if return_code != 0:
            raise D1TopologyError(
                f"D0 worker failed with exit {return_code}: "
                f"{_read_worker_failure(log_path)}"
            )
        evidence = load_json(staging_dir / "worker-evidence.json")
        (staging_dir / "worker-evidence.json").unlink()
        resources = {
            "worker_command": worker_command,
            "worker_exit_code": return_code,
            "wall_elapsed_s": wall_elapsed,
            "wall_timeout_s": caps["wall_timeout_s"],
            "peak_rss_bytes": peak_rss_bytes,
            "memory_cap_bytes": caps["memory_bytes"],
            "address_space_limit_bytes": caps["memory_bytes"],
            "measurement": (
                "parent monotonic wall clock and Linux RUSAGE_CHILDREN ru_maxrss; "
                "worker RLIMIT_AS hard and soft limits"
            ),
        }
        gates = evaluate_gates(
            contract,
            evidence["topology"],
            evidence["oracle"],
            evidence["api"],
            resources,
        )
        mesh_path = staging_dir / "annular-v8-d1-topology.msh"
        report = {
            "schema_version": "mfem-annular-v8-d1-topology-d0-report/v2",
            "claim": "topology-resource-and-api-only-no-pde",
            "status": (
                "accepted-no-solve-evidence"
                if all(gates.values())
                else "rejected-no-solve-evidence"
            ),
            "benchmark": {
                "id": contract["id"],
                "semantic_sha256": sha256_json(contract),
            },
            "producing_command": CANONICAL_COMMAND,
            "mesh": {
                "path": mesh_path.name,
                "sha256": _sha256_file(mesh_path),
                "byte_length": mesh_path.stat().st_size,
                "generation": evidence["generation"],
                "audit": evidence["topology"],
            },
            "resources": resources,
            "api_compile_probe": evidence["api"],
            "fixed_order_oracle": evidence["oracle"],
            "gates": gates,
            "operations": {
                "production_mesh_loaded_in_mfem": False,
                "field_created": False,
                "form_created": False,
                "operator_created": False,
                "assembly_performed": False,
                "solve_performed": False,
            },
            "next_step": (
                "root-user approval is required before any Tesla D1 PDE run; "
                "this D0 has no magnetic-field acceptance semantics"
            ),
        }
        _validate_schema(report, REPORT_SCHEMA_PATH, "D1 topology report")
        write_json(staging_dir / "benchmark.json", contract)
        write_json(staging_dir / "topology-report.json", report)
        (staging_dir / "README.md").write_text(
            "# MFEM annular v8 D1 topology D0 v2\n\n"
            f"Status: `{report['status']}`.\n\n"
            "This bundle contains topology/resource/API evidence only. It contains "
            "no magnetic PDE solve or accepted magnetic field.\n",
            encoding="utf-8",
        )
        _write_checksum_manifest(staging_dir, PRODUCER_FILES, "SHA256SUMS")
        staging_dir.rename(output_dir)
        if not all(gates.values()):
            failed = [name for name, passed in gates.items() if not passed]
            raise D1TopologyError(
                f"published rejected no-solve D0 evidence; failed gates: {failed}"
            )
        return report
    except BaseException:
        if staging_dir.exists():
            shutil.rmtree(staging_dir)
        raise


def validate_run(
    output_dir: Path, contract_path: Path = CONTRACT_PATH
) -> dict[str, Any]:
    contract = load_contract(contract_path)
    output_dir = output_dir.resolve()
    validation_path = output_dir / "validation-report.json"
    validation_seal = output_dir / "VALIDATION_SHA256SUMS"
    if validation_path.exists() or validation_seal.exists():
        raise D1TopologyError(
            "validation output already exists; run bundle is immutable"
        )
    _verify_checksum_manifest(output_dir, PRODUCER_FILES, "SHA256SUMS")
    snapshot = load_json(output_dir / "benchmark.json")
    if snapshot != contract:
        raise D1TopologyError("retained benchmark snapshot differs from the contract")
    report = load_json(output_dir / "topology-report.json")
    _validate_schema(report, REPORT_SCHEMA_PATH, "D1 topology report")
    if report["benchmark"] != {
        "id": contract["id"],
        "semantic_sha256": sha256_json(contract),
    }:
        raise D1TopologyError("report benchmark identity changed")
    mesh_path = output_dir / report["mesh"]["path"]
    if (
        _sha256_file(mesh_path) != report["mesh"]["sha256"]
        or mesh_path.stat().st_size != report["mesh"]["byte_length"]
    ):
        raise D1TopologyError("mesh artifact identity changed")
    topology = audit_mesh(parse_msh22(mesh_path), contract)
    oracle = compute_oracle(contract)
    api = run_api_probe(contract)
    gates = evaluate_gates(contract, topology, oracle, api, report["resources"])
    if topology != report["mesh"]["audit"]:
        raise D1TopologyError("independent topology audit differs from producer report")
    if oracle != report["fixed_order_oracle"]:
        raise D1TopologyError("complete independent fixed-order oracle differs")
    if api != report["api_compile_probe"]:
        raise D1TopologyError("independent API probe evidence differs")
    if gates != report["gates"]:
        raise D1TopologyError("retained producer gates differ from recomputation")
    expected_status = (
        "accepted-no-solve-evidence"
        if all(gates.values())
        else "rejected-no-solve-evidence"
    )
    if report["status"] != expected_status:
        raise D1TopologyError("producer status does not match its gates")
    validation = {
        "schema_version": "mfem-annular-v8-d1-topology-d0-validation/v2",
        "status": expected_status,
        "benchmark_semantic_sha256": sha256_json(contract),
        "benchmark_snapshot_sha256": _sha256_file(output_dir / "benchmark.json"),
        "producer_seal_sha256": _sha256_file(output_dir / "SHA256SUMS"),
        "report_sha256": _sha256_file(output_dir / "topology-report.json"),
        "mesh_sha256": _sha256_file(mesh_path),
        "independently_reparsed_mesh": True,
        "independently_recomputed_complete_fixed_order_oracle": True,
        "independently_reran_compile_probe_describe": True,
        "producer_status_and_gates_recomputed": True,
        "gates": gates,
        "production_d1_run": False,
        "pde_run": False,
    }
    _validate_schema(validation, VALIDATION_SCHEMA_PATH, "D1 topology validation")
    write_json(validation_path, validation)
    _write_checksum_manifest(
        output_dir,
        {"SHA256SUMS", "validation-report.json"},
        "VALIDATION_SHA256SUMS",
    )
    if not all(gates.values()):
        raise D1TopologyError("independent no-solve D0 validation rejected the run")
    return validation


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    for name in ("preflight", "build", "validate"):
        command = subparsers.add_parser(name)
        command.add_argument("--benchmark", type=Path, default=CONTRACT_PATH)
        if name != "preflight":
            command.add_argument("--output-dir", type=Path, required=True)
    worker = subparsers.add_parser("_worker", help=argparse.SUPPRESS)
    worker.add_argument("--benchmark", type=Path, required=True)
    worker.add_argument("--staging-dir", type=Path, required=True)
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = _parse_args(argv)
    if args.command == "preflight":
        print(json.dumps(preflight(args.benchmark), indent=2, sort_keys=True))
    elif args.command == "build":
        print(
            json.dumps(build(args.output_dir, args.benchmark), indent=2, sort_keys=True)
        )
    elif args.command == "validate":
        print(
            json.dumps(
                validate_run(args.output_dir, args.benchmark), indent=2, sort_keys=True
            )
        )
    else:
        _worker_evidence(args.staging_dir, args.benchmark)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
