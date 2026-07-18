"""Analytic BCC and Gmsh-owned embedded-site direct-3D discriminator."""

from __future__ import annotations

import argparse
import copy
import itertools
import math
import platform
import shutil
from collections import defaultdict
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator

from . import direct3d_geometry_discriminator as v2
from . import direct3d_topology_discriminator_v3 as v3
from .io import load_json, sha256_bytes, write_json

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_BENCHMARK = ROOT / "benchmarks" / "pn-junction-3d-bcc-discriminator-v4.json"
DEFAULT_OUTPUT_DIR = ROOT / "runs" / "2026-07-16-pn-junction-3d-bcc-discriminator-v4"
BENCHMARK_SCHEMA = ROOT / "schemas" / "benchmark-3d-bcc-discriminator-v4.schema.json"
REPORT_SCHEMA = ROOT / "schemas" / "report-3d-bcc-discriminator-v4.schema.json"
REPORT_SCHEMA_URI = (
    "https://physics-visualisations.local/schemas/"
    "report-3d-bcc-discriminator-v4.schema.json"
)
DISCRIMINATOR_SOURCE = Path(__file__).resolve()
V3_AUDIT_SOURCE = Path(v3.__file__).resolve()
V2_GEOMETRY_SOURCE = Path(v2.__file__).resolve()
GMSH_PARSER_SOURCE = ROOT / "src" / "physics_visualisations" / "gmsh_mesh_3d.py"
DEVSIM_MESH_ADAPTER_SOURCE = (
    ROOT / "src" / "physics_visualisations" / "devsim_3d_adapter.py"
)

Point = tuple[float, float, float]
Tet = tuple[Point, Point, Point, Point]
Edge = tuple[Point, Point]


class BCCDiscriminatorError(RuntimeError):
    """Raised when the BCC v4 evidence contract is violated."""


def _sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def _root_path(relative: str) -> Path:
    path = (ROOT / relative).resolve()
    if not path.is_relative_to(ROOT):
        raise BCCDiscriminatorError(f"path escapes repository root: {relative}")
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
    predecessor = contract["predecessor_v3"]
    for path_key, hash_key in (
        ("benchmark_path", "benchmark_sha256"),
        ("report_path", "report_sha256"),
        ("checksums_path", "checksums_sha256"),
    ):
        path = _root_path(predecessor[path_key])
        if not path.is_file() or _sha256_file(path) != predecessor[hash_key]:
            raise BCCDiscriminatorError(
                f"v3 predecessor hash mismatch: {predecessor[path_key]}"
            )
    retained = v3.validate(
        _root_path(predecessor["benchmark_path"]),
        _root_path(predecessor["report_path"]),
    )
    if (
        retained["decision"] != predecessor["required_decision"]
        or retained["pde_solve_performed"]
        or retained["eligible_candidate_ids"]
    ):
        raise BCCDiscriminatorError("v3 predecessor decision changed")


def load_contract(path: Path) -> tuple[dict[str, Any], str]:
    contract = load_json(path)
    errors = _schema_errors(contract, BENCHMARK_SCHEMA)
    if errors:
        raise BCCDiscriminatorError(f"benchmark schema violation: {errors[0]}")
    if contract["analytic_discriminator"]["production_connectivity_permitted"]:
        raise BCCDiscriminatorError("hand connectivity cannot be production output")
    _verify_predecessor(contract)
    return contract, _sha256_file(path)


def _edge_key(first: Point, second: Point) -> Edge:
    return (first, second) if first < second else (second, first)


def _local_geometry(points: Tet) -> tuple[dict[Edge, float], float, float, list[float]]:
    centre = v2._tetrahedron_circumcentre(points)
    barycentric = list(v2._tetrahedron_barycentric(points, centre))
    face_centres = tuple(
        v2._triangle_circumcentre(tuple(points[index] for index in face))
        for face in v2.OPPOSITE_FACES
    )
    edge_couples = {}
    dual_volume = 0.0
    for first, second in v2.LOCAL_EDGES:
        midpoint = v2._scale(v2._add(points[first], points[second]), 0.5)
        centre_to_midpoint = v2._sub(centre, midpoint)
        adjacent_faces = [index for index in range(4) if index not in (first, second)]
        couple = 0.5 * sum(
            v2._norm(
                v2._cross(
                    centre_to_midpoint,
                    v2._sub(face_centres[index], centre),
                )
            )
            for index in adjacent_faces
        )
        length = v2._norm(v2._sub(points[first], points[second]))
        edge_couples[_edge_key(points[first], points[second])] = couple
        dual_volume += 2.0 * length * couple / 6.0
    physical_volume = abs(v2._tetrahedron_signed_six_volume(points)) / 6.0
    return edge_couples, dual_volume, physical_volume, barycentric


def _analytic_cell(points: Tet) -> dict[str, Any]:
    edge_couples, dual_volume, physical_volume, barycentric = _local_geometry(points)
    centre = v2._tetrahedron_circumcentre(points)
    return {
        "circumcentre": list(centre),
        "barycentric_coordinates": barycentric,
        "minimum_barycentric_coordinate": min(barycentric),
        "physical_volume": physical_volume,
        "dual_to_physical_volume_ratio": dual_volume / physical_volume,
        "edge_lengths": sorted(
            v2._norm(v2._sub(first, second)) for first, second in edge_couples
        ),
    }


def _ideal_bcc_tetrahedra(radius: int) -> set[Tet]:
    tetrahedra: set[Tet] = set()

    def add(points: tuple[Point, Point, Point, Point]) -> None:
        tetrahedra.add(tuple(sorted(points)))  # type: ignore[arg-type]

    indices = range(-radius, radius + 1)
    for i, j, k in itertools.product(indices, repeat=3):
        centres = ((i - 0.5, j + 0.5, k + 0.5), (i + 0.5, j + 0.5, k + 0.5))
        face = ((i, j, k), (i, j + 1, k), (i, j + 1, k + 1), (i, j, k + 1))
        for index in range(4):
            add((centres[0], centres[1], face[index], face[(index + 1) % 4]))
        centres = ((i + 0.5, j - 0.5, k + 0.5), (i + 0.5, j + 0.5, k + 0.5))
        face = ((i, j, k), (i + 1, j, k), (i + 1, j, k + 1), (i, j, k + 1))
        for index in range(4):
            add((centres[0], centres[1], face[index], face[(index + 1) % 4]))
        centres = ((i + 0.5, j + 0.5, k - 0.5), (i + 0.5, j + 0.5, k + 0.5))
        face = ((i, j, k), (i + 1, j, k), (i + 1, j + 1, k), (i, j + 1, k))
        for index in range(4):
            add((centres[0], centres[1], face[index], face[(index + 1) % 4]))
    return tetrahedra


def _stencil_automorphisms(
    node: Point, incident_tetrahedra: set[Tet]
) -> dict[str, float]:
    transforms = {
        "reflect_y": lambda value: (
            value[0],
            2.0 * node[1] - value[1],
            value[2],
        ),
        "reflect_z": lambda value: (
            value[0],
            value[1],
            2.0 * node[2] - value[2],
        ),
        "rotate_yz_180": lambda value: (
            value[0],
            2.0 * node[1] - value[1],
            2.0 * node[2] - value[2],
        ),
        "exchange_yz": lambda value: (
            value[0],
            node[1] + value[2] - node[2],
            node[2] + value[1] - node[1],
        ),
    }
    return {
        name: len(
            incident_tetrahedra
            & {
                tuple(sorted(transform(point) for point in tetrahedron))
                for tetrahedron in incident_tetrahedra
            }
        )
        / len(incident_tetrahedra)
        for name, transform in transforms.items()
    }


def _analytic_stencil(
    node: Point,
    tetrahedra: set[Tet],
    edge_couples: dict[Edge, float],
    node_volumes: dict[Point, float],
) -> dict[str, Any]:
    incident_tetrahedra = {
        tetrahedron for tetrahedron in tetrahedra if node in tetrahedron
    }
    incident_edges = [edge for edge in edge_couples if node in edge]
    linear_row = 0.0
    quadratic_row = 0.0
    left_flux = 0.0
    right_flux = 0.0
    left_weight = 0.0
    right_weight = 0.0
    for edge in incident_edges:
        other = edge[1] if edge[0] == node else edge[0]
        weight = edge_couples[edge] / v2._norm(v2._sub(node, other))
        linear_row += weight * (node[0] - other[0])
        quadratic_row += weight * (node[0] ** 2 - other[0] ** 2)
        if other[0] < node[0]:
            left_weight += weight
            left_flux += weight * (node[0] - other[0])
        elif other[0] > node[0]:
            right_weight += weight
            right_flux += weight * (other[0] - node[0])
    volume = node_volumes[node]
    return {
        "coordinate": list(node),
        "incident_tetrahedron_count": len(incident_tetrahedra),
        "incident_edge_count": len(incident_edges),
        "node_volume": volume,
        "linear_x_row_per_length": linear_row / volume,
        "quadratic_x_row": quadratic_row / volume,
        "x_flux_imbalance": abs(left_flux - right_flux) / max(left_flux, right_flux),
        "left_right_coefficient_deviation": abs(left_weight - right_weight)
        / max(left_weight, right_weight),
        "automorphisms": _stencil_automorphisms(node, incident_tetrahedra),
    }


def analytic_discriminator(contract: dict[str, Any]) -> dict[str, Any]:
    definition = contract["analytic_discriminator"]
    interior = tuple(tuple(point) for point in definition["interior_disphenoid_points"])
    boundary = tuple(
        tuple(point) for point in definition["boundary_orthoscheme_points"]
    )
    tetrahedra = _ideal_bcc_tetrahedra(definition["lattice_range"])
    edge_couples: dict[Edge, float] = defaultdict(float)
    node_volumes: dict[Point, float] = defaultdict(float)
    for tetrahedron in tetrahedra:
        local_couples, dual_volume, physical_volume, barycentric = _local_geometry(
            tetrahedron
        )
        if not math.isclose(dual_volume, physical_volume, rel_tol=1e-14):
            raise BCCDiscriminatorError("ideal BCC tetrahedron is not dual-exact")
        if min(barycentric) <= 0.0:
            raise BCCDiscriminatorError("ideal BCC tetrahedron is not well-centred")
        for edge, couple in local_couples.items():
            edge_couples[edge] += couple
            contribution = v2._norm(v2._sub(edge[0], edge[1])) * couple / 6.0
            node_volumes[edge[0]] += contribution
            node_volumes[edge[1]] += contribution
    return {
        "role": "diagnostic-only",
        "production_connectivity_permitted": False,
        "interior_disphenoid": _analytic_cell(interior),  # type: ignore[arg-type]
        "boundary_orthoscheme": _analytic_cell(boundary),  # type: ignore[arg-type]
        "central_corner_stencil": _analytic_stencil(
            (0.0, 0.0, 0.0), tetrahedra, edge_couples, node_volumes
        ),
        "central_body_stencil": _analytic_stencil(
            (0.5, 0.5, 0.5), tetrahedra, edge_couples, node_volumes
        ),
        "status": "locally-viable-diagnostic",
    }


def _values(lower: float, upper: float, step: float) -> list[float]:
    return [lower + index * step for index in range(round((upper - lower) / step) + 1)]


def _bcc_sites(candidate: dict[str, Any], contract: dict[str, Any]) -> set[Point]:
    factor = contract["unit_boundary"]["coordinate_m_to_cm_factor"]
    geometry = contract["geometry"]
    length = geometry["length_m"] * factor
    junction = geometry["junction_x_m"] * factor
    width = geometry["width_m"] * factor
    depth = geometry["depth_m"] * factor
    spacing = candidate["lattice_spacing_m"] * factor
    boundary_spacing = candidate["boundary_site_spacing_m"] * factor
    sites: set[Point] = set(
        itertools.product(
            _values(0.0, length, spacing),
            _values(-width / 2.0, width / 2.0, spacing),
            _values(-depth / 2.0, depth / 2.0, spacing),
        )
    )
    sites.update(
        itertools.product(
            _values(spacing / 2.0, length - spacing / 2.0, spacing),
            _values(
                -width / 2.0 + spacing / 2.0,
                width / 2.0 - spacing / 2.0,
                spacing,
            ),
            _values(
                -depth / 2.0 + spacing / 2.0,
                depth / 2.0 - spacing / 2.0,
                spacing,
            ),
        )
    )
    for x_coordinate in (0.0, junction, length):
        sites.update(
            (x_coordinate, y, z)
            for y, z in itertools.product(
                _values(-width / 2.0, width / 2.0, boundary_spacing),
                _values(-depth / 2.0, depth / 2.0, boundary_spacing),
            )
        )
    for y_coordinate in (-width / 2.0, width / 2.0):
        sites.update(
            (x, y_coordinate, z)
            for x, z in itertools.product(
                _values(0.0, length, boundary_spacing),
                _values(-depth / 2.0, depth / 2.0, boundary_spacing),
            )
        )
    for z_coordinate in (-depth / 2.0, depth / 2.0):
        sites.update(
            (x, y, z_coordinate)
            for x, y in itertools.product(
                _values(0.0, length, boundary_spacing),
                _values(-width / 2.0, width / 2.0, boundary_spacing),
            )
        )
    return sites


def _generate_embedded_bcc(
    output_path: Path,
    candidate: dict[str, Any],
    contract: dict[str, Any],
) -> tuple[list[str], int]:
    gmsh = v3._gmsh_start(f"direct3d-v4-{candidate['id']}")
    try:
        factor = contract["unit_boundary"]["coordinate_m_to_cm_factor"]
        geometry = contract["geometry"]
        length = geometry["length_m"] * factor
        junction = geometry["junction_x_m"] * factor
        width = geometry["width_m"] * factor
        depth = geometry["depth_m"] * factor
        spacing = candidate["lattice_spacing_m"] * factor
        boundary_spacing = candidate["boundary_site_spacing_m"] * factor
        tolerance = 1e-10
        gmsh.option.setNumber("Geometry.Tolerance", tolerance)
        gmsh.model.add(candidate["id"])
        occ = gmsh.model.occ
        left = occ.addBox(0.0, -width / 2.0, -depth / 2.0, junction, width, depth)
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
        volumes = [tag for _, tag in gmsh.model.getEntities(3)]
        surfaces = [tag for _, tag in gmsh.model.getEntities(2)]
        groups = {
            "Bulk": volumes,
            "Anode": [],
            "Cathode": [],
            "Junction": [],
            "Sidewalls": [],
        }
        for tag in surfaces:
            x_coordinate = float(occ.getCenterOfMass(2, tag)[0])
            upward, _ = gmsh.model.getAdjacencies(2, tag)
            if abs(x_coordinate) <= tolerance:
                groups["Anode"].append(tag)
            elif abs(x_coordinate - length) <= tolerance:
                groups["Cathode"].append(tag)
            elif abs(x_coordinate - junction) <= tolerance and len(upward) == 2:
                groups["Junction"].append(tag)
            else:
                groups["Sidewalls"].append(tag)
        for _, tag in gmsh.model.getEntities(1):
            bounds = gmsh.model.getBoundingBox(1, tag)
            curve_length = (
                max(
                    bounds[3] - bounds[0],
                    bounds[4] - bounds[1],
                    bounds[5] - bounds[2],
                )
                - 2e-7
            )
            gmsh.model.mesh.setTransfiniteCurve(
                tag, round(curve_length / boundary_spacing) + 1
            )
        sites = _bcc_sites(candidate, contract)
        added = []
        for coordinate in sorted(sites):
            x_value, y_value, z_value = coordinate
            plane_count = sum(
                (
                    any(
                        abs(x_value - plane) <= tolerance
                        for plane in (0.0, junction, length)
                    ),
                    any(
                        abs(y_value - plane) <= tolerance
                        for plane in (-width / 2.0, width / 2.0)
                    ),
                    any(
                        abs(z_value - plane) <= tolerance
                        for plane in (-depth / 2.0, depth / 2.0)
                    ),
                )
            )
            if plane_count < 2:
                added.append(
                    (
                        occ.addPoint(*coordinate, spacing),
                        coordinate,
                        plane_count,
                    )
                )
        occ.synchronize()
        for point_tag, coordinate, plane_count in added:
            dimension = 2 if plane_count == 1 else 3
            entities = surfaces if dimension == 2 else volumes
            matches = []
            for entity_tag in entities:
                bounds = gmsh.model.getBoundingBox(dimension, entity_tag)
                if all(
                    bounds[index] - 2e-7
                    <= coordinate[index]
                    <= bounds[index + 3] + 2e-7
                    for index in range(3)
                ):
                    matches.append(entity_tag)
            if len(matches) != 1:
                raise BCCDiscriminatorError(
                    f"embedded BCC site owner is not unique: {coordinate}"
                )
            gmsh.model.mesh.embed(0, [point_tag], dimension, matches[0])
        v3._set_physical_groups(gmsh, groups, contract)
        gmsh.option.setNumber("Mesh.MeshSizeMin", spacing)
        gmsh.option.setNumber("Mesh.MeshSizeMax", spacing)
        gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
        gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
        gmsh.option.setNumber("Mesh.Algorithm", 5)
        gmsh.option.setNumber("Mesh.Algorithm3D", candidate["algorithm_3d"])
        gmsh.option.setNumber("Mesh.Optimize", 0)
        gmsh.option.setNumber("Mesh.OptimizeNetgen", 0)
        v3._set_mesh_output_options(gmsh, contract)
        gmsh.model.mesh.generate(3)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        gmsh.write(str(output_path))
        return list(gmsh.logger.get()), len(sites)
    finally:
        v3._gmsh_finish(gmsh)


def _candidate_paths(root: Path, identifier: str) -> dict[str, Path]:
    return v3._candidate_paths(root, identifier)


def _generate_candidate_meshes(
    root: Path, candidate: dict[str, Any], contract: dict[str, Any]
) -> tuple[dict[str, Path], int]:
    paths = _candidate_paths(root, candidate["id"])
    primary_messages, site_count = _generate_embedded_bcc(
        paths["primary_native"], candidate, contract
    )
    repeat_messages, repeat_site_count = _generate_embedded_bcc(
        paths["repeat_native"], candidate, contract
    )
    if repeat_site_count != site_count:
        raise BCCDiscriminatorError("requested BCC site count changed on repeat")
    conversion_messages = v3._scale_native_mesh_to_si(
        paths["primary_native"], paths["primary_si"], contract
    )
    conversion_messages.extend(
        v3._scale_native_mesh_to_si(
            paths["repeat_native"], paths["repeat_si"], contract
        )
    )
    v3._write_text(paths["primary_log"], "\n".join(primary_messages) + "\n")
    v3._write_text(paths["repeat_log"], "\n".join(repeat_messages) + "\n")
    v3._write_text(paths["conversion_log"], "\n".join(conversion_messages) + "\n")
    return paths, site_count


def _evaluate_candidate(
    candidate: dict[str, Any],
    paths: dict[str, Path],
    contract: dict[str, Any],
    site_count: int,
    *,
    write_raw_audit: bool,
) -> dict[str, Any]:
    evaluated, _ = v3._evaluate_candidate(
        candidate, paths, contract, write_raw_audit=write_raw_audit
    )
    evaluated["requested_site_count"] = site_count
    evaluated["gmsh_output_node_count"] = evaluated["mesh_preflight"]["node_count"]
    return evaluated


def _project_source_hashes() -> dict[str, str]:
    return {
        "discriminator_source_sha256": _sha256_file(DISCRIMINATOR_SOURCE),
        "v3_audit_source_sha256": _sha256_file(V3_AUDIT_SOURCE),
        "v2_geometry_source_sha256": _sha256_file(V2_GEOMETRY_SOURCE),
        "gmsh_parser_source_sha256": _sha256_file(GMSH_PARSER_SOURCE),
        "devsim_mesh_adapter_source_sha256": _sha256_file(DEVSIM_MESH_ADAPTER_SOURCE),
        "benchmark_schema_sha256": _sha256_file(BENCHMARK_SCHEMA),
        "report_schema_sha256": _sha256_file(REPORT_SCHEMA),
    }


def generate(benchmark_path: Path, output_dir: Path) -> dict[str, Any]:
    contract, contract_hash = load_contract(benchmark_path)
    if output_dir.exists() and any(output_dir.iterdir()):
        raise BCCDiscriminatorError(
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
        raise BCCDiscriminatorError("Gmsh version changed")
    if info["version"] != contract["dependencies"]["devsim"]["required_version"]:
        raise BCCDiscriminatorError("DEVSIM version changed")
    analytic = analytic_discriminator(contract)
    candidates = []
    for candidate in contract["production_candidates"]:
        paths, site_count = _generate_candidate_meshes(output_dir, candidate, contract)
        candidates.append(
            _evaluate_candidate(
                candidate,
                paths,
                contract,
                site_count,
                write_raw_audit=True,
            )
        )
    eligible = [
        candidate["id"]
        for candidate in candidates
        if candidate["status"] == "eligible-for-screen"
    ]
    integration_gap = not eligible and analytic["status"] == "locally-viable-diagnostic"
    report = {
        "$schema": REPORT_SCHEMA_URI,
        "schema_version": "direct3d-bcc-discriminator-report/v4",
        "benchmark": {
            "id": contract["id"],
            "schema_version": contract["schema_version"],
            "sha256": contract_hash,
        },
        "claim_level": "analytic-local-and-gmsh-topology-only-no-pde",
        "pde_solve_performed": False,
        "dependencies": {
            "gmsh_version": gmsh.__version__,
            "devsim_version": str(info["version"]),
            "devsim_extended_precision": bool(info.get("extended_precision", False)),
            **_project_source_hashes(),
        },
        "predecessor_v3": {
            "hashes_verified": True,
            "decision": "rejected",
            "pde_solve_performed": False,
        },
        "upstream_source_evidence": copy.deepcopy(contract["upstream_source_evidence"]),
        "analytic_discriminator": analytic,
        "production_candidates": candidates,
        "eligible_candidate_ids": eligible,
        "decision": "eligible-for-screen" if eligible else "rejected",
        "integration_gap": {
            "demonstrated": integration_gap,
            "summary": (
                "Ideal BCC cells are locally dual-exact, but neither supported "
                "Gmsh embedded-site Delaunay nor HXT emitted a conformal topology "
                "that passed the frozen dual, row, and symmetry gates."
            ),
            "architecture_review_required": integration_gap,
        },
        "files": v3._run_files(output_dir),
        "limitations": copy.deepcopy(contract["limitations"]),
    }
    errors = _schema_errors(report, REPORT_SCHEMA)
    if errors:
        raise BCCDiscriminatorError(f"report schema violation: {errors[0]}")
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
    v3._write_text(
        output_dir / "README.md",
        "# Direct-3D BCC discriminator v4\n\n"
        "The ideal hand-enumerated lattice is diagnostic-only. Only Gmsh-owned "
        "connectivity participates in production admission.\n\n"
        f"Decision: **{report['decision']}**. Eligible candidates: "
        f"{', '.join(eligible) if eligible else 'none'}. No PDE was solved.\n",
    )
    checksum_files = sorted(
        path
        for path in output_dir.rglob("*")
        if path.is_file() and path.name != "SHA256SUMS"
    )
    v3._write_text(
        output_dir / "SHA256SUMS",
        "".join(
            f"{_sha256_file(path)}  {path.relative_to(output_dir)}\n"
            for path in checksum_files
        ),
    )
    return report


def validate(benchmark_path: Path, report_path: Path) -> dict[str, Any]:
    contract, contract_hash = load_contract(benchmark_path)
    report = load_json(report_path)
    errors = _schema_errors(report, REPORT_SCHEMA)
    if errors:
        raise BCCDiscriminatorError(f"report schema violation: {errors[0]}")
    if report["benchmark"]["sha256"] != contract_hash:
        raise BCCDiscriminatorError("report benchmark hash changed")
    for name, expected in _project_source_hashes().items():
        if report["dependencies"][name] != expected:
            raise BCCDiscriminatorError(f"project source hash changed: {name}")
    root = report_path.parent
    for item in report["files"]:
        path = (root / item["path"]).resolve()
        if not path.is_relative_to(root.resolve()):
            raise BCCDiscriminatorError("report file escapes run directory")
        if not path.is_file() or _sha256_file(path) != item["sha256"]:
            raise BCCDiscriminatorError(f"report file hash mismatch: {item['path']}")
    analytic = analytic_discriminator(contract)
    v3._compare_values(report["analytic_discriminator"], analytic, "analytic")
    recomputed = []
    for candidate in contract["production_candidates"]:
        paths = _candidate_paths(root, candidate["id"])
        recomputed.append(
            _evaluate_candidate(
                candidate,
                paths,
                contract,
                len(_bcc_sites(candidate, contract)),
                write_raw_audit=False,
            )
        )
    v3._compare_values(report["production_candidates"], recomputed, "candidates")
    eligible = [
        candidate["id"]
        for candidate in recomputed
        if candidate["status"] == "eligible-for-screen"
    ]
    if report["eligible_candidate_ids"] != eligible:
        raise BCCDiscriminatorError("eligible candidate inventory changed")
    expected_decision = "eligible-for-screen" if eligible else "rejected"
    if report["decision"] != expected_decision:
        raise BCCDiscriminatorError("decision changed")
    for line in (root / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        expected_hash, relative = line.split("  ", 1)
        path = root / relative
        if not path.is_file() or _sha256_file(path) != expected_hash:
            raise BCCDiscriminatorError(f"checksum mismatch: {relative}")
    return report


def preflight(benchmark_path: Path) -> dict[str, Any]:
    contract, contract_hash = load_contract(benchmark_path)
    import devsim
    import gmsh

    info = devsim.get_parameter(name="info")
    if gmsh.__version__ != contract["dependencies"]["gmsh"]["required_version"]:
        raise BCCDiscriminatorError("Gmsh version changed")
    if info["version"] != contract["dependencies"]["devsim"]["required_version"]:
        raise BCCDiscriminatorError("DEVSIM version changed")
    analytic = analytic_discriminator(contract)
    return {
        "benchmark": contract["id"],
        "benchmark_sha256": contract_hash,
        "gmsh": gmsh.__version__,
        "devsim": str(info["version"]),
        "predecessor_v3_verified": True,
        "analytic_status": analytic["status"],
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
    except BCCDiscriminatorError as error:
        parser.exit(1, f"BCC discriminator failed: {error}\n")


if __name__ == "__main__":
    main()
