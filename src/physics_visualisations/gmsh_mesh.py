"""Reproducible Gmsh geometry seam for the future 2D symmetry benchmark.

This module generates and audits geometry only.  It deliberately creates no
semiconductor models, equations, fields, or solver results.
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import io
import math
import platform
import shlex
import shutil
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator

from .io import load_json, sha256_bytes, sha256_json, write_json

ROOT = Path(__file__).resolve().parents[2]
SPEC_SCHEMA_PATH = ROOT / "schemas" / "mesh-2d-symmetry.schema.json"
MANIFEST_SCHEMA_PATH = ROOT / "schemas" / "mesh-manifest.schema.json"
CANONICAL_COMMAND = (
    "uv run --group geometry --frozen python -m "
    "physics_visualisations.gmsh_mesh build "
    "--spec benchmarks/pn-junction-2d-symmetry-mesh-v0.json "
    "--output-dir runs/2026-07-16-pn-junction-2d-mesh-seam"
)


class MeshContractError(RuntimeError):
    """A generated or imported mesh violates the frozen geometry contract."""


@dataclass(frozen=True)
class PhysicalGroup:
    dimension: int
    tag: int
    name: str


@dataclass(frozen=True)
class MeshElement:
    tag: int
    element_type: int
    physical_tag: int
    entity_tag: int
    node_tags: tuple[int, ...]


@dataclass(frozen=True)
class ParsedMsh22:
    version: str
    nodes: dict[int, tuple[float, float, float]]
    elements: tuple[MeshElement, ...]
    physical_groups: tuple[PhysicalGroup, ...]


def load_mesh_spec(path: Path) -> tuple[dict[str, Any], str]:
    """Load and validate the frozen mesh input."""
    spec = load_json(path)
    Draft202012Validator(load_json(SPEC_SCHEMA_PATH)).validate(spec)
    groups = spec["physical_groups"]
    dimension_tags = [(group["dimension"], group["tag"]) for group in groups.values()]
    if len(set(dimension_tags)) != len(dimension_tags):
        raise MeshContractError("physical-group tags must be unique within a dimension")
    return spec, sha256_json(spec)


def _section(lines: list[str], name: str) -> list[str]:
    start_marker = f"${name}"
    end_marker = f"$End{name}"
    try:
        start = lines.index(start_marker)
        end = lines.index(end_marker, start + 1)
    except ValueError as error:
        raise MeshContractError(f"MSH section {name} is missing") from error
    return lines[start + 1 : end]


def parse_msh22(path: Path) -> ParsedMsh22:
    """Parse the minimal ASCII MSH 2.2 subset used by the integration boundary."""
    lines = path.read_text(encoding="utf-8").splitlines()
    mesh_format = _section(lines, "MeshFormat")
    if len(mesh_format) != 1:
        raise MeshContractError("MSH MeshFormat section is malformed")
    format_parts = mesh_format[0].split()
    if format_parts != ["2.2", "0", "8"]:
        found = " ".join(format_parts) if format_parts else "empty"
        raise MeshContractError(
            f"DEVSIM 2.10 compatibility requires ASCII MSH 2.2 (2.2 0 8); found {found}"
        )

    physical_lines = _section(lines, "PhysicalNames")
    try:
        physical_count = int(physical_lines[0])
    except (IndexError, ValueError) as error:
        raise MeshContractError("MSH PhysicalNames count is malformed") from error
    if len(physical_lines) != physical_count + 1:
        raise MeshContractError("MSH PhysicalNames count does not match its records")
    physical_groups: list[PhysicalGroup] = []
    for line in physical_lines[1:]:
        values = shlex.split(line)
        if len(values) != 3:
            raise MeshContractError("MSH physical-group record is malformed")
        physical_groups.append(
            PhysicalGroup(dimension=int(values[0]), tag=int(values[1]), name=values[2])
        )

    node_lines = _section(lines, "Nodes")
    try:
        node_count = int(node_lines[0])
    except (IndexError, ValueError) as error:
        raise MeshContractError("MSH Nodes count is malformed") from error
    if len(node_lines) != node_count + 1:
        raise MeshContractError("MSH Nodes count does not match its records")
    nodes: dict[int, tuple[float, float, float]] = {}
    for line in node_lines[1:]:
        values = line.split()
        if len(values) != 4:
            raise MeshContractError("MSH node record is malformed")
        tag = int(values[0])
        if tag in nodes:
            raise MeshContractError(f"duplicate MSH node tag {tag}")
        nodes[tag] = (float(values[1]), float(values[2]), float(values[3]))

    element_lines = _section(lines, "Elements")
    try:
        element_count = int(element_lines[0])
    except (IndexError, ValueError) as error:
        raise MeshContractError("MSH Elements count is malformed") from error
    if len(element_lines) != element_count + 1:
        raise MeshContractError("MSH Elements count does not match its records")
    elements: list[MeshElement] = []
    expected_nodes = {1: 2, 2: 3}
    for line in element_lines[1:]:
        values = [int(value) for value in line.split()]
        if len(values) < 6:
            raise MeshContractError("MSH element record is malformed")
        tag, element_type, tag_count = values[:3]
        if element_type not in expected_nodes:
            raise MeshContractError(f"unsupported MSH element type {element_type}")
        if tag_count < 2 or len(values) != 3 + tag_count + expected_nodes[element_type]:
            raise MeshContractError("MSH element tags or connectivity are malformed")
        physical_tag = values[3]
        entity_tag = values[4]
        node_tags = tuple(values[3 + tag_count :])
        if any(node not in nodes for node in node_tags):
            raise MeshContractError("MSH element references an unknown node")
        elements.append(
            MeshElement(tag, element_type, physical_tag, entity_tag, node_tags)
        )

    return ParsedMsh22("2.2", nodes, tuple(elements), tuple(physical_groups))


def _signed_double_area(
    nodes: dict[int, tuple[float, float, float]], element: MeshElement
) -> float:
    first, second, third = (nodes[tag] for tag in element.node_tags)
    return (second[0] - first[0]) * (third[1] - first[1]) - (third[0] - first[0]) * (
        second[1] - first[1]
    )


def _topology_hash(mesh: ParsedMsh22) -> str:
    group_by_tag = {
        (group.dimension, group.tag): group.name for group in mesh.physical_groups
    }
    canonical_elements = []
    for element in mesh.elements:
        dimension = 1 if element.element_type == 1 else 2
        canonical_elements.append(
            {
                "type": element.element_type,
                "physical_group": group_by_tag[(dimension, element.physical_tag)],
                "coordinates": [mesh.nodes[tag] for tag in element.node_tags],
            }
        )
    canonical_elements.sort(key=lambda value: repr(value))
    return sha256_json(
        {
            "physical_groups": sorted(
                (group.dimension, group.tag, group.name)
                for group in mesh.physical_groups
            ),
            "elements": canonical_elements,
        }
    )


def _clustered_coordinates(values: list[float], tolerance: float) -> list[float]:
    clustered: list[float] = []
    for value in sorted(values):
        if not clustered or value - clustered[-1] > tolerance:
            clustered.append(value)
    return clustered


def audit_mesh(path: Path, spec: dict[str, Any]) -> dict[str, Any]:
    """Re-read the MSH file and independently assert the frozen mesh contract."""
    mesh = parse_msh22(path)
    expected_groups = spec["physical_groups"]
    actual_groups = {group.name: group for group in mesh.physical_groups}
    if set(actual_groups) != set(expected_groups):
        missing = sorted(set(expected_groups) - set(actual_groups))
        unexpected = sorted(set(actual_groups) - set(expected_groups))
        raise MeshContractError(
            "physical-group identity mismatch; "
            f"missing={missing}, unexpected={unexpected}"
        )
    for name, expected in expected_groups.items():
        actual = actual_groups[name]
        if (actual.dimension, actual.tag) != (expected["dimension"], expected["tag"]):
            raise MeshContractError(f"physical-group dimension/tag mismatch for {name}")

    line_elements = [element for element in mesh.elements if element.element_type == 1]
    triangles = [element for element in mesh.elements if element.element_type == 2]
    unsupported_physical_tags = {
        (1 if element.element_type == 1 else 2, element.physical_tag)
        for element in mesh.elements
    } - {(group.dimension, group.tag) for group in mesh.physical_groups}
    if unsupported_physical_tags:
        raise MeshContractError("elements reference undeclared physical-group tags")

    areas = [_signed_double_area(mesh.nodes, triangle) for triangle in triangles]
    if not areas or min(areas) <= spec["acceptance"]["minimum_signed_double_area_m2"]:
        minimum = min(areas) if areas else float("nan")
        raise MeshContractError(
            "triangle orientation/Jacobian must be positive; "
            f"minimum signed double area={minimum}"
        )

    coordinate_tolerance = spec["acceptance"]["coordinate_deduplication_tolerance_m"]
    xs = _clustered_coordinates(
        [coordinate[0] for coordinate in mesh.nodes.values()], coordinate_tolerance
    )
    ys = _clustered_coordinates(
        [coordinate[1] for coordinate in mesh.nodes.values()], coordinate_tolerance
    )
    zs = _clustered_coordinates(
        [coordinate[2] for coordinate in mesh.nodes.values()], coordinate_tolerance
    )
    junction = spec["geometry"]["junction_x_m"]
    try:
        junction_index = xs.index(junction)
    except ValueError as error:
        raise MeshContractError(
            "the conformal junction x coordinate is missing"
        ) from error
    if junction_index == 0 or junction_index == len(xs) - 1:
        raise MeshContractError("junction is not internal to the x mesh")
    left_spacing = junction - xs[junction_index - 1]
    right_spacing = xs[junction_index + 1] - junction

    acceptance = spec["acceptance"]
    exact_metrics = {
        "node_count": len(mesh.nodes),
        "triangle_count": len(triangles),
        "unique_x_count": len(xs),
        "unique_y_count": len(ys),
    }
    for name, observed in exact_metrics.items():
        if observed != acceptance[name]:
            raise MeshContractError(
                f"{name} mismatch: observed {observed}, expected {acceptance[name]}"
            )

    elements_by_group: dict[str, list[MeshElement]] = {}
    for group in mesh.physical_groups:
        element_type = 1 if group.dimension == 1 else 2
        elements_by_group[group.name] = [
            element
            for element in mesh.elements
            if element.element_type == element_type
            and element.physical_tag == group.tag
        ]
    expected_line_counts = {
        "Anode": acceptance["anode_line_element_count"],
        "Cathode": acceptance["cathode_line_element_count"],
        "Junction": acceptance["junction_line_element_count"],
        "Sidewalls": acceptance["sidewall_line_element_count"],
    }
    for name, expected_count in expected_line_counts.items():
        observed = len(elements_by_group[name])
        if observed != expected_count:
            raise MeshContractError(
                f"{name} line-element count mismatch: observed {observed}, "
                f"expected {expected_count}"
            )
    if len(elements_by_group["Bulk"]) != acceptance["triangle_count"]:
        raise MeshContractError("Bulk does not own every triangle")

    expected_spacing = acceptance["junction_adjacent_spacing_m"]
    spacing_tolerance = acceptance["junction_spacing_relative_tolerance"]
    for side, observed in (("left", left_spacing), ("right", right_spacing)):
        if not math.isclose(
            observed, expected_spacing, rel_tol=spacing_tolerance, abs_tol=0.0
        ):
            raise MeshContractError(
                f"{side} junction spacing mismatch: observed {observed:.17g}, "
                f"expected {expected_spacing:.17g}"
            )

    geometry = spec["geometry"]
    expected_bounds = {
        "x": [0.0, geometry["length_m"]],
        "y": [0.0, geometry["height_m"]],
        "z": [spec["coordinate_system"]["z_m"]] * 2,
    }
    observed_bounds = {
        "x": [xs[0], xs[-1]],
        "y": [ys[0], ys[-1]],
        "z": [zs[0], zs[-1]],
    }
    if observed_bounds != expected_bounds:
        raise MeshContractError(
            f"mesh bounding box mismatch: observed {observed_bounds}, "
            f"expected {expected_bounds}"
        )

    group_manifest = {}
    for name, expected in expected_groups.items():
        members = elements_by_group[name]
        group_manifest[name] = {
            "dimension": expected["dimension"],
            "tag": expected["tag"],
            "entity_tags": sorted({element.entity_tag for element in members}),
            "element_count": len(members),
            "meaning": expected["meaning"],
        }
    return {
        "mesh": mesh,
        "physical_groups": group_manifest,
        "metrics": {
            "node_count": len(mesh.nodes),
            "line_element_count": len(line_elements),
            "triangle_count": len(triangles),
            "unique_x_count": len(xs),
            "unique_y_count": len(ys),
            "bounding_box_m": observed_bounds,
            "junction_left_spacing_m": left_spacing,
            "junction_right_spacing_m": right_spacing,
            "minimum_signed_double_area_m2": min(areas),
            "maximum_signed_double_area_m2": max(areas),
        },
        "topology_sha256": _topology_hash(mesh),
    }


def generate_gmsh_mesh(
    spec: dict[str, Any], output_path: Path
) -> tuple[str, list[str]]:
    """Generate the two-surface transfinite mesh using the pinned Gmsh API."""
    import gmsh

    required_version = spec["generator"]["required_version"]
    if gmsh.__version__ != required_version:
        raise MeshContractError(
            f"Gmsh {required_version} required; found {gmsh.__version__}"
        )
    output_path.parent.mkdir(parents=True, exist_ok=True)
    gmsh.initialize(["physics-vis-gmsh"], readConfigFiles=False)
    messages: list[str] = []
    try:
        gmsh.logger.start()
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("General.NumThreads", spec["generator"]["num_threads"])
        gmsh.option.setNumber("Mesh.MaxNumThreads1D", 1)
        gmsh.option.setNumber("Mesh.MaxNumThreads2D", 1)
        gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
        gmsh.option.setNumber("Mesh.Binary", 0)
        gmsh.option.setNumber("Mesh.SaveAll", 0)
        gmsh.option.setNumber("Mesh.ElementOrder", 1)
        gmsh.option.setNumber("Mesh.RandomFactor", 0)

        gmsh.model.add(spec["id"])
        geometry = spec["geometry"]
        length = geometry["length_m"]
        height = geometry["height_m"]
        junction = geometry["junction_x_m"]
        z = spec["coordinate_system"]["z_m"]
        point = gmsh.model.geo.addPoint
        point(0.0, 0.0, z, tag=1)
        point(junction, 0.0, z, tag=2)
        point(length, 0.0, z, tag=3)
        point(0.0, height, z, tag=4)
        point(junction, height, z, tag=5)
        point(length, height, z, tag=6)

        line = gmsh.model.geo.addLine
        bottom_left = line(1, 2, tag=1)
        junction_line = line(2, 5, tag=2)
        top_left = line(4, 5, tag=3)
        anode = line(4, 1, tag=4)
        bottom_right = line(3, 2, tag=5)
        top_right = line(6, 5, tag=6)
        cathode = line(3, 6, tag=7)

        left_loop = gmsh.model.geo.addCurveLoop(
            [bottom_left, junction_line, -top_left, anode], tag=1
        )
        right_loop = gmsh.model.geo.addCurveLoop(
            [-bottom_right, cathode, top_right, -junction_line], tag=2
        )
        left_surface = gmsh.model.geo.addPlaneSurface([left_loop], tag=1)
        right_surface = gmsh.model.geo.addPlaneSurface([right_loop], tag=2)
        gmsh.model.geo.synchronize()

        physical = spec["physical_groups"]
        physical_entities = {
            "Bulk": [left_surface, right_surface],
            "Anode": [anode],
            "Cathode": [cathode],
            "Junction": [junction_line],
            "Sidewalls": [bottom_left, bottom_right, top_left, top_right],
        }
        for name, entities in physical_entities.items():
            group = physical[name]
            gmsh.model.addPhysicalGroup(
                group["dimension"], entities, tag=group["tag"], name=name
            )

        transfinite = spec["transfinite"]
        for curve in (bottom_left, bottom_right, top_left, top_right):
            gmsh.model.mesh.setTransfiniteCurve(
                curve,
                transfinite["x_nodes_per_half"],
                "Progression",
                transfinite["horizontal_progression_toward_junction"],
            )
        for curve in (anode, junction_line, cathode):
            gmsh.model.mesh.setTransfiniteCurve(curve, transfinite["y_nodes"])
        gmsh.model.mesh.setTransfiniteSurface(
            left_surface,
            transfinite["surface_arrangement"],
            [1, 2, 5, 4],
        )
        gmsh.model.mesh.setTransfiniteSurface(
            right_surface,
            transfinite["surface_arrangement"],
            [2, 3, 6, 5],
        )
        gmsh.model.mesh.generate(2)
        gmsh.write(str(output_path))
        messages = list(gmsh.logger.get())
    finally:
        try:
            gmsh.logger.stop()
        finally:
            gmsh.finalize()
    return required_version, messages


def _stable_gmsh_log(messages: list[str], output_name: str) -> list[str]:
    stable = []
    for message in messages:
        if message.startswith("Info: Done meshing") and " (Wall" in message:
            stable.append(f"{message.split(' (Wall', 1)[0]} (timing omitted)")
        elif message.startswith("Info: Writing '"):
            stable.append(f"Info: Writing '{output_name}'...")
        elif message.startswith("Info: Done writing '"):
            stable.append(f"Info: Done writing '{output_name}'")
        else:
            stable.append(message)
    return stable


def _stable_devsim_log(log: str) -> list[str]:
    lines = log.splitlines()
    for index, line in enumerate(lines):
        if line.startswith("Physical group name "):
            return [
                "DEVSIM process-global library initialization output omitted.",
                *lines[index:],
            ]
    return lines or ["(none)"]


def probe_devsim_import(path: Path, spec: dict[str, Any]) -> tuple[dict[str, Any], str]:
    """Prove that DEVSIM can import the audited mesh without creating PDEs."""
    audit_mesh(path, spec)
    captured = io.StringIO()
    mesh_name = "pn_junction_2d_symmetry_import_probe_mesh"
    device_name = "pn_junction_2d_symmetry_import_probe"
    created_device = False
    created_mesh = False
    with contextlib.redirect_stdout(captured), contextlib.redirect_stderr(captured):
        import devsim

        info = devsim.get_parameter(name="info")
        required_version = spec["devsim_import_probe"]["required_version"]
        if info["version"] != required_version:
            raise MeshContractError(
                f"DEVSIM {required_version} required; found {info['version']}"
            )
        try:
            devsim.create_gmsh_mesh(mesh=mesh_name, file=str(path))
            created_mesh = True
            probe = spec["devsim_import_probe"]
            region_name = probe["region_name"]
            devsim.add_gmsh_region(
                mesh=mesh_name,
                gmsh_name=probe["region_physical_group"],
                region=region_name,
                material="Silicon",
            )
            for gmsh_name, contact_name in probe["contact_physical_groups"].items():
                devsim.add_gmsh_contact(
                    mesh=mesh_name,
                    gmsh_name=gmsh_name,
                    name=contact_name,
                    region=region_name,
                    material="metal",
                )
            devsim.finalize_mesh(mesh=mesh_name)
            devsim.create_device(mesh=mesh_name, device=device_name)
            created_device = True
            regions = sorted(devsim.get_region_list(device=device_name))
            contacts = sorted(devsim.get_contact_list(device=device_name))
            node_count = len(
                devsim.get_node_model_values(
                    device=device_name, region=region_name, name="x"
                )
            )
            if regions != [region_name]:
                raise MeshContractError(f"DEVSIM region identity mismatch: {regions}")
            expected_contacts = sorted(probe["contact_physical_groups"].values())
            if contacts != expected_contacts:
                raise MeshContractError(
                    f"DEVSIM contact identity mismatch: {contacts}, "
                    f"expected {expected_contacts}"
                )
            if node_count != spec["acceptance"]["node_count"]:
                raise MeshContractError(
                    f"DEVSIM region node count {node_count} does not match "
                    "the MSH contract"
                )
        finally:
            if created_device:
                devsim.delete_device(device=device_name)
            if created_mesh:
                devsim.delete_mesh(mesh=mesh_name)
    return (
        {
            "status": "imported",
            "version": required_version,
            "mesh_format": "MSH 2.2 ASCII",
            "regions": regions,
            "contacts": contacts,
            "region_node_count": node_count,
            "pde_solve_performed": False,
        },
        captured.getvalue(),
    )


def build_run(spec_path: Path, output_dir: Path) -> dict[str, Any]:
    """Generate, audit, import-probe, and package the reproducible mesh seam."""
    spec, spec_sha256 = load_mesh_spec(spec_path)
    output_dir.mkdir(parents=True, exist_ok=True)
    copied_spec_path = output_dir / "mesh-spec.json"
    msh_path = output_dir / "pn-junction-2d-symmetry.msh"
    manifest_path = output_dir / "mesh-manifest.json"
    log_path = output_dir / "mesh-import.log"
    environment_path = output_dir / "environment.json"
    shutil.copyfile(spec_path, copied_spec_path)

    gmsh_version, gmsh_messages = generate_gmsh_mesh(spec, msh_path)
    audit = audit_mesh(msh_path, spec)
    import_probe, devsim_log = probe_devsim_import(msh_path, spec)
    manifest = {
        "$schema": "../../schemas/mesh-manifest.schema.json",
        "schema_version": "mesh-manifest/v0",
        "status": "import-compatible",
        "mesh_spec": {
            "id": spec["id"],
            "schema_version": spec["schema_version"],
            "sha256": spec_sha256,
        },
        "generator": {
            "name": "Gmsh",
            "version": gmsh_version,
            "api": "python",
            "kernel": "built-in-geo",
            "license": "GPL-2.0-or-later",
            "license_exception": "Gmsh linking exception",
            "num_threads": spec["generator"]["num_threads"],
        },
        "mesh_format": {
            "name": "MSH",
            "version": "2.2",
            "encoding": "ascii",
            "floating_point_size_bytes": 8,
        },
        "physical_groups": audit["physical_groups"],
        "metrics": audit["metrics"],
        "devsim_import_probe": import_probe,
        "hashes": {
            "mesh_spec_sha256": spec_sha256,
            "msh_sha256": sha256_bytes(msh_path.read_bytes()),
            "topology_sha256": audit["topology_sha256"],
            "uv_lock_sha256": sha256_bytes((ROOT / "uv.lock").read_bytes()),
        },
        "canonical_command": CANONICAL_COMMAND,
        "limitations": spec["limitations"],
        "warnings": [],
    }
    Draft202012Validator(load_json(MANIFEST_SCHEMA_PATH)).validate(manifest)
    write_json(manifest_path, manifest)

    log_lines = [
        "Gmsh messages:",
        *(
            _stable_gmsh_log(gmsh_messages, msh_path.name)
            if gmsh_messages
            else ["(none)"]
        ),
        "",
        "DEVSIM import output:",
        *_stable_devsim_log(devsim_log),
        "",
        "No semiconductor PDE models, equations, fields, or solves were created.",
    ]
    log_path.write_text("\n".join(log_lines) + "\n", encoding="utf-8")
    environment = {
        "schema_version": "mesh-run-environment/v0",
        "python_version": platform.python_version(),
        "python_implementation": platform.python_implementation(),
        "platform": platform.platform(),
        "gmsh_version": gmsh_version,
        "devsim_version": import_probe["version"],
        "geometry_dependency_group": "geometry",
        "uv_lock_sha256": manifest["hashes"]["uv_lock_sha256"],
        "canonical_command": CANONICAL_COMMAND,
    }
    write_json(environment_path, environment)

    artifact_paths = (
        copied_spec_path,
        msh_path,
        manifest_path,
        log_path,
        environment_path,
    )
    checksum_lines = [
        f"{hashlib.sha256(path.read_bytes()).hexdigest()}  {path.name}"
        for path in artifact_paths
    ]
    (output_dir / "SHA256SUMS").write_text(
        "\n".join(checksum_lines) + "\n", encoding="utf-8"
    )
    return manifest


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="python -m physics_visualisations.gmsh_mesh")
    commands = parser.add_subparsers(dest="command", required=True)
    build = commands.add_parser("build", help="generate and package the 2D mesh seam")
    build.add_argument("--spec", required=True, type=Path)
    build.add_argument("--output-dir", required=True, type=Path)
    audit = commands.add_parser("audit", help="independently audit an MSH 2.2 file")
    audit.add_argument("--spec", required=True, type=Path)
    audit.add_argument("--mesh", required=True, type=Path)
    return parser


def main() -> None:
    args = _parser().parse_args()
    spec, _ = load_mesh_spec(args.spec)
    if args.command == "build":
        manifest = build_run(args.spec, args.output_dir)
        print(
            f"{manifest['status']}: {manifest['metrics']['node_count']} nodes, "
            f"{manifest['metrics']['triangle_count']} triangles"
        )
        return
    if args.command == "audit":
        audit = audit_mesh(args.mesh, spec)
        print(
            f"accepted mesh contract: {audit['metrics']['node_count']} nodes, "
            f"{audit['metrics']['triangle_count']} triangles"
        )
        return
    raise AssertionError(f"unhandled command {args.command}")


if __name__ == "__main__":
    main()
