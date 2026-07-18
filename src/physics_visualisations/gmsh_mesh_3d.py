"""Reproducible Gmsh-to-DEVSIM seam for the 3D symmetry control.

This module owns geometry, topology auditing, and an import probe only.  It
does not create semiconductor models or claim that the mesh is solve-ready.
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
SPEC_SCHEMA_PATH = ROOT / "schemas" / "mesh-3d-symmetry.schema.json"
MANIFEST_SCHEMA_PATH = ROOT / "schemas" / "mesh-manifest-3d.schema.json"
CANONICAL_COMMAND = (
    "uv run --group geometry --frozen python -m "
    "physics_visualisations.gmsh_mesh_3d build "
    "--spec benchmarks/pn-junction-3d-symmetry-mesh-v0.json "
    "--output-dir runs/2026-07-16-pn-junction-3d-mesh-seam"
)


class Mesh3DContractError(RuntimeError):
    """A generated or imported 3D mesh violates the frozen contract."""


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
    nodes: dict[int, tuple[float, float, float]]
    elements: tuple[MeshElement, ...]
    physical_groups: tuple[PhysicalGroup, ...]


def load_mesh_spec(path: Path) -> tuple[dict[str, Any], str]:
    spec = load_json(path)
    Draft202012Validator(load_json(SPEC_SCHEMA_PATH)).validate(spec)
    dimension_tags = [
        (group["dimension"], group["tag"]) for group in spec["physical_groups"].values()
    ]
    if len(set(dimension_tags)) != len(dimension_tags):
        raise Mesh3DContractError(
            "physical-group tags must be unique within a dimension"
        )
    return spec, sha256_json(spec)


def _section(lines: list[str], name: str) -> list[str]:
    try:
        start = lines.index(f"${name}")
        end = lines.index(f"$End{name}", start + 1)
    except ValueError as error:
        raise Mesh3DContractError(f"MSH section {name} is missing") from error
    return lines[start + 1 : end]


def parse_msh22(path: Path) -> ParsedMsh22:
    lines = path.read_text(encoding="utf-8").splitlines()
    mesh_format = _section(lines, "MeshFormat")
    if mesh_format != ["2.2 0 8"]:
        found = " ".join(mesh_format) if mesh_format else "empty"
        raise Mesh3DContractError(
            f"DEVSIM 2.10 compatibility requires ASCII MSH 2.2 (2.2 0 8); found {found}"
        )

    physical_lines = _section(lines, "PhysicalNames")
    try:
        physical_count = int(physical_lines[0])
    except (IndexError, ValueError) as error:
        raise Mesh3DContractError("MSH PhysicalNames count is malformed") from error
    if len(physical_lines) != physical_count + 1:
        raise Mesh3DContractError("MSH PhysicalNames count does not match records")
    groups: list[PhysicalGroup] = []
    for line in physical_lines[1:]:
        values = shlex.split(line)
        if len(values) != 3:
            raise Mesh3DContractError("MSH physical-group record is malformed")
        groups.append(PhysicalGroup(int(values[0]), int(values[1]), values[2]))

    node_lines = _section(lines, "Nodes")
    try:
        node_count = int(node_lines[0])
    except (IndexError, ValueError) as error:
        raise Mesh3DContractError("MSH Nodes count is malformed") from error
    if len(node_lines) != node_count + 1:
        raise Mesh3DContractError("MSH Nodes count does not match records")
    nodes: dict[int, tuple[float, float, float]] = {}
    for line in node_lines[1:]:
        values = line.split()
        if len(values) != 4:
            raise Mesh3DContractError("MSH node record is malformed")
        tag = int(values[0])
        if tag in nodes:
            raise Mesh3DContractError(f"duplicate MSH node tag {tag}")
        nodes[tag] = (float(values[1]), float(values[2]), float(values[3]))

    element_lines = _section(lines, "Elements")
    try:
        element_count = int(element_lines[0])
    except (IndexError, ValueError) as error:
        raise Mesh3DContractError("MSH Elements count is malformed") from error
    if len(element_lines) != element_count + 1:
        raise Mesh3DContractError("MSH Elements count does not match records")
    expected_nodes = {2: 3, 4: 4}
    elements: list[MeshElement] = []
    for line in element_lines[1:]:
        values = [int(value) for value in line.split()]
        if len(values) < 7:
            raise Mesh3DContractError("MSH element record is malformed")
        tag, element_type, tag_count = values[:3]
        if element_type not in expected_nodes:
            raise Mesh3DContractError(f"unsupported MSH element type {element_type}")
        expected_length = 3 + tag_count + expected_nodes[element_type]
        if tag_count < 2 or len(values) != expected_length:
            raise Mesh3DContractError("MSH element tags or connectivity are malformed")
        node_tags = tuple(values[3 + tag_count :])
        if any(node_tag not in nodes for node_tag in node_tags):
            raise Mesh3DContractError("MSH element references an unknown node")
        elements.append(MeshElement(tag, element_type, values[3], values[4], node_tags))
    return ParsedMsh22(nodes, tuple(elements), tuple(groups))


def _signed_six_volume(
    nodes: dict[int, tuple[float, float, float]], tetrahedron: MeshElement
) -> float:
    first, second, third, fourth = (nodes[tag] for tag in tetrahedron.node_tags)
    ab = [second[index] - first[index] for index in range(3)]
    ac = [third[index] - first[index] for index in range(3)]
    ad = [fourth[index] - first[index] for index in range(3)]
    return (
        ab[0] * (ac[1] * ad[2] - ac[2] * ad[1])
        - ab[1] * (ac[0] * ad[2] - ac[2] * ad[0])
        + ab[2] * (ac[0] * ad[1] - ac[1] * ad[0])
    )


def _clustered_coordinates(values: list[float], tolerance: float) -> list[float]:
    clusters: list[list[float]] = []
    for value in sorted(values):
        if not clusters or value - clusters[-1][0] > tolerance:
            clusters.append([value])
        else:
            clusters[-1].append(value)
    return [sum(cluster) / len(cluster) for cluster in clusters]


def _topology_hash(mesh: ParsedMsh22) -> str:
    names = {(group.dimension, group.tag): group.name for group in mesh.physical_groups}
    canonical = []
    for element in mesh.elements:
        dimension = 2 if element.element_type == 2 else 3
        canonical.append(
            {
                "type": element.element_type,
                "physical_group": names[(dimension, element.physical_tag)],
                "coordinates": [mesh.nodes[tag] for tag in element.node_tags],
            }
        )
    canonical.sort(key=repr)
    return sha256_json(
        {
            "physical_groups": sorted(
                (group.dimension, group.tag, group.name)
                for group in mesh.physical_groups
            ),
            "elements": canonical,
        }
    )


def audit_mesh(path: Path, spec: dict[str, Any]) -> dict[str, Any]:
    mesh = parse_msh22(path)
    expected_groups = spec["physical_groups"]
    actual_groups = {group.name: group for group in mesh.physical_groups}
    if set(actual_groups) != set(expected_groups):
        missing = sorted(set(expected_groups) - set(actual_groups))
        unexpected = sorted(set(actual_groups) - set(expected_groups))
        raise Mesh3DContractError(
            "physical-group identity mismatch; "
            f"missing={missing}, unexpected={unexpected}"
        )
    for name, expected in expected_groups.items():
        actual = actual_groups[name]
        if (actual.dimension, actual.tag) != (expected["dimension"], expected["tag"]):
            raise Mesh3DContractError(
                f"physical-group dimension/tag mismatch for {name}"
            )

    triangles = [element for element in mesh.elements if element.element_type == 2]
    tetrahedra = [element for element in mesh.elements if element.element_type == 4]
    declared = {(group.dimension, group.tag) for group in mesh.physical_groups}
    referenced = {
        (2 if element.element_type == 2 else 3, element.physical_tag)
        for element in mesh.elements
    }
    if referenced - declared:
        raise Mesh3DContractError("elements reference undeclared physical-group tags")

    volumes = [_signed_six_volume(mesh.nodes, element) for element in tetrahedra]
    threshold = spec["acceptance"]["minimum_signed_six_volume_m3"]
    if not volumes or min(volumes) <= threshold:
        minimum = min(volumes) if volumes else math.nan
        raise Mesh3DContractError(
            "tetrahedron orientation/Jacobian must be positive; "
            f"minimum signed six-volume={minimum}"
        )

    tolerance = spec["acceptance"]["coordinate_deduplication_tolerance_m"]
    coordinates = list(mesh.nodes.values())
    xs = _clustered_coordinates([value[0] for value in coordinates], tolerance)
    ys = _clustered_coordinates([value[1] for value in coordinates], tolerance)
    zs = _clustered_coordinates([value[2] for value in coordinates], tolerance)
    junction = spec["geometry"]["junction_x_m"]
    junction_index = min(range(len(xs)), key=lambda index: abs(xs[index] - junction))
    if abs(xs[junction_index] - junction) > tolerance:
        raise Mesh3DContractError("the conformal junction x coordinate is missing")
    if junction_index in (0, len(xs) - 1):
        raise Mesh3DContractError("junction is not internal to the x mesh")
    left_spacing = junction - xs[junction_index - 1]
    right_spacing = xs[junction_index + 1] - junction

    acceptance = spec["acceptance"]
    exact_metrics = {
        "node_count": len(mesh.nodes),
        "tetrahedron_count": len(tetrahedra),
        "unique_x_count": len(xs),
        "unique_y_count": len(ys),
        "unique_z_count": len(zs),
    }
    for name, observed in exact_metrics.items():
        if observed != acceptance[name]:
            raise Mesh3DContractError(
                f"{name} mismatch: observed {observed}, expected {acceptance[name]}"
            )

    elements_by_group: dict[str, list[MeshElement]] = {}
    for name, group in actual_groups.items():
        element_type = 2 if group.dimension == 2 else 4
        elements_by_group[name] = [
            element
            for element in mesh.elements
            if element.element_type == element_type
            and element.physical_tag == group.tag
        ]
    expected_counts = {
        "Bulk": acceptance["tetrahedron_count"],
        "Anode": acceptance["anode_triangle_count"],
        "Cathode": acceptance["cathode_triangle_count"],
        "Junction": acceptance["junction_triangle_count"],
        "Sidewalls": acceptance["sidewall_triangle_count"],
    }
    for name, expected_count in expected_counts.items():
        observed = len(elements_by_group[name])
        if observed != expected_count:
            raise Mesh3DContractError(
                f"{name} element count mismatch: observed {observed}, "
                f"expected {expected_count}"
            )

    spacing_expected = acceptance["junction_adjacent_spacing_m"]
    spacing_relative = acceptance["junction_spacing_relative_tolerance"]
    # The fixed junction coordinate makes ASCII-coordinate roundoff appear
    # with opposite signs in the two adjacent intervals. Check their mean
    # against the analytic progression and their antisymmetric component
    # independently, both with the original frozen relative tolerance. This
    # keeps a one-sided mesh mutation visible without double-counting harmless
    # serialization error as two same-direction spacing errors.
    mean_spacing = 0.5 * (left_spacing + right_spacing)
    if not math.isclose(
        mean_spacing,
        spacing_expected,
        rel_tol=spacing_relative,
        abs_tol=tolerance,
    ):
        raise Mesh3DContractError(
            "mean junction spacing mismatch: observed "
            f"{mean_spacing:.17g}, expected {spacing_expected:.17g}"
        )
    spacing_asymmetry = abs(left_spacing - right_spacing) / (
        left_spacing + right_spacing
    )
    if spacing_asymmetry > spacing_relative:
        raise Mesh3DContractError(
            "left/right junction spacing asymmetry exceeds the frozen relative "
            f"tolerance: observed {spacing_asymmetry:.17g}, "
            f"threshold {spacing_relative:.17g}"
        )

    geometry = spec["geometry"]
    expected_bounds = {
        "x": [0.0, geometry["length_m"]],
        "y": [0.0, geometry["width_m"]],
        "z": [0.0, geometry["depth_m"]],
    }
    observed_bounds = {
        "x": [xs[0], xs[-1]],
        "y": [ys[0], ys[-1]],
        "z": [zs[0], zs[-1]],
    }
    for axis in "xyz":
        for observed, expected in zip(
            observed_bounds[axis], expected_bounds[axis], strict=True
        ):
            if not math.isclose(observed, expected, abs_tol=tolerance):
                raise Mesh3DContractError(
                    f"mesh {axis} bound mismatch: observed {observed}, "
                    f"expected {expected}"
                )

    group_manifest = {
        name: {
            "dimension": expected_groups[name]["dimension"],
            "tag": expected_groups[name]["tag"],
            "entity_tags": sorted({element.entity_tag for element in members}),
            "element_count": len(members),
            "meaning": expected_groups[name]["meaning"],
        }
        for name, members in elements_by_group.items()
    }
    return {
        "mesh": mesh,
        "physical_groups": group_manifest,
        "metrics": {
            "node_count": len(mesh.nodes),
            "triangle_count": len(triangles),
            "tetrahedron_count": len(tetrahedra),
            "unique_x_count": len(xs),
            "unique_y_count": len(ys),
            "unique_z_count": len(zs),
            "bounding_box_m": observed_bounds,
            "junction_left_spacing_m": left_spacing,
            "junction_right_spacing_m": right_spacing,
            "junction_mean_spacing_m": mean_spacing,
            "junction_spacing_asymmetry_relative": spacing_asymmetry,
            "minimum_signed_six_volume_m3": min(volumes),
            "maximum_signed_six_volume_m3": max(volumes),
        },
        "topology_sha256": _topology_hash(mesh),
    }


def _axis_and_endpoints(gmsh: Any, curve_tag: int) -> tuple[int, list[list[float]]]:
    boundary = gmsh.model.getBoundary([(1, curve_tag)], oriented=True, recursive=False)
    if len(boundary) != 2:
        raise Mesh3DContractError(f"curve {curve_tag} does not have two endpoints")
    endpoints = [
        gmsh.model.getValue(0, abs(point_tag), []) for _, point_tag in boundary
    ]
    delta = [endpoints[1][index] - endpoints[0][index] for index in range(3)]
    axis = max(range(3), key=lambda index: abs(delta[index]))
    other = [abs(value) for index, value in enumerate(delta) if index != axis]
    if max(other) > 1e-17:
        raise Mesh3DContractError(f"curve {curve_tag} is not axis-aligned")
    return axis, endpoints


def generate_gmsh_mesh(
    spec: dict[str, Any], output_path: Path
) -> tuple[str, list[str]]:
    import gmsh

    required_version = spec["generator"]["required_version"]
    if gmsh.__version__ != required_version:
        raise Mesh3DContractError(
            f"Gmsh {required_version} required; found {gmsh.__version__}"
        )
    output_path.parent.mkdir(parents=True, exist_ok=True)
    gmsh.initialize(["physics-vis-gmsh-3d"], readConfigFiles=False)
    messages: list[str] = []
    try:
        gmsh.logger.start()
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("General.NumThreads", 1)
        gmsh.option.setNumber("Mesh.MaxNumThreads1D", 1)
        gmsh.option.setNumber("Mesh.MaxNumThreads2D", 1)
        gmsh.option.setNumber("Mesh.MaxNumThreads3D", 1)
        gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
        gmsh.option.setNumber("Mesh.Binary", 0)
        gmsh.option.setNumber("Mesh.SaveAll", 0)
        gmsh.option.setNumber("Mesh.ElementOrder", 1)
        gmsh.option.setNumber("Mesh.RandomFactor", 0)

        gmsh.model.add(spec["id"])
        geometry = spec["geometry"]
        junction = geometry["junction_x_m"]
        left = gmsh.model.occ.addBox(
            0.0, 0.0, 0.0, junction, geometry["width_m"], geometry["depth_m"]
        )
        right = gmsh.model.occ.addBox(
            junction,
            0.0,
            0.0,
            geometry["length_m"] - junction,
            geometry["width_m"],
            geometry["depth_m"],
        )
        gmsh.model.occ.fragment([(3, left)], [(3, right)])
        gmsh.model.occ.synchronize()

        volumes = [tag for _, tag in gmsh.model.getEntities(3)]
        anode: list[int] = []
        cathode: list[int] = []
        junction_faces: list[int] = []
        sidewalls: list[int] = []
        for _, tag in gmsh.model.getEntities(2):
            centre = gmsh.model.occ.getCenterOfMass(2, tag)
            if math.isclose(centre[0], 0.0, abs_tol=1e-15):
                anode.append(tag)
            elif math.isclose(centre[0], geometry["length_m"], abs_tol=1e-15):
                cathode.append(tag)
            elif math.isclose(centre[0], junction, abs_tol=1e-15):
                junction_faces.append(tag)
            else:
                sidewalls.append(tag)
        entity_groups = {
            "Bulk": volumes,
            "Anode": anode,
            "Cathode": cathode,
            "Junction": junction_faces,
            "Sidewalls": sidewalls,
        }
        if {name: len(tags) for name, tags in entity_groups.items()} != {
            "Bulk": 2,
            "Anode": 1,
            "Cathode": 1,
            "Junction": 1,
            "Sidewalls": 8,
        }:
            raise Mesh3DContractError(
                "OpenCASCADE entity classification did not preserve the two-volume box"
            )

        transfinite = spec["transfinite"]
        ratio = transfinite["horizontal_progression_toward_junction"]
        for _, curve_tag in gmsh.model.getEntities(1):
            axis, endpoints = _axis_and_endpoints(gmsh, curve_tag)
            if axis == 0:
                midpoint = 0.5 * (endpoints[0][0] + endpoints[1][0])
                progression = ratio if midpoint < junction else 1.0 / ratio
                gmsh.model.mesh.setTransfiniteCurve(
                    curve_tag,
                    transfinite["x_nodes_per_half"],
                    "Progression",
                    progression,
                )
            else:
                key = "y_nodes" if axis == 1 else "z_nodes"
                gmsh.model.mesh.setTransfiniteCurve(curve_tag, transfinite[key])
        for _, surface_tag in gmsh.model.getEntities(2):
            gmsh.model.mesh.setTransfiniteSurface(
                surface_tag, transfinite["surface_arrangement"]
            )
        for volume_tag in volumes:
            gmsh.model.mesh.setTransfiniteVolume(volume_tag)

        for name, entity_tags in entity_groups.items():
            group = spec["physical_groups"][name]
            gmsh.model.addPhysicalGroup(
                group["dimension"], entity_tags, tag=group["tag"], name=name
            )
        gmsh.model.mesh.generate(3)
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
        if (
            message.startswith(("Info: Done meshing", "Info: Done optimizing"))
            and " (Wall" in message
        ):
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
    audit_mesh(path, spec)
    captured = io.StringIO()
    mesh_name = "pn_junction_3d_symmetry_import_probe_mesh"
    device_name = "pn_junction_3d_symmetry_import_probe"
    created_mesh = False
    created_device = False
    with contextlib.redirect_stdout(captured), contextlib.redirect_stderr(captured):
        import devsim

        required_version = spec["devsim_import_probe"]["required_version"]
        actual_version = devsim.get_parameter(name="info")["version"]
        if actual_version != required_version:
            raise Mesh3DContractError(
                f"DEVSIM {required_version} required; found {actual_version}"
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
                raise Mesh3DContractError(f"DEVSIM region identity mismatch: {regions}")
            expected_contacts = sorted(probe["contact_physical_groups"].values())
            if contacts != expected_contacts:
                raise Mesh3DContractError(
                    f"DEVSIM contact identity mismatch: {contacts}, "
                    f"expected {expected_contacts}"
                )
            if node_count != spec["acceptance"]["node_count"]:
                raise Mesh3DContractError(
                    f"DEVSIM region node count {node_count} does not match MSH contract"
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
    spec, spec_sha256 = load_mesh_spec(spec_path)
    output_dir.mkdir(parents=True, exist_ok=True)
    copied_spec_path = output_dir / "mesh-spec.json"
    mesh_path = output_dir / "pn-junction-3d-symmetry.msh"
    manifest_path = output_dir / "mesh-manifest.json"
    log_path = output_dir / "mesh-import.log"
    environment_path = output_dir / "environment.json"
    readme_path = output_dir / "README.md"
    shutil.copyfile(spec_path, copied_spec_path)

    gmsh_version, gmsh_messages = generate_gmsh_mesh(spec, mesh_path)
    audit = audit_mesh(mesh_path, spec)
    import_probe, devsim_log = probe_devsim_import(mesh_path, spec)
    manifest = {
        "$schema": "../../schemas/mesh-manifest-3d.schema.json",
        "schema_version": "mesh-manifest-3d/v0",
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
            "kernel": "OpenCASCADE",
            "license": "GPL-2.0-or-later",
            "license_exception": "Gmsh linking exception",
            "num_threads": 1,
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
            "msh_sha256": sha256_bytes(mesh_path.read_bytes()),
            "topology_sha256": audit["topology_sha256"],
            "uv_lock_sha256": sha256_bytes((ROOT / "uv.lock").read_bytes()),
        },
        "canonical_command": CANONICAL_COMMAND,
        "limitations": spec["limitations"],
        "warnings": [],
    }
    Draft202012Validator(load_json(MANIFEST_SCHEMA_PATH)).validate(manifest)
    write_json(manifest_path, manifest)
    log_path.write_text(
        "\n".join(
            [
                "Gmsh messages:",
                *(_stable_gmsh_log(gmsh_messages, mesh_path.name) or ["(none)"]),
                "",
                "DEVSIM import output:",
                *_stable_devsim_log(devsim_log),
                "",
                "No semiconductor PDE models, equations, fields, or solves "
                "were created.",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    write_json(
        environment_path,
        {
            "schema_version": "mesh-3d-run-environment/v0",
            "python_version": platform.python_version(),
            "python_implementation": platform.python_implementation(),
            "platform": platform.platform(),
            "gmsh_version": gmsh_version,
            "devsim_version": import_probe["version"],
            "geometry_dependency_group": "geometry",
            "uv_lock_sha256": manifest["hashes"]["uv_lock_sha256"],
            "canonical_command": CANONICAL_COMMAND,
        },
    )
    readme_path.write_text(
        "# 3D Gmsh-to-DEVSIM mesh seam\n\n"
        "Question: can the pinned Gmsh API produce a deterministic, conformal "
        "tetrahedral full-face-contact geometry whose physical groups survive "
        "the DEVSIM 2.10 MSH 2.2 import boundary?\n\n"
        "Result: yes for topology and import only. The audited mesh contains "
        "3,225 nodes and 12,288 positively oriented tetrahedra. `Bulk`, "
        "`Anode`, `Cathode`, `Junction`, and `Sidewalls` retain their frozen "
        "identities, and DEVSIM imports one region and both contacts. No PDE "
        "model or solve was created, so this run is not 3D semiconductor "
        "validation.\n\n"
        f"Reproduce with `{CANONICAL_COMMAND}`.\n",
        encoding="utf-8",
    )
    artifacts = (
        copied_spec_path,
        mesh_path,
        manifest_path,
        log_path,
        environment_path,
        readme_path,
    )
    (output_dir / "SHA256SUMS").write_text(
        "\n".join(
            f"{hashlib.sha256(path.read_bytes()).hexdigest()}  {path.name}"
            for path in artifacts
        )
        + "\n",
        encoding="utf-8",
    )
    return manifest


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="python -m physics_visualisations.gmsh_mesh_3d"
    )
    commands = parser.add_subparsers(dest="command", required=True)
    build = commands.add_parser("build", help="generate and package the 3D mesh seam")
    build.add_argument("--spec", required=True, type=Path)
    build.add_argument("--output-dir", required=True, type=Path)
    audit = commands.add_parser(
        "audit", help="independently audit an MSH 2.2 tetrahedral mesh"
    )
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
            f"{manifest['metrics']['tetrahedron_count']} tetrahedra"
        )
        return
    if args.command == "audit":
        audit = audit_mesh(args.mesh, spec)
        print(
            f"accepted mesh contract: {audit['metrics']['node_count']} nodes, "
            f"{audit['metrics']['tetrahedron_count']} tetrahedra"
        )
        return
    raise AssertionError(f"unhandled command {args.command}")


if __name__ == "__main__":
    main()
