"""No-field, no-solve Gmsh/MFEM mesh discriminator for straight conductor v1."""

from __future__ import annotations

import argparse
import json
import math
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator
from jsonschema.exceptions import ValidationError

from .gmsh_mesh_3d import MeshElement, ParsedMsh22, parse_msh22
from .io import load_json, sha256_bytes, sha256_json, write_json

ROOT = Path(__file__).resolve().parents[2]
CONTRACT_PATH = ROOT / "benchmarks" / "mfem-straight-conductor-v1-mesh-d0.json"
CONTRACT_SCHEMA_PATH = (
    ROOT / "schemas" / "mfem-straight-conductor-v1-mesh-d0.schema.json"
)
PROBE_SCHEMA_PATH = (
    ROOT / "schemas" / "mfem-straight-conductor-v1-mesh-api-probe.schema.json"
)
REPORT_SCHEMA_PATH = (
    ROOT / "schemas" / "mfem-straight-conductor-v1-mesh-d0-report.schema.json"
)
VALIDATION_SCHEMA_PATH = (
    ROOT / "schemas" / "mfem-straight-conductor-v1-mesh-d0-validation.schema.json"
)
DEFAULT_OUTPUT_DIR = ROOT / "runs" / "2026-07-16-mfem-straight-conductor-v1-mesh-d0"
SOURCE_PATH = Path(__file__).resolve()
PROBE_SOURCE_PATH = ROOT / "magnetics" / "straight_conductor_v1_mesh_api_probe.cpp"
PROBE_DOCKERFILE_PATH = (
    ROOT / "magnetics" / "Dockerfile.mfem-straight-v1-mesh-api-probe"
)
REPORT_SCHEMA_URI = (
    "https://physics-visualisations.local/schemas/"
    "mfem-straight-conductor-v1-mesh-d0-report.schema.json"
)
VALIDATION_SCHEMA_URI = (
    "https://physics-visualisations.local/schemas/"
    "mfem-straight-conductor-v1-mesh-d0-validation.schema.json"
)
CANONICAL_COMMAND = (
    "uv run --group geometry --frozen python -m "
    "physics_visualisations.mfem_straight_conductor_mesh_d0 generate "
    "--benchmark benchmarks/mfem-straight-conductor-v1-mesh-d0.json "
    "--output-dir runs/2026-07-16-mfem-straight-conductor-v1-mesh-d0"
)

FaceKey = tuple[int, int, int]
Vec3 = tuple[float, float, float]
TETRAHEDRON_FACES = ((1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1))
TETRAHEDRON_EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))


class MeshD0Error(RuntimeError):
    """The mesh-only discriminator contract or evidence is invalid."""


def _sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def _schema_validate(value: dict[str, Any], path: Path, label: str) -> None:
    try:
        Draft202012Validator(load_json(path)).validate(value)
    except ValidationError as error:
        location = "/".join(str(part) for part in error.absolute_path)
        raise MeshD0Error(
            f"{label} schema violation at {location or '<root>'}: {error.message}"
        ) from error


def _repository_path(relative: str) -> Path:
    candidate = Path(relative)
    if candidate.is_absolute() or ".." in candidate.parts:
        raise MeshD0Error(f"path is not repository-relative: {relative}")
    resolved = (ROOT / candidate).resolve()
    if not resolved.is_relative_to(ROOT.resolve()):
        raise MeshD0Error(f"path escapes repository: {relative}")
    return resolved


def _verify_reference(reference: dict[str, Any], label: str) -> Path:
    path = _repository_path(reference["path"])
    if not path.is_file():
        raise MeshD0Error(f"{label} is missing: {path}")
    if path.stat().st_size != reference["byte_length"]:
        raise MeshD0Error(f"{label} byte length changed")
    if _sha256_file(path) != reference["sha256"]:
        raise MeshD0Error(f"{label} SHA-256 changed")
    if (
        "semantic_sha256" in reference
        and sha256_json(load_json(path)) != reference["semantic_sha256"]
    ):
        raise MeshD0Error(f"{label} semantic SHA-256 changed")
    return path


def load_contract(path: Path = CONTRACT_PATH) -> dict[str, Any]:
    contract = load_json(path)
    _schema_validate(contract, CONTRACT_SCHEMA_PATH, "mesh D0 contract")
    inherited = contract["immutable_v1"]
    for key, label in (
        ("benchmark", "immutable straight v1 benchmark"),
        ("observer_source", "immutable straight v1 observer source"),
        ("observer_dockerfile", "immutable straight v1 observer Dockerfile"),
        ("observer_run_readme", "immutable straight v1 observer README"),
        ("observer_run_checksums", "immutable straight v1 observer checksums"),
        ("observer_build_report", "immutable straight v1 observer build report"),
    ):
        _verify_reference(inherited[key], label)
    execution = contract["execution"]
    _verify_reference(execution["generator_source"], "mesh D0 generator source")
    probe = execution["mfem_probe"]
    _verify_reference(probe["source"], "MFEM mesh API probe source")
    _verify_reference(probe["dockerfile"], "MFEM mesh API probe Dockerfile")
    source = PROBE_SOURCE_PATH.read_text(encoding="utf-8")
    required = (
        "CreatePeriodicVertexMapping",
        "Mesh::MakePeriodic",
        "RemoveInternalBoundaries",
        r"\"finite_element_form\":false",
        r"\"field\":false",
        r"\"solve\":false",
    )
    if any(fragment not in source for fragment in required):
        raise MeshD0Error("MFEM probe no longer contains the declared API path")
    forbidden = (
        "BilinearForm",
        "MixedBilinearForm",
        "LinearForm",
        "FiniteElementSpace",
        "GridFunction",
        "TeslaSolver",
    )
    if any(fragment in source for fragment in forbidden):
        raise MeshD0Error("MFEM mesh-only probe contains a field/form token")
    if contract["claim_level"] != "conformal-mesh-api-only-no-field-no-solve":
        raise MeshD0Error("mesh D0 claim level changed")
    if len(contract["configurations"]) != 1:
        raise MeshD0Error("mesh D0 must contain exactly one coarse configuration")
    if contract["successor_policy"]["tesla_execution_permitted"]:
        raise MeshD0Error("mesh D0 must not permit Tesla execution")
    return contract


def preflight(path: Path = CONTRACT_PATH) -> dict[str, Any]:
    contract = load_contract(path)
    for schema_path in (
        CONTRACT_SCHEMA_PATH,
        PROBE_SCHEMA_PATH,
        REPORT_SCHEMA_PATH,
        VALIDATION_SCHEMA_PATH,
    ):
        Draft202012Validator.check_schema(load_json(schema_path))
    import gmsh

    if gmsh.__version__ != contract["dependencies"]["gmsh"]["version"]:
        raise MeshD0Error("Gmsh version mismatch")
    return {
        "status": "ready-for-one-coarse-mesh-api-discriminator",
        "benchmark_id": contract["id"],
        "benchmark_semantic_sha256": sha256_json(contract),
        "gmsh_version": gmsh.__version__,
        "immutable_v1_reopened": True,
        "configuration_count": 1,
        "field_created": False,
        "finite_element_form_created": False,
        "solve_performed": False,
        "tesla_execution_permitted": False,
    }


def _add_rectangle(
    occ: Any, x_min: float, x_max: float, z_min: float, z_max: float
) -> int:
    points = [
        occ.addPoint(x_min, 0.0, z_min),
        occ.addPoint(x_max, 0.0, z_min),
        occ.addPoint(x_max, 0.0, z_max),
        occ.addPoint(x_min, 0.0, z_max),
    ]
    lines = [occ.addLine(points[index], points[(index + 1) % 4]) for index in range(4)]
    return occ.addPlaneSurface([occ.addWire(lines)])


def _classify_end_faces(
    gmsh: Any, half_length: float
) -> tuple[list[int], list[int], list[int]]:
    occ = gmsh.model.occ
    boundary = {
        tag
        for dimension, tag in gmsh.model.getBoundary(
            gmsh.model.getEntities(3),
            oriented=False,
            recursive=False,
            combined=True,
        )
        if dimension == 2
    }
    lower: list[int] = []
    upper: list[int] = []
    transverse: list[int] = []
    for tag in sorted(boundary):
        bounds = occ.getBoundingBox(2, tag)
        if math.isclose(bounds[2], -half_length, abs_tol=1e-6) and math.isclose(
            bounds[5], -half_length, abs_tol=1e-6
        ):
            lower.append(tag)
        elif math.isclose(bounds[2], half_length, abs_tol=1e-6) and math.isclose(
            bounds[5], half_length, abs_tol=1e-6
        ):
            upper.append(tag)
        else:
            transverse.append(tag)
    if (len(lower), len(upper), len(transverse)) != (4, 4, 4):
        raise MeshD0Error(
            "outer-boundary entity inventory changed: "
            f"lower={lower}, upper={upper}, transverse={transverse}"
        )
    lower.sort(key=lambda tag: occ.getMass(2, tag))
    upper.sort(key=lambda tag: occ.getMass(2, tag))
    for first, second in zip(lower, upper, strict=True):
        if not math.isclose(
            occ.getMass(2, first), occ.getMass(2, second), rel_tol=1e-13
        ):
            raise MeshD0Error("z-min/z-max surface areas do not pair")
    return lower, upper, transverse


def _generate_gmsh_mesh(
    contract: dict[str, Any], raw_path: Path
) -> tuple[list[str], dict[str, Any]]:
    import gmsh

    configuration = contract["configurations"][0]
    geometry = contract["geometry"]
    half_width = configuration["outer_half_width_m"]
    length = geometry["periodic_length_m"]
    half_length = 0.5 * length
    radii = geometry["radial_interfaces_m"]
    gmsh.initialize([])
    gmsh.logger.start()
    metadata: dict[str, Any] = {}
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add(contract["id"])
        occ = gmsh.model.occ
        box = occ.addBox(
            -half_width,
            -half_width,
            -half_length,
            2.0 * half_width,
            2.0 * half_width,
            length,
        )
        cylinders = [
            occ.addCylinder(0.0, 0.0, -half_length, 0.0, 0.0, length, radius)
            for radius in radii
        ]
        radial_output, _ = occ.fragment(
            [(3, box)],
            [(3, tag) for tag in cylinders],
            removeObject=True,
            removeTool=True,
        )
        occ.synchronize()
        radial_volumes = [item for item in radial_output if item[0] == 3]
        if len(radial_volumes) != 4:
            raise MeshD0Error("nested radial fragment did not produce four volumes")
        mass_order = sorted(
            radial_volumes, key=lambda item: occ.getMass(item[0], item[1])
        )
        base_attribute = {
            mass_order[0][1]: 2,
            mass_order[1][1]: 1,
            mass_order[2][1]: 3,
            mass_order[3][1]: 1,
        }

        observation_tools: list[tuple[int, int]] = []
        for disk in contract["observations"]["current_disks"]:
            observation_tools.append(
                (
                    2,
                    occ.addDisk(
                        0.0,
                        0.0,
                        disk["z_m"],
                        disk["radius_m"],
                        disk["radius_m"],
                    ),
                )
            )
        for patch in contract["observations"]["b_flux_patches"]:
            observation_tools.append(
                (
                    2,
                    _add_rectangle(
                        occ,
                        patch["x_interval_m"][0],
                        patch["x_interval_m"][1],
                        patch["z_interval_m"][0],
                        patch["z_interval_m"][1],
                    ),
                )
            )
        _, fragment_map = occ.fragment(
            radial_volumes,
            observation_tools,
            removeObject=True,
            removeTool=True,
        )
        occ.synchronize()
        descendants: dict[int, int] = {}
        for index, (_, original_tag) in enumerate(radial_volumes):
            attribute = base_attribute[original_tag]
            for dimension, tag in fragment_map[index]:
                if dimension != 3:
                    continue
                prior = descendants.setdefault(tag, attribute)
                if prior != attribute:
                    raise MeshD0Error("fragment volume received conflicting attributes")
        model_volumes = {tag for _, tag in gmsh.model.getEntities(3)}
        if set(descendants) != model_volumes:
            raise MeshD0Error("fragment volume attribution is incomplete")
        volume_groups = contract["physical_groups"]["volumes"]
        for name, definition in volume_groups.items():
            attribute = definition["tag"]
            members = sorted(
                tag
                for tag, member_attribute in descendants.items()
                if member_attribute == attribute
            )
            gmsh.model.addPhysicalGroup(3, members, attribute)
            gmsh.model.setPhysicalName(3, attribute, name)

        lower, upper, transverse = _classify_end_faces(gmsh, half_length)
        surface_groups = contract["physical_groups"]["boundaries"]
        outer = surface_groups["OuterBoundary"]
        axial = surface_groups["AxialPeriodic"]
        gmsh.model.addPhysicalGroup(2, transverse, outer["tag"])
        gmsh.model.setPhysicalName(2, outer["tag"], "OuterBoundary")
        gmsh.model.addPhysicalGroup(2, lower + upper, axial["tag"])
        gmsh.model.setPhysicalName(2, axial["tag"], "AxialPeriodic")
        affine = [
            1.0,
            0.0,
            0.0,
            0.0,
            0.0,
            1.0,
            0.0,
            0.0,
            0.0,
            0.0,
            1.0,
            length,
            0.0,
            0.0,
            0.0,
            1.0,
        ]
        for upper_tag, lower_tag in zip(upper, lower, strict=True):
            gmsh.model.mesh.setPeriodic(2, [upper_tag], [lower_tag], affine)

        all_points = gmsh.model.getEntities(0)
        gmsh.model.mesh.setSize(all_points, configuration["air_mesh_size_m"])
        for dimension, tag in all_points:
            x, y, _ = gmsh.model.getValue(dimension, tag, [])
            if math.hypot(x, y) <= radii[-1] + 1e-8:
                gmsh.model.mesh.setSize(
                    [(dimension, tag)], configuration["source_mesh_size_m"]
                )
        observation_surfaces = {
            (dimension, tag)
            for entries in fragment_map[len(radial_volumes) :]
            for dimension, tag in entries
            if dimension == 2
        }
        for surface in observation_surfaces:
            points = [
                item
                for item in gmsh.model.getBoundary(
                    [surface], oriented=False, recursive=True
                )
                if item[0] == 0
            ]
            gmsh.model.mesh.setSize(points, configuration["observation_mesh_size_m"])

        options = contract["gmsh_options"]
        for name, value in options.items():
            gmsh.option.setNumber(name, value)
        gmsh.model.mesh.generate(3)
        periodic_pairs: list[dict[str, Any]] = []
        for upper_tag, lower_tag in zip(upper, lower, strict=True):
            master, nodes, master_nodes, returned_affine = (
                gmsh.model.mesh.getPeriodicNodes(2, upper_tag, True)
            )
            if master != lower_tag or len(nodes) != len(master_nodes):
                raise MeshD0Error("Gmsh periodic entity/node pairing changed")
            periodic_pairs.append(
                {
                    "upper_entity": upper_tag,
                    "lower_entity": lower_tag,
                    "node_pair_count": len(nodes),
                    "affine": list(returned_affine),
                }
            )
        raw_path.parent.mkdir(parents=True, exist_ok=True)
        gmsh.write(str(raw_path))
        metadata = {
            "radial_fragment_volume_count": len(radial_volumes),
            "final_volume_count": len(model_volumes),
            "observation_entity_count": len(observation_surfaces),
            "outer_transverse_entity_count": len(transverse),
            "axial_entity_count": len(lower) + len(upper),
            "periodic_pairs": periodic_pairs,
        }
        messages = list(gmsh.logger.get())
    except Exception as error:
        messages = list(gmsh.logger.get())
        raise MeshD0Error(f"Gmsh mesh construction failed: {error}") from error
    finally:
        gmsh.logger.stop()
        gmsh.finalize()
    violations = [
        message for message in messages if "Warning" in message or "Error" in message
    ]
    if violations:
        raise MeshD0Error(f"Gmsh emitted warning/error: {violations[0]}")
    return messages, metadata


def strip_periodic_section(raw_path: Path, destination: Path) -> dict[str, Any]:
    """Remove only MSH `$Periodic` metadata after node matching.

    MFEM's Gmsh reader otherwise performs the identification during load. The D0
    seam deliberately leaves the matched endpoint vertices distinct so that the
    pinned CreatePeriodicVertexMapping/MakePeriodic APIs are actually exercised.
    """

    lines = raw_path.read_bytes().splitlines(keepends=True)
    output: list[bytes] = []
    skipping = False
    section_count = 0
    removed_bytes = 0
    for line in lines:
        marker = line.rstrip(b"\r\n")
        if marker == b"$Periodic":
            if skipping:
                raise MeshD0Error("nested MSH Periodic section")
            skipping = True
            section_count += 1
            removed_bytes += len(line)
            continue
        if skipping:
            removed_bytes += len(line)
            if marker == b"$EndPeriodic":
                skipping = False
            continue
        output.append(line)
    if skipping or section_count != 1:
        raise MeshD0Error(
            f"expected one complete MSH Periodic section; found {section_count}"
        )
    destination.write_bytes(b"".join(output))
    raw_without_periodic = b"".join(output)
    if b"$Periodic" in raw_without_periodic or b"$EndPeriodic" in raw_without_periodic:
        raise MeshD0Error("periodic metadata stripping was incomplete")
    return {
        "operation": "remove-only-MSH-Periodic-section",
        "section_count": section_count,
        "removed_byte_count": removed_bytes,
        "node_or_element_record_changed": False,
    }


def _sub(first: Vec3, second: Vec3) -> Vec3:
    return tuple(a - b for a, b in zip(first, second, strict=True))  # type: ignore[return-value]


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


def _six_volume(points: list[Vec3]) -> float:
    return _dot(
        _sub(points[1], points[0]),
        _cross(_sub(points[2], points[0]), _sub(points[3], points[0])),
    )


def _face_inventory(
    tetrahedra: list[MeshElement],
) -> dict[FaceKey, list[int]]:
    faces: dict[FaceKey, list[int]] = defaultdict(list)
    for element_index, element in enumerate(tetrahedra):
        for local in TETRAHEDRON_FACES:
            face = tuple(sorted(element.node_tags[index] for index in local))
            faces[face].append(element_index)
    return dict(faces)


def _point_on_observation(point: Vec3, observation: dict[str, Any]) -> bool:
    tolerance = 1e-12
    if observation["kind"] == "disk":
        return (
            abs(point[2] - observation["z_m"]) <= tolerance
            and point[0] ** 2 + point[1] ** 2
            <= observation["radius_m"] ** 2 + tolerance
        )
    return (
        abs(point[1]) <= tolerance
        and observation["x_interval_m"][0] - tolerance
        <= point[0]
        <= observation["x_interval_m"][1] + tolerance
        and observation["z_interval_m"][0] - tolerance
        <= point[2]
        <= observation["z_interval_m"][1] + tolerance
    )


def _audit_observation(
    mesh: ParsedMsh22,
    tetrahedra: list[MeshElement],
    faces: dict[FaceKey, list[int]],
    boundary_faces: set[FaceKey],
    observation: dict[str, Any],
) -> dict[str, Any]:
    selected = [
        (face, owners)
        for face, owners in faces.items()
        if all(_point_on_observation(mesh.nodes[node], observation) for node in face)
    ]
    area = 0.0
    maximum_orientation_defect = 0.0
    two_owner_mismatch = 0
    same_attribute_mismatch = 0
    boundary_face_count = 0
    attributes: set[int] = set()
    normal_axis = 2 if observation["kind"] == "disk" else 1
    for face, owners in selected:
        points = [mesh.nodes[node] for node in face]
        normal = _cross(_sub(points[1], points[0]), _sub(points[2], points[0]))
        normal_norm = _norm(normal)
        if normal_norm == 0.0:
            raise MeshD0Error(f"{observation['id']} contains zero-area face")
        area += 0.5 * normal_norm
        maximum_orientation_defect = max(
            maximum_orientation_defect,
            1.0 - abs(normal[normal_axis]) / normal_norm,
        )
        if len(owners) != 2:
            two_owner_mismatch += 1
        owner_attributes = [tetrahedra[index].physical_tag for index in owners]
        attributes.update(owner_attributes)
        if len(set(owner_attributes)) != 1:
            same_attribute_mismatch += 1
        if face in boundary_faces:
            boundary_face_count += 1
    if observation["kind"] == "disk":
        analytic_area = math.pi * observation["radius_m"] ** 2
    else:
        analytic_area = (
            observation["x_interval_m"][1] - observation["x_interval_m"][0]
        ) * (observation["z_interval_m"][1] - observation["z_interval_m"][0])
    relative_area_error = abs(area - analytic_area) / analytic_area
    return {
        "id": observation["id"],
        "kind": observation["kind"],
        "face_count": len(selected),
        "unique_face_count": len({face for face, _ in selected}),
        "two_owner_mismatch_count": two_owner_mismatch,
        "same_attribute_owner_mismatch_count": same_attribute_mismatch,
        "owner_attributes": sorted(attributes),
        "expected_owner_attributes": observation["expected_owner_attributes"],
        "boundary_face_count": boundary_face_count,
        "area_m2": area,
        "analytic_area_m2": analytic_area,
        "relative_area_error": relative_area_error,
        "maximum_orientation_defect": maximum_orientation_defect,
    }


def audit_mesh(path: Path, contract: dict[str, Any]) -> dict[str, Any]:
    mesh = parse_msh22(path)
    groups = {
        (group.dimension, group.tag): group.name for group in mesh.physical_groups
    }
    expected_groups = {
        (definition["dimension"], definition["tag"]): name
        for category in contract["physical_groups"].values()
        for name, definition in category.items()
    }
    if groups != expected_groups:
        raise MeshD0Error(
            f"physical group mismatch: observed={groups}, expected={expected_groups}"
        )
    tetrahedra = [element for element in mesh.elements if element.element_type == 4]
    triangles = [element for element in mesh.elements if element.element_type == 2]
    if not tetrahedra:
        raise MeshD0Error("mesh contains no tetrahedra")
    if any(element.physical_tag not in {1, 2, 3} for element in tetrahedra):
        raise MeshD0Error("tetrahedron has no exact material owner attribute")
    signed_six_volumes: list[float] = []
    qualities: list[float] = []
    material_volumes: dict[int, float] = {1: 0.0, 2: 0.0, 3: 0.0}
    for tetrahedron in tetrahedra:
        points = [mesh.nodes[node] for node in tetrahedron.node_tags]
        signed_six = _six_volume(points)
        signed_six_volumes.append(signed_six)
        material_volumes[tetrahedron.physical_tag] += signed_six / 6.0
        edge_square_sum = sum(
            _dot(
                _sub(points[first], points[second]),
                _sub(points[first], points[second]),
            )
            for first, second in TETRAHEDRON_EDGES
        )
        quality = 12.0 * (3.0 * signed_six / 6.0) ** (2.0 / 3.0)
        qualities.append(quality / edge_square_sum)
    faces = _face_inventory(tetrahedra)
    nonmanifold_face_count = sum(len(owners) not in {1, 2} for owners in faces.values())
    boundary_faces = {tuple(sorted(element.node_tags)) for element in triangles}
    topology_boundary_faces = {
        face for face, owners in faces.items() if len(owners) == 1
    }
    missing_boundary_exports = topology_boundary_faces - boundary_faces
    unexpected_boundary_exports = boundary_faces - topology_boundary_faces

    geometry = contract["geometry"]
    length = geometry["periodic_length_m"]
    half_length = 0.5 * length
    lower = {
        (round(point[0], 12), round(point[1], 12)): point
        for point in mesh.nodes.values()
        if abs(point[2] + half_length) <= 1e-12
    }
    upper = {
        (round(point[0], 12), round(point[1], 12)): point
        for point in mesh.nodes.values()
        if abs(point[2] - half_length) <= 1e-12
    }
    matched_keys = set(lower) & set(upper)
    translation_residual = max(
        (
            max(
                abs(upper[key][0] - lower[key][0]),
                abs(upper[key][1] - lower[key][1]),
                abs(upper[key][2] - lower[key][2] - length),
            )
            for key in matched_keys
        ),
        default=math.inf,
    )

    observations = [
        {**value, "kind": "disk"} for value in contract["observations"]["current_disks"]
    ] + [
        {**value, "kind": "rectangle"}
        for value in contract["observations"]["b_flux_patches"]
    ]
    observation_audits = [
        _audit_observation(mesh, tetrahedra, faces, boundary_faces, observation)
        for observation in observations
    ]
    expected_volumes = {
        2: math.pi * geometry["radial_interfaces_m"][0] ** 2 * length,
        3: math.pi
        * (
            geometry["radial_interfaces_m"][2] ** 2
            - geometry["radial_interfaces_m"][1] ** 2
        )
        * length,
    }
    full_volume = (
        2.0 * contract["configurations"][0]["outer_half_width_m"]
    ) ** 2 * length
    expected_volumes[1] = full_volume - expected_volumes[2] - expected_volumes[3]
    volume_audits = [
        {
            "attribute": attribute,
            "tetrahedron_count": sum(
                element.physical_tag == attribute for element in tetrahedra
            ),
            "observed_volume_m3": material_volumes[attribute],
            "analytic_volume_m3": expected_volumes[attribute],
            "relative_error": abs(
                material_volumes[attribute] - expected_volumes[attribute]
            )
            / expected_volumes[attribute],
        }
        for attribute in (1, 2, 3)
    ]
    return {
        "format": "Gmsh MSH 2.2 ASCII, linear tetrahedra",
        "node_count": len(mesh.nodes),
        "triangle_count": len(triangles),
        "tetrahedron_count": len(tetrahedra),
        "face_count": len(faces),
        "physical_groups": [
            {"dimension": dimension, "tag": tag, "name": name}
            for (dimension, tag), name in sorted(groups.items())
        ],
        "material_ownership": {
            "attributes": sorted({element.physical_tag for element in tetrahedra}),
            "unowned_or_unexpected_tetrahedron_count": 0,
            "volumes": volume_audits,
        },
        "connectivity": {
            "positive_orientation_count": sum(
                value > 0.0 for value in signed_six_volumes
            ),
            "nonpositive_orientation_count": sum(
                value <= 0.0 for value in signed_six_volumes
            ),
            "minimum_signed_six_volume_m3": min(signed_six_volumes),
            "nonmanifold_face_count": nonmanifold_face_count,
            "topological_boundary_face_count": len(topology_boundary_faces),
            "exported_boundary_face_count": len(boundary_faces),
            "missing_boundary_export_count": len(missing_boundary_exports),
            "unexpected_boundary_export_count": len(unexpected_boundary_exports),
        },
        "periodic_nodes": {
            "lower_count": len(lower),
            "upper_count": len(upper),
            "matched_count": len(matched_keys),
            "unmatched_lower_count": len(set(lower) - set(upper)),
            "unmatched_upper_count": len(set(upper) - set(lower)),
            "maximum_translation_residual_m": translation_residual,
        },
        "observation_surfaces": observation_audits,
        "quality": {
            "metric": "tetrahedral mean-ratio 12*(3V)^(2/3)/sum(edge^2)",
            "minimum": min(qualities),
            "mean": sum(qualities) / len(qualities),
        },
    }


def _inspect_image(contract: dict[str, Any]) -> dict[str, Any]:
    probe = contract["execution"]["mfem_probe"]
    completed = subprocess.run(
        ["docker", "image", "inspect", probe["image_tag"]],
        check=True,
        capture_output=True,
        text=True,
        timeout=30,
    )
    records = json.loads(completed.stdout)
    if len(records) != 1 or records[0]["Id"] != probe["image_id"]:
        raise MeshD0Error("MFEM probe image ID mismatch")
    labels = records[0]["Config"]["Labels"]
    expected_labels = probe["labels"]
    for key, value in expected_labels.items():
        if labels.get(key) != value:
            raise MeshD0Error(f"MFEM probe image label mismatch: {key}")
    hash_completed = subprocess.run(
        [
            "docker",
            "run",
            "--rm",
            "--network",
            "none",
            "--read-only",
            probe["image_tag"],
            "sha256sum",
            probe["executable"],
        ],
        check=True,
        capture_output=True,
        text=True,
        timeout=30,
    )
    observed_executable_hash = hash_completed.stdout.split()[0]
    if observed_executable_hash != probe["executable_sha256"]:
        raise MeshD0Error("MFEM probe executable hash mismatch")
    return {
        "image_tag": probe["image_tag"],
        "image_id": probe["image_id"],
        "executable": probe["executable"],
        "executable_sha256": observed_executable_hash,
        "labels_verified": True,
    }


def _probe_command(contract: dict[str, Any], mesh_path: Path) -> list[str]:
    probe = contract["execution"]["mfem_probe"]
    return [
        "docker",
        "run",
        "--rm",
        "--network",
        "none",
        "--read-only",
        "--volume",
        f"{mesh_path.resolve()}:/input/mesh.msh:ro",
        probe["image_tag"],
        probe["executable"],
        "--mode",
        "mesh-api",
        "--mesh",
        "/input/mesh.msh",
    ]


def run_mfem_probe(
    contract: dict[str, Any], mesh_path: Path
) -> tuple[dict[str, Any], str, list[str]]:
    command = _probe_command(contract, mesh_path)
    completed = subprocess.run(
        command,
        check=False,
        capture_output=True,
        text=True,
        timeout=contract["execution"]["timeout_s"],
    )
    if completed.returncode != 0:
        raise MeshD0Error(
            "MFEM mesh API probe failed: "
            f"returncode={completed.returncode}, stderr={completed.stderr.strip()}"
        )
    if completed.stderr:
        raise MeshD0Error("MFEM mesh API probe emitted stderr")
    try:
        value = json.loads(completed.stdout)
    except json.JSONDecodeError as error:
        raise MeshD0Error("MFEM mesh API probe stdout is not one JSON value") from error
    _schema_validate(value, PROBE_SCHEMA_PATH, "MFEM mesh API probe")
    return value, completed.stderr, command


def _gate(
    gate_id: str,
    observed: int | float,
    operator: str,
    threshold: int | float,
) -> dict[str, Any]:
    if operator == "<=":
        passed = observed <= threshold
    elif operator == ">=":
        passed = observed >= threshold
    elif operator == "==":
        passed = observed == threshold
    else:
        raise MeshD0Error(f"unsupported gate operator {operator}")
    return {
        "id": gate_id,
        "observed": observed,
        "operator": operator,
        "threshold": threshold,
        "passed": passed,
    }


def evaluate_gates(
    contract: dict[str, Any], audit: dict[str, Any], probe: dict[str, Any]
) -> list[dict[str, Any]]:
    acceptance = contract["acceptance"]
    connectivity = audit["connectivity"]
    periodic = audit["periodic_nodes"]
    gates = [
        _gate(
            "tetrahedron-positive-orientation",
            connectivity["nonpositive_orientation_count"],
            "==",
            0,
        ),
        _gate(
            "tetrahedron-minimum-signed-six-volume",
            connectivity["minimum_signed_six_volume_m3"],
            ">=",
            acceptance["minimum_signed_six_volume_m3"],
        ),
        _gate(
            "tetrahedron-minimum-quality",
            audit["quality"]["minimum"],
            ">=",
            acceptance["minimum_tetrahedron_quality"],
        ),
        _gate(
            "manifold-face-ownership",
            connectivity["nonmanifold_face_count"],
            "==",
            0,
        ),
        _gate(
            "boundary-export-coverage",
            connectivity["missing_boundary_export_count"]
            + connectivity["unexpected_boundary_export_count"],
            "==",
            0,
        ),
        _gate(
            "periodic-node-set-coverage",
            periodic["unmatched_lower_count"] + periodic["unmatched_upper_count"],
            "==",
            0,
        ),
        _gate(
            "periodic-node-translation",
            periodic["maximum_translation_residual_m"],
            "<=",
            acceptance["periodic_translation_tolerance_m"],
        ),
    ]
    for volume in audit["material_ownership"]["volumes"]:
        gates.append(
            _gate(
                f"material-volume-attribute-{volume['attribute']}",
                volume["relative_error"],
                "<=",
                acceptance["material_volume_relative_error"],
            )
        )
    for observation in audit["observation_surfaces"]:
        prefix = observation["id"]
        gates.extend(
            [
                _gate(
                    f"{prefix}-nonempty",
                    observation["face_count"],
                    ">=",
                    1,
                ),
                _gate(
                    f"{prefix}-unique-coverage",
                    observation["face_count"] - observation["unique_face_count"],
                    "==",
                    0,
                ),
                _gate(
                    f"{prefix}-two-owner",
                    observation["two_owner_mismatch_count"],
                    "==",
                    0,
                ),
                _gate(
                    f"{prefix}-same-attribute-owner",
                    observation["same_attribute_owner_mismatch_count"],
                    "==",
                    0,
                ),
                _gate(
                    f"{prefix}-not-boundary",
                    observation["boundary_face_count"],
                    "==",
                    0,
                ),
                _gate(
                    f"{prefix}-orientation",
                    observation["maximum_orientation_defect"],
                    "<=",
                    acceptance["surface_orientation_defect"],
                ),
                _gate(
                    f"{prefix}-area",
                    observation["relative_area_error"],
                    "<=",
                    acceptance[
                        "current_disk_area_relative_error"
                        if observation["kind"] == "disk"
                        else "b_patch_area_relative_error"
                    ],
                ),
                {
                    "id": f"{prefix}-owner-attribute-set",
                    "observed": observation["owner_attributes"],
                    "operator": "==",
                    "threshold": observation["expected_owner_attributes"],
                    "passed": observation["owner_attributes"]
                    == observation["expected_owner_attributes"],
                },
            ]
        )
    raw = probe["raw_mesh"]
    before = probe["periodic_before_internal_removal"]
    after = probe["periodic_after_internal_removal"]
    mapping = probe["periodic_mapping"]
    mfem_checks = {
        "mfem-input-region-attributes": raw["element_attribute_counts"].keys()
        == {"1", "2", "3"},
        "mfem-input-boundary-attributes": raw["boundary_attribute_counts"].keys()
        == {"1", "2"},
        "mfem-periodic-identification-nonempty": mapping["identified_vertex_count"]
        == audit["periodic_nodes"]["upper_count"],
        "mfem-periodic-region-attributes-preserved": before["element_attribute_counts"]
        == raw["element_attribute_counts"]
        == after["element_attribute_counts"],
        "mfem-remove-internal-boundaries": after["boundary_attribute_counts"].keys()
        == {"1"},
        "mfem-outer-boundary-count-preserved": after["boundary_elements"]
        == raw["boundary_attribute_counts"]["1"],
        "mfem-no-form-field-solve": probe["operations"]
        == {
            "mesh_load": True,
            "create_periodic_vertex_mapping": True,
            "make_periodic": True,
            "remove_internal_boundaries": True,
            "finite_element_form": False,
            "field": False,
            "solve": False,
        },
    }
    mfem_observations = {item["id"]: item for item in probe["observation_surfaces"]}
    for observation in audit["observation_surfaces"]:
        mfem = mfem_observations.get(observation["id"], {})
        mfem_checks[f"mfem-{observation['id']}-ownership"] = mfem == {
            "id": observation["id"],
            "face_count": observation["face_count"],
            "two_owner_count": observation["face_count"],
            "same_attribute_owner_count": observation["face_count"],
            "boundary_element_count": 0,
            "owner_attributes": observation["owner_attributes"],
        }
    gates.extend(
        {
            "id": gate_id,
            "observed": int(passed),
            "operator": "==",
            "threshold": 1,
            "passed": passed,
        }
        for gate_id, passed in mfem_checks.items()
    )
    return gates


def _dependency_hashes() -> dict[str, str]:
    return {
        "generator_source_sha256": _sha256_file(SOURCE_PATH),
        "probe_source_sha256": _sha256_file(PROBE_SOURCE_PATH),
        "probe_dockerfile_sha256": _sha256_file(PROBE_DOCKERFILE_PATH),
        "contract_schema_sha256": _sha256_file(CONTRACT_SCHEMA_PATH),
        "probe_schema_sha256": _sha256_file(PROBE_SCHEMA_PATH),
        "report_schema_sha256": _sha256_file(REPORT_SCHEMA_PATH),
        "validation_schema_sha256": _sha256_file(VALIDATION_SCHEMA_PATH),
    }


def _artifact_reference(path: Path, root: Path) -> dict[str, Any]:
    return {
        "path": path.relative_to(root).as_posix(),
        "sha256": _sha256_file(path),
        "byte_length": path.stat().st_size,
    }


def _write_checksums(output_dir: Path, inventory: list[str]) -> None:
    lines = [
        f"{_sha256_file(output_dir / relative)}  {relative}\n"
        for relative in sorted(inventory)
    ]
    (output_dir / "SHA256SUMS").write_text("".join(lines), encoding="utf-8")


def _read_checksums(path: Path) -> dict[str, str]:
    values: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        digest, relative = line.split("  ", 1)
        if relative in values:
            raise MeshD0Error(f"duplicate checksum entry: {relative}")
        values[relative] = digest
    return values


def _validate_run(
    output_dir: Path,
    contract_path: Path,
    *,
    verify_inventory: bool,
) -> dict[str, Any]:
    contract = load_contract(contract_path)
    expected_inventory = {
        "README.md",
        "benchmark.json",
        "command.json",
        "gmsh.log",
        "mesh.gmsh-periodic.msh",
        "mesh.msh",
        "mesh-audit.json",
        "mfem-probe.json",
        "mfem-probe.stderr.log",
        "report.json",
        "validation-report.json",
    }
    if verify_inventory:
        checksums = _read_checksums(output_dir / "SHA256SUMS")
        if set(checksums) != expected_inventory:
            raise MeshD0Error("run checksum inventory changed")
        for relative, expected in checksums.items():
            if _sha256_file(output_dir / relative) != expected:
                raise MeshD0Error(f"run artifact hash mismatch: {relative}")
        actual_files = {
            path.relative_to(output_dir).as_posix()
            for path in output_dir.iterdir()
            if path.is_file()
        }
        if actual_files != expected_inventory | {"SHA256SUMS"}:
            raise MeshD0Error("run file inventory changed")
    snapshot = load_json(output_dir / "benchmark.json")
    if snapshot != contract:
        raise MeshD0Error("run benchmark snapshot differs from active contract")
    report = load_json(output_dir / "report.json")
    _schema_validate(report, REPORT_SCHEMA_PATH, "mesh D0 report")
    if report["benchmark"] != {
        "id": contract["id"],
        "semantic_sha256": sha256_json(contract),
        "file_sha256": _sha256_file(output_dir / "benchmark.json"),
    }:
        raise MeshD0Error("run report benchmark identity changed")
    raw_path = output_dir / "mesh.gmsh-periodic.msh"
    mesh_path = output_dir / "mesh.msh"
    with tempfile.TemporaryDirectory(prefix="straight-d0-reopen-") as temporary:
        stripped = Path(temporary) / "stripped.msh"
        strip_periodic_section(raw_path, stripped)
        if stripped.read_bytes() != mesh_path.read_bytes():
            raise MeshD0Error("sanitized mesh is not raw mesh minus Periodic metadata")
    reopened_audit = audit_mesh(mesh_path, contract)
    if reopened_audit != load_json(output_dir / "mesh-audit.json"):
        raise MeshD0Error("independent mesh audit does not reproduce")
    _inspect_image(contract)
    reopened_probe, stderr, _ = run_mfem_probe(contract, mesh_path)
    if stderr or reopened_probe != load_json(output_dir / "mfem-probe.json"):
        raise MeshD0Error("independent MFEM probe does not reproduce")
    gates = evaluate_gates(contract, reopened_audit, reopened_probe)
    if not all(gate["passed"] for gate in gates):
        failed = [gate["id"] for gate in gates if not gate["passed"]]
        raise MeshD0Error(f"independent gate failure: {failed[0]}")
    if report["gates"] != gates or report["status"] != "accepted-mesh-api-d0":
        raise MeshD0Error("run report gate/status values changed")
    validation = {
        "$schema": VALIDATION_SCHEMA_URI,
        "schema_version": "mfem-straight-conductor-mesh-d0-validation/v0",
        "benchmark": report["benchmark"],
        "report_sha256": _sha256_file(output_dir / "report.json"),
        "raw_periodic_mesh_sha256": _sha256_file(raw_path),
        "mfem_input_mesh_sha256": _sha256_file(mesh_path),
        "checks": {
            "benchmark_snapshot_exact": True,
            "raw_to_sanitized_periodic_section_only": True,
            "mesh_topology_recomputed": True,
            "mfem_probe_rerun": True,
            "all_gates_recomputed_pass": True,
            "field_created": False,
            "finite_element_form_created": False,
            "solve_performed": False,
        },
        "gate_count": len(gates),
        "status": "accepted-independent-reopen",
    }
    _schema_validate(validation, VALIDATION_SCHEMA_PATH, "mesh D0 validation")
    return validation


def generate(
    contract_path: Path = CONTRACT_PATH,
    output_dir: Path = DEFAULT_OUTPUT_DIR,
) -> dict[str, Any]:
    contract = load_contract(contract_path)
    if output_dir.exists():
        raise MeshD0Error(f"output directory already exists: {output_dir}")
    _inspect_image(contract)
    output_dir.mkdir(parents=True)
    write_json(output_dir / "benchmark.json", contract)
    command_value = {
        "schema_version": "mfem-straight-conductor-mesh-d0-command/v0",
        "canonical_command": CANONICAL_COMMAND,
        "working_directory": ".",
        "configuration_ids": [contract["configurations"][0]["id"]],
        "operations": {
            "gmsh_mesh_generation": True,
            "mfem_mesh_load": True,
            "mfem_periodic_topology": True,
            "field": False,
            "finite_element_form": False,
            "solve": False,
            "tesla": False,
        },
    }
    write_json(output_dir / "command.json", command_value)
    raw_path = output_dir / "mesh.gmsh-periodic.msh"
    messages, gmsh_metadata = _generate_gmsh_mesh(contract, raw_path)
    (output_dir / "gmsh.log").write_text("\n".join(messages) + "\n", encoding="utf-8")
    mesh_path = output_dir / "mesh.msh"
    sanitization = strip_periodic_section(raw_path, mesh_path)
    audit = audit_mesh(mesh_path, contract)
    write_json(output_dir / "mesh-audit.json", audit)
    probe, stderr, probe_command = run_mfem_probe(contract, mesh_path)
    write_json(output_dir / "mfem-probe.json", probe)
    (output_dir / "mfem-probe.stderr.log").write_text(stderr, encoding="utf-8")
    gates = evaluate_gates(contract, audit, probe)
    passed = all(gate["passed"] for gate in gates)
    report = {
        "$schema": REPORT_SCHEMA_URI,
        "schema_version": "mfem-straight-conductor-mesh-d0-report/v0",
        "benchmark": {
            "id": contract["id"],
            "semantic_sha256": sha256_json(contract),
            "file_sha256": _sha256_file(output_dir / "benchmark.json"),
        },
        "claim_level": contract["claim_level"],
        "configuration": contract["configurations"][0],
        "dependencies": {
            "gmsh_version": contract["dependencies"]["gmsh"]["version"],
            "gmsh_linux_wheel_sha256": contract["dependencies"]["gmsh"][
                "linux_x86_64_wheel_sha256"
            ],
            "mfem_version": contract["dependencies"]["mfem"]["version"],
            "mfem_commit": contract["dependencies"]["mfem"]["commit"],
            **_dependency_hashes(),
        },
        "producer": _inspect_image(contract),
        "gmsh": {
            "warning_or_error_count": 0,
            "metadata": gmsh_metadata,
            "periodic_metadata_sanitization": sanitization,
            "raw_periodic_mesh": _artifact_reference(raw_path, output_dir),
            "mfem_input_mesh": _artifact_reference(mesh_path, output_dir),
        },
        "mesh_audit": audit,
        "mfem_probe": {
            "command": probe_command,
            "stdout_json_sha256": _sha256_file(output_dir / "mfem-probe.json"),
            "stderr_byte_length": len(stderr.encode()),
            "result": probe,
        },
        "gates": gates,
        "status": "accepted-mesh-api-d0" if passed else "rejected-mesh-api-d0",
        "successor_policy": {
            "eligible_for_exact_observer_successor": passed,
            "tesla_execution_permitted": False,
            "field_or_form_successor_implemented": False,
        },
        "operations": {
            "mesh_generated": True,
            "mfem_mesh_api_probe": True,
            "field_created": False,
            "finite_element_form_created": False,
            "solve_performed": False,
            "tesla_executed": False,
        },
        "limitations": [
            "one deliberately coarse mesh configuration only",
            "topology and mesh API evidence only; no electromagnetic field",
            "not a Tesla result and not a diode self-field artifact",
            "does not activate or validate the inexact v1 observer",
        ],
    }
    _schema_validate(report, REPORT_SCHEMA_PATH, "mesh D0 report")
    write_json(output_dir / "report.json", report)
    if not passed:
        failed = [gate["id"] for gate in gates if not gate["passed"]]
        raise MeshD0Error(f"mesh D0 rejected: {failed[0]}")
    readme = f"""# Straight-conductor v1 conformal mesh/API D0

Question: can Gmsh 4.15.2 produce one deliberately coarse conformal MSH 2.2
mesh with all eight interior observation surfaces, and can pinned MFEM 4.9
apply its periodic mesh APIs while retaining only the four transverse outer
boundaries?

Result: **accepted at the mesh/API-only claim level**. All {len(gates)} gates
passed. The mesh contains {audit["node_count"]} nodes and
{audit["tetrahedron_count"]} positive tetrahedra. The matched z-face inventory
contains {audit["periodic_nodes"]["matched_count"]} node pairs. Every selected
observation face has two same-attribute volume owners and none is exported as
an MFEM boundary element. After `CreatePeriodicVertexMapping`, `MakePeriodic`,
and `RemoveInternalBoundaries`, MFEM reports only boundary attribute 1.

The Gmsh `$Periodic` section is retained in `mesh.gmsh-periodic.msh` as native
provenance. `mesh.msh` differs only by removal of that metadata section so the
MFEM API probe exercises periodic identification itself rather than having the
Gmsh reader identify vertices during load.

No field, finite-element form, Tesla object, or solve was created. This result
only makes an exact-observer successor eligible for separate design and review.
It does not execute or validate the frozen inexact straight-conductor v1
observer.

Producing command:

```sh
{CANONICAL_COMMAND}
```
"""
    (output_dir / "README.md").write_text(readme, encoding="utf-8")
    # Reopen before creating the immutable validation artifact. At this stage
    # inventory checks are intentionally disabled because validation/SHA files
    # do not exist yet.
    validation = _validate_run(output_dir, contract_path, verify_inventory=False)
    write_json(output_dir / "validation-report.json", validation)
    inventory = [
        "README.md",
        "benchmark.json",
        "command.json",
        "gmsh.log",
        "mesh.gmsh-periodic.msh",
        "mesh.msh",
        "mesh-audit.json",
        "mfem-probe.json",
        "mfem-probe.stderr.log",
        "report.json",
        "validation-report.json",
    ]
    _write_checksums(output_dir, inventory)
    _validate_run(output_dir, contract_path, verify_inventory=True)
    return report


def validate(
    contract_path: Path = CONTRACT_PATH,
    output_dir: Path = DEFAULT_OUTPUT_DIR,
) -> dict[str, Any]:
    validation = _validate_run(output_dir, contract_path, verify_inventory=True)
    stored = load_json(output_dir / "validation-report.json")
    if validation != stored:
        raise MeshD0Error("stored independent validation report changed")
    return validation


def _main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    for name in ("preflight", "generate", "validate"):
        command = subparsers.add_parser(name)
        command.add_argument("--benchmark", type=Path, default=CONTRACT_PATH)
        if name != "preflight":
            command.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    arguments = parser.parse_args()
    if arguments.command == "preflight":
        result = preflight(arguments.benchmark)
    elif arguments.command == "generate":
        result = generate(arguments.benchmark, arguments.output_dir)
    else:
        result = validate(arguments.benchmark, arguments.output_dir)
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(_main())
