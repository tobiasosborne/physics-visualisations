"""Thin Gmsh/DEVSIM adapter for the frozen direct 3D symmetry study.

Gmsh owns tetrahedral generation.  DEVSIM owns the semiconductor equations,
Scharfetter-Gummel fluxes, nonlinear/direct solves, contact integration, and
element-edge vector post-processing.  This module owns content-addressed
inputs, the explicit SI/native-unit boundary, and topology/association export.
"""

from __future__ import annotations

import contextlib
import copy
import hashlib
import io
import itertools
import math
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator

from .devsim_adapter import CM_PER_M, SolverContractError
from .gmsh_mesh_3d import (
    ParsedMsh22,
    audit_mesh,
    generate_gmsh_mesh,
    parse_msh22,
)
from .io import load_json, sha256_bytes, sha256_json
from .scalable_bundle import exterior_surface

ROOT = Path(__file__).resolve().parents[2]
STUDY_SCHEMA_PATH = ROOT / "schemas" / "benchmark-3d-symmetry-study.schema.json"
STUDY_V1_SCHEMA_PATH = (
    ROOT / "schemas" / "benchmark-3d-symmetry-study-v1.schema.json"
)
V0_STUDY_PATH = ROOT / "benchmarks" / "pn-junction-3d-symmetry-study-v0.json"
LEVEL_MESH_SCHEMA_PATH = ROOT / "schemas" / "mesh-3d-symmetry-level.schema.json"
LEVEL_MESH_SCHEMA_URI = (
    "https://physics-visualisations.local/schemas/mesh-3d-symmetry-level.schema.json"
)

DEVICE = "pn_junction_3d_symmetry_study"
REGION = "silicon"
MESH_NAME = "pn_junction_3d_symmetry_study_mesh"


class Symmetry3DContractError(SolverContractError):
    """The frozen 3D integration or evidence contract cannot be satisfied."""


def _root_path(relative: str) -> Path:
    path = (ROOT / relative).resolve()
    if not path.is_relative_to(ROOT):
        raise Symmetry3DContractError("contract path escapes the repository root")
    return path


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _require_json(
    reference: dict[str, Any], path_key: str, hash_key: str
) -> dict[str, Any]:
    path = _root_path(reference[path_key])
    value = load_json(path)
    observed = sha256_json(value)
    if observed != reference[hash_key]:
        raise Symmetry3DContractError(
            f"JSON hash mismatch for {reference[path_key]}: "
            f"expected {reference[hash_key]}, observed {observed}"
        )
    return value


def _require_file(reference: dict[str, Any], path_key: str, hash_key: str) -> Path:
    path = _root_path(reference[path_key])
    observed = sha256_file(path)
    if observed != reference[hash_key]:
        raise Symmetry3DContractError(
            f"file hash mismatch for {reference[path_key]}: "
            f"expected {reference[hash_key]}, observed {observed}"
        )
    return path


def _validate_study_schema_and_successor(study: dict[str, Any]) -> None:
    """Validate the version and prove v1 changes execution policy only."""
    version = study.get("schema_version")
    if version == "benchmark-3d-symmetry-study/v0":
        schema_path = STUDY_SCHEMA_PATH
    elif version == "benchmark-3d-symmetry-study/v1":
        schema_path = STUDY_V1_SCHEMA_PATH
    else:
        raise Symmetry3DContractError("unsupported direct-3D study schema version")
    Draft202012Validator(load_json(schema_path)).validate(study)
    if version != "benchmark-3d-symmetry-study/v1":
        return

    predecessor = load_json(V0_STUDY_PATH)
    Draft202012Validator(load_json(STUDY_SCHEMA_PATH)).validate(predecessor)
    identity_and_policy = {"$schema", "schema_version", "id", "execution"}
    inherited = {
        key: value for key, value in study.items() if key not in identity_and_policy
    }
    predecessor_inherited = {
        key: value
        for key, value in predecessor.items()
        if key not in identity_and_policy
    }
    if sha256_json(inherited) != sha256_json(predecessor_inherited):
        raise Symmetry3DContractError(
            "direct-3D v1 changes a frozen scientific or field-delivery policy"
        )

    expected_execution = {
        "serial": True,
        "thread_count": 1,
        "process_timeouts_s": {"screen": 3600, "full": 28800},
        "screen_command": (
            "uv run --group geometry --frozen python -m "
            "physics_visualisations.symmetry_3d screen --study "
            "benchmarks/pn-junction-3d-symmetry-study-v1.json --output-dir "
            "runs/2026-07-16-pn-junction-3d-symmetry-study-v1"
        ),
        "canonical_command": (
            "uv run --group geometry --frozen python -m "
            "physics_visualisations.symmetry_3d generate --study "
            "benchmarks/pn-junction-3d-symmetry-study-v1.json --output-dir "
            "runs/2026-07-16-pn-junction-3d-symmetry-study-v1"
        ),
    }
    if study["execution"] != expected_execution:
        raise Symmetry3DContractError("direct-3D v1 execution policy changed")


def load_3d_study(
    path: Path,
) -> tuple[dict[str, Any], str, dict[str, Any], dict[str, Any], dict[str, Any]]:
    """Load and verify every local input without parsing the 815 MB 2D bundle."""
    study = load_json(path)
    _validate_study_schema_and_successor(study)
    study_hash = sha256_json(study)
    inputs = study["inputs"]

    base = _require_json(inputs["base_benchmark"], "path", "sha256")
    seam = inputs["mesh_seam"]
    seam_spec = _require_json(seam, "spec_path", "spec_sha256")
    seam_manifest = _require_json(seam, "manifest_path", "manifest_sha256")
    _require_file(seam, "msh_path", "msh_sha256")
    if seam_manifest["status"] != seam["status"]:
        raise Symmetry3DContractError("3D topology seam is not import-compatible")
    if seam_manifest["devsim_import_probe"]["pde_solve_performed"]:
        raise Symmetry3DContractError("3D topology seam falsely claims a PDE solve")
    if seam_manifest["hashes"]["topology_sha256"] != seam["topology_sha256"]:
        raise Symmetry3DContractError("3D topology seam hash mismatch")

    one_d = inputs["one_dimensional_reference"]
    _require_json(one_d, "spec_path", "spec_sha256")
    one_d_bundle = _require_json(one_d, "bundle_path", "bundle_sha256")
    if one_d_bundle["validation"]["status"] != one_d["required_status"]:
        raise Symmetry3DContractError("1D dimensional reference is not accepted")
    if one_d_bundle["hashes"]["mesh_sha256"] != one_d["mesh_sha256"]:
        raise Symmetry3DContractError("1D dimensional reference mesh hash mismatch")

    two_d = inputs["two_dimensional_reference"]
    _require_json(two_d, "benchmark_path", "benchmark_sha256")
    report_path = _require_file(two_d, "report_path", "report_sha256")
    _require_file(two_d, "bundle_path", "bundle_sha256")
    _require_file(two_d, "profile_path", "profile_sha256")
    two_d_report = load_json(report_path)
    if (
        two_d_report["status"] != two_d["required_status"]
        or two_d_report["claim_level"] != two_d["required_claim_level"]
    ):
        raise Symmetry3DContractError("2D dimensional evidence is not accepted")

    independent = inputs["independent_reference"]
    independent_report_path = _require_file(independent, "report_path", "report_sha256")
    _require_file(independent, "reference_sweep_path", "reference_sweep_sha256")
    independent_report = load_json(independent_report_path)
    gates = independent_report["gates"]
    if independent_report["schema_version"] != independent["report_schema_version"]:
        raise Symmetry3DContractError("independent report schema version changed")
    if independent_report["status"] != independent["required_status"]:
        raise Symmetry3DContractError("independent semiconductor evidence is rejected")
    if (
        len(gates) != independent["required_gate_count"]
        or sum(gate["passed"] for gate in gates)
        != independent["required_passed_gate_count"]
    ):
        raise Symmetry3DContractError("independent semiconductor gate count changed")

    geometry = study["geometry"]
    if (
        geometry["length_m"] != base["geometry"]["length_m"]
        or geometry["junction_x_m"] != base["geometry"]["junction_position_m"]
        or geometry["width_m"] != base["geometry"]["symmetry_extrusion"]["width_m"]
        or geometry["depth_m"] != base["geometry"]["symmetry_extrusion"]["height_m"]
    ):
        raise Symmetry3DContractError("3D geometry differs from the base benchmark")
    seam_geometry = seam_spec["geometry"]
    if (
        seam_geometry["length_m"] != geometry["length_m"]
        or seam_geometry["width_m"] != geometry["width_m"]
        or seam_geometry["depth_m"] != geometry["depth_m"]
        or seam_geometry["junction_x_m"] != geometry["junction_x_m"]
    ):
        raise Symmetry3DContractError("3D study geometry differs from its mesh seam")

    one_d_state_ids = [state["id"] for state in one_d_bundle["states"]]
    if one_d_state_ids != study["state_policy"]["accepted_state_ids"]:
        raise Symmetry3DContractError("3D and accepted 1D state orders differ")
    path_values = study["state_policy"]["continuation_path_v"]
    maximum_step = study["state_policy"]["maximum_continuation_step_v"]
    if any(
        abs(second - first) > maximum_step + 1e-15
        for first, second in zip(path_values, path_values[1:], strict=False)
    ):
        raise Symmetry3DContractError("3D continuation path exceeds its frozen step")
    return study, study_hash, base, one_d_bundle, independent_report


def _junction_spacing(half_length: float, intervals: int, ratio: float) -> float:
    if math.isclose(ratio, 1.0):
        return half_length / intervals
    first = half_length * (1.0 - ratio) / (1.0 - ratio**intervals)
    return first * ratio ** (intervals - 1)


def mesh_spec_for_level(
    study: dict[str, Any], seam_spec: dict[str, Any], level: dict[str, Any]
) -> dict[str, Any]:
    """Derive a frozen level from the accepted geometry recipe, before solving."""
    spec = copy.deepcopy(seam_spec)
    spec["$schema"] = LEVEL_MESH_SCHEMA_URI
    spec["schema_version"] = "mesh-3d-level-spec/v0"
    spec["id"] = f"pn-junction-3d-symmetry-{level['id']}"
    spec["title"] = f"Direct 3D symmetry {level['id']} refinement mesh"
    spec["purpose"] = (
        "Gmsh-owned tetrahedral mesh for the predeclared direct 3D symmetry "
        f"{level['id']} level; PDE evidence remains separate."
    )
    spec["devsim_import_probe"]["region_name"] = REGION
    spec["limitations"] = [
        (
            "This is a Gmsh-owned refinement-level mesh recipe; semiconductor "
            "acceptance remains separate and conditional on every study gate."
        ),
        (
            "Full-face contacts make this a dimensional-symmetry control, not "
            "a finite-contact device."
        ),
        "MSH 2.2 ASCII is the explicit DEVSIM 2.10 compatibility boundary.",
        (
            f"The {level['y_nodes']} by {level['z_nodes']} transverse grid is "
            f"the predeclared {level['id']} level of the three-level screen."
        ),
        (
            "The single Bulk physical group retains the junction surface as "
            "provenance; doping remains a solver-model concern."
        ),
    ]
    transfinite = spec["transfinite"]
    for key in (
        "x_nodes_per_half",
        "y_nodes",
        "z_nodes",
        "horizontal_progression_toward_junction",
    ):
        transfinite[key] = level[key]
    x_intervals = 2 * (level["x_nodes_per_half"] - 1)
    y_intervals = level["y_nodes"] - 1
    z_intervals = level["z_nodes"] - 1
    face_end_count = 2 * y_intervals * z_intervals
    acceptance = spec["acceptance"]
    acceptance.update(
        {
            "node_count": level["expected_node_count"],
            "tetrahedron_count": level["expected_tetrahedron_count"],
            "unique_x_count": 2 * level["x_nodes_per_half"] - 1,
            "unique_y_count": level["y_nodes"],
            "unique_z_count": level["z_nodes"],
            "anode_triangle_count": face_end_count,
            "cathode_triangle_count": face_end_count,
            "junction_triangle_count": face_end_count,
            "sidewall_triangle_count": 4 * x_intervals * (y_intervals + z_intervals),
            "junction_adjacent_spacing_m": _junction_spacing(
                study["geometry"]["junction_x_m"],
                level["x_nodes_per_half"] - 1,
                level["horizontal_progression_toward_junction"],
            ),
        }
    )
    expected_nodes = (x_intervals + 1) * (y_intervals + 1) * (z_intervals + 1)
    expected_tetrahedra = 6 * x_intervals * y_intervals * z_intervals
    if (
        expected_nodes != level["expected_node_count"]
        or expected_tetrahedra != level["expected_tetrahedron_count"]
    ):
        raise Symmetry3DContractError(
            f"predeclared counts are inconsistent for mesh level {level['id']}"
        )
    level_schema = load_json(LEVEL_MESH_SCHEMA_PATH)
    Draft202012Validator.check_schema(level_schema)
    errors = sorted(
        Draft202012Validator(level_schema).iter_errors(spec),
        key=lambda error: list(error.absolute_path),
    )
    if errors:
        error = errors[0]
        location = ".".join(str(value) for value in error.absolute_path) or "<root>"
        raise Symmetry3DContractError(
            f"derived mesh level schema violation at {location}: {error.message}"
        )
    return spec


def generate_level_mesh(
    study: dict[str, Any], level: dict[str, Any], output_path: Path
) -> tuple[dict[str, Any], dict[str, Any], list[str]]:
    seam_spec = load_json(_root_path(study["inputs"]["mesh_seam"]["spec_path"]))
    level_spec = mesh_spec_for_level(study, seam_spec, level)
    _, messages = generate_gmsh_mesh(level_spec, output_path)
    return level_spec, audit_mesh(output_path, level_spec), messages


def create_solver_native_mesh(
    source_path: Path,
    destination: Path,
    coordinate_factor: float,
    tolerance_m: float,
) -> str:
    """Use Gmsh only to convert SI coordinates to DEVSIM-native centimetres."""
    import gmsh

    if gmsh.__version__ != "4.15.2":
        raise Symmetry3DContractError(f"Gmsh 4.15.2 required; found {gmsh.__version__}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    captured = io.StringIO()
    with contextlib.redirect_stdout(captured), contextlib.redirect_stderr(captured):
        gmsh.initialize(["physics-vis-3d-native-mesh"], readConfigFiles=False)
        try:
            gmsh.option.setNumber("General.Terminal", 0)
            gmsh.option.setNumber("General.NumThreads", 1)
            gmsh.open(str(source_path))
            gmsh.model.mesh.affineTransform(
                [
                    coordinate_factor,
                    0,
                    0,
                    0,
                    0,
                    coordinate_factor,
                    0,
                    0,
                    0,
                    0,
                    coordinate_factor,
                    0,
                ]
            )
            gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
            gmsh.option.setNumber("Mesh.Binary", 0)
            gmsh.option.setNumber("Mesh.SaveAll", 0)
            gmsh.write(str(destination))
        finally:
            gmsh.finalize()
    _assert_scaled_mesh_identity(
        parse_msh22(source_path),
        parse_msh22(destination),
        coordinate_factor,
        tolerance_m,
    )
    return sha256_file(destination)


def _assert_scaled_mesh_identity(
    source: ParsedMsh22,
    native: ParsedMsh22,
    factor: float,
    tolerance_m: float,
) -> None:
    if source.physical_groups != native.physical_groups:
        raise Symmetry3DContractError("native mesh changed physical-group identity")
    source_coordinates = {
        _coordinate_key(coordinate, tolerance_m) for coordinate in source.nodes.values()
    }
    native_coordinates = {
        _coordinate_key(tuple(value / factor for value in coordinate), tolerance_m)
        for coordinate in native.nodes.values()
    }
    if source_coordinates != native_coordinates:
        raise Symmetry3DContractError("native mesh coordinate scaling changed")

    def canonical_elements(
        mesh: ParsedMsh22, coordinate_factor: float
    ) -> set[tuple[int, int, tuple[tuple[int, int, int], ...]]]:
        return {
            (
                element.element_type,
                element.physical_tag,
                tuple(
                    sorted(
                        _coordinate_key(
                            tuple(
                                value / coordinate_factor
                                for value in mesh.nodes[node_tag]
                            ),
                            tolerance_m,
                        )
                        for node_tag in element.node_tags
                    )
                ),
            )
            for element in mesh.elements
        }

    if canonical_elements(source, 1.0) != canonical_elements(native, factor):
        raise Symmetry3DContractError(
            "native mesh changed topology during coordinate conversion"
        )


def _node_model_values(devsim: Any, name: str) -> list[float]:
    return [
        float(value)
        for value in devsim.get_node_model_values(
            device=DEVICE, region=REGION, name=name
        )
    ]


def _edge_model_values(devsim: Any, name: str) -> list[float]:
    return [
        float(value)
        for value in devsim.get_edge_model_values(
            device=DEVICE, region=REGION, name=name
        )
    ]


def _element_model_values(devsim: Any, name: str) -> list[float]:
    return [
        float(value)
        for value in devsim.get_element_model_values(
            device=DEVICE, region=REGION, name=name
        )
    ]


def _integer_values(values: list[float], label: str) -> list[int]:
    result = [int(round(value)) for value in values]
    if any(
        float(integer) != value for integer, value in zip(result, values, strict=True)
    ):
        raise Symmetry3DContractError(f"{label} is not exactly integer-valued")
    return result


def _coordinate_key(
    coordinate: tuple[float, float, float], tolerance: float
) -> tuple[int, int, int]:
    return tuple(int(round(value / tolerance)) for value in coordinate)


def _map_devsim_nodes_to_source(
    devsim: Any,
    source: ParsedMsh22,
    coordinate_factor: float,
    tolerance: float,
) -> tuple[list[int], list[list[float]]]:
    source_tags = sorted(source.nodes)
    source_index_by_tag = {tag: index for index, tag in enumerate(source_tags)}
    source_by_key: dict[tuple[int, int, int], list[int]] = {}
    for tag in source_tags:
        source_by_key.setdefault(
            _coordinate_key(source.nodes[tag], tolerance), []
        ).append(tag)
    coordinates = list(
        zip(
            _node_model_values(devsim, "x"),
            _node_model_values(devsim, "y"),
            _node_model_values(devsim, "z"),
            strict=True,
        )
    )
    internal = _integer_values(_node_model_values(devsim, "node_index"), "node_index")
    if set(internal) != set(range(len(source_tags))):
        raise Symmetry3DContractError("DEVSIM node_index is not a contiguous bijection")
    source_index_by_internal = [-1] * len(source_tags)
    used: set[int] = set()
    for position, internal_index in enumerate(internal):
        coordinate = tuple(value / coordinate_factor for value in coordinates[position])
        key = _coordinate_key(coordinate, tolerance)
        candidates: list[int] = []
        for offset in itertools.product((-1, 0, 1), repeat=3):
            candidates.extend(
                source_by_key.get(
                    tuple(
                        value + delta for value, delta in zip(key, offset, strict=True)
                    ),
                    [],
                )
            )
        candidates = [
            tag
            for tag in candidates
            if tag not in used
            and max(
                abs(first - second)
                for first, second in zip(coordinate, source.nodes[tag], strict=True)
            )
            <= tolerance
        ]
        if len(candidates) != 1:
            raise Symmetry3DContractError("DEVSIM/source 3D node mapping is not unique")
        tag = candidates[0]
        used.add(tag)
        source_index_by_internal[internal_index] = source_index_by_tag[tag]
    if -1 in source_index_by_internal or len(used) != len(source_tags):
        raise Symmetry3DContractError("DEVSIM/source 3D node mapping is incomplete")
    return source_index_by_internal, [list(source.nodes[tag]) for tag in source_tags]


def source_order_node_values(
    devsim: Any,
    name: str,
    source_index_by_internal: list[int],
    factor: float,
) -> list[float]:
    raw = _node_model_values(devsim, name)
    internal = _integer_values(_node_model_values(devsim, "node_index"), "node_index")
    result = [math.nan] * len(raw)
    for position, internal_index in enumerate(internal):
        result[source_index_by_internal[internal_index]] = raw[position] * factor
    if any(not math.isfinite(value) for value in result):
        raise Symmetry3DContractError(f"non-finite or missing node field {name}")
    return result


def source_order_edge_values(
    devsim: Any, name: str, edge_position_by_index: list[int], factor: float
) -> list[float]:
    raw = _edge_model_values(devsim, name)
    result = [raw[position] * factor for position in edge_position_by_index]
    if any(not math.isfinite(value) for value in result):
        raise Symmetry3DContractError(f"non-finite or missing edge field {name}")
    return result


def _signed_six_volume(nodes: list[list[float]], tetrahedron: list[int]) -> float:
    first, second, third, fourth = (nodes[index] for index in tetrahedron)
    ab = [second[index] - first[index] for index in range(3)]
    ac = [third[index] - first[index] for index in range(3)]
    ad = [fourth[index] - first[index] for index in range(3)]
    return (
        ab[0] * (ac[1] * ad[2] - ac[2] * ad[1])
        - ab[1] * (ac[0] * ad[2] - ac[2] * ad[0])
        + ab[2] * (ac[0] * ad[1] - ac[1] * ad[0])
    )


def extract_topology(
    devsim: Any,
    source: ParsedMsh22,
    mesh_spec: dict[str, Any],
    study: dict[str, Any],
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Map DEVSIM topology to immutable SI source order and preserve identities."""
    tolerance = study["observable_definitions"]["coordinate_identity_tolerance_m"]
    factor = study["unit_boundary"]["coordinate_m_to_cm_factor"]
    source_index_by_internal, nodes = _map_devsim_nodes_to_source(
        devsim, source, factor, tolerance
    )
    devsim.edge_from_node_model(device=DEVICE, region=REGION, node_model="node_index")
    edge_indices = _integer_values(
        _edge_model_values(devsim, "edge_index"), "edge_index"
    )
    if set(edge_indices) != set(range(len(edge_indices))):
        raise Symmetry3DContractError("DEVSIM edge_index is not a contiguous bijection")
    edge_n0 = _integer_values(
        _edge_model_values(devsim, "node_index@n0"), "edge node 0"
    )
    edge_n1 = _integer_values(
        _edge_model_values(devsim, "node_index@n1"), "edge node 1"
    )
    edges: list[list[int] | None] = [None] * len(edge_indices)
    edge_position_by_index = [-1] * len(edge_indices)
    for position, edge_index in enumerate(edge_indices):
        edges[edge_index] = [
            source_index_by_internal[edge_n0[position]],
            source_index_by_internal[edge_n1[position]],
        ]
        edge_position_by_index[edge_index] = position
    if any(edge is None for edge in edges):
        raise Symmetry3DContractError("DEVSIM 3D edge topology is incomplete")
    final_edges = [edge for edge in edges if edge is not None]

    devsim_tetrahedra = [
        [source_index_by_internal[int(node)] for node in tetrahedron]
        for tetrahedron in devsim.get_element_node_list(device=DEVICE, region=REGION)
    ]
    source_tags = sorted(source.nodes)
    source_index_by_tag = {tag: index for index, tag in enumerate(source_tags)}
    bulk_tag = mesh_spec["physical_groups"]["Bulk"]["tag"]
    source_orientation_by_key = {
        tuple(sorted(source_index_by_tag[tag] for tag in element.node_tags)): [
            source_index_by_tag[tag] for tag in element.node_tags
        ]
        for element in source.elements
        if element.element_type == 4 and element.physical_tag == bulk_tag
    }
    if set(source_orientation_by_key) != {
        tuple(sorted(value)) for value in devsim_tetrahedra
    }:
        raise Symmetry3DContractError("DEVSIM tetrahedra differ from the SI mesh")
    # DEVSIM's element-node API does not promise positive Gmsh orientation.
    # Retain its element order, but recover each cell's audited source ordering
    # by topology identity so the bundle has an explicit positive convention.
    tetrahedra = [
        source_orientation_by_key[tuple(sorted(value))] for value in devsim_tetrahedra
    ]
    if any(_signed_six_volume(nodes, tetrahedron) <= 0.0 for tetrahedron in tetrahedra):
        raise Symmetry3DContractError("source tetrahedron orientation is non-positive")

    devsim.element_model(
        device=DEVICE,
        region=REGION,
        name="SourceGlobalEdgeIndex",
        equation="edge_index",
    )
    flat_element_edges = _integer_values(
        _element_model_values(devsim, "SourceGlobalEdgeIndex"),
        "element edge index",
    )
    if len(flat_element_edges) != 6 * len(tetrahedra):
        raise Symmetry3DContractError(
            "3D element-edge mapping is not tetrahedron-major"
        )
    element_edges = [
        flat_element_edges[index : index + 6]
        for index in range(0, len(flat_element_edges), 6)
    ]
    for tetrahedron, local_edges in zip(tetrahedra, element_edges, strict=True):
        expected = {
            tuple(sorted(pair)) for pair in itertools.combinations(tetrahedron, 2)
        }
        actual = {tuple(sorted(final_edges[index])) for index in local_edges}
        if actual != expected:
            raise Symmetry3DContractError(
                "element-edge mapping does not match tetrahedron nodes"
            )

    groups = {group.name: group for group in source.physical_groups}
    # Gmsh's separately emitted physical-surface triangles can choose the
    # opposite diagonal from the tetrahedral boundary face on transfinite
    # surfaces.  They still prove the named geometric surface, but are not
    # relabelled as tetrahedron faces.  Derive mesh-faithful surface faces from
    # the audited tetrahedra and transfer each physical identity by its frozen
    # plane equation.
    geometry = study["geometry"]
    source_surface_counts: dict[str, int] = {}
    for name in ("Anode", "Cathode", "Sidewalls", "Junction"):
        group = groups[name]
        members = [
            element
            for element in source.elements
            if element.element_type == 2 and element.physical_tag == group.tag
        ]
        source_surface_counts[name] = len(members)
        for element in members:
            coordinates = [source.nodes[tag] for tag in element.node_tags]
            if name == "Anode" and not all(
                abs(value[0]) <= tolerance for value in coordinates
            ):
                raise Symmetry3DContractError("Anode physical group left x-min")
            if name == "Cathode" and not all(
                abs(value[0] - geometry["length_m"]) <= tolerance
                for value in coordinates
            ):
                raise Symmetry3DContractError("Cathode physical group left x-max")
            if name == "Junction" and not all(
                abs(value[0] - geometry["junction_x_m"]) <= tolerance
                for value in coordinates
            ):
                raise Symmetry3DContractError("Junction physical group left its plane")
            if name == "Sidewalls" and not all(
                abs(value[1]) <= tolerance
                or abs(value[1] - geometry["width_m"]) <= tolerance
                or abs(value[2]) <= tolerance
                or abs(value[2] - geometry["depth_m"]) <= tolerance
                for value in coordinates
            ):
                raise Symmetry3DContractError(
                    "Sidewalls physical group left its planes"
                )

    surface, _, surface_owners = exterior_surface(nodes, tetrahedra)
    boundary_ids = []
    for face in surface:
        coordinates = [nodes[index] for index in face]
        if all(abs(value[0]) <= tolerance for value in coordinates):
            name = "Anode"
        elif all(
            abs(value[0] - geometry["length_m"]) <= tolerance for value in coordinates
        ):
            name = "Cathode"
        elif all(
            abs(value[1]) <= tolerance
            or abs(value[1] - geometry["width_m"]) <= tolerance
            or abs(value[2]) <= tolerance
            or abs(value[2] - geometry["depth_m"]) <= tolerance
            for value in coordinates
        ):
            name = "Sidewalls"
        else:
            raise Symmetry3DContractError(
                "tetrahedron exterior face has no frozen physical boundary"
            )
        boundary_ids.append(groups[name].tag)
    surface_indices_by_tag: dict[int, list[int]] = {}
    for index, physical_tag in enumerate(boundary_ids):
        surface_indices_by_tag.setdefault(physical_tag, []).append(index)

    junction_group = groups["Junction"]
    face_owner_count: dict[tuple[int, int, int], int] = {}
    for tetrahedron in tetrahedra:
        for face in itertools.combinations(tetrahedron, 3):
            key = tuple(sorted(face))
            face_owner_count[key] = face_owner_count.get(key, 0) + 1
    interface_triangles = [
        list(key)
        for key, owner_count in sorted(face_owner_count.items())
        if owner_count == 2
        and all(
            abs(nodes[index][0] - geometry["junction_x_m"]) <= tolerance
            for index in key
        )
    ]
    if not interface_triangles:
        raise Symmetry3DContractError(
            "junction identity is not a conformal internal tetrahedron face"
        )
    expected_counts = {
        "Anode": mesh_spec["acceptance"]["anode_triangle_count"],
        "Cathode": mesh_spec["acceptance"]["cathode_triangle_count"],
        "Junction": mesh_spec["acceptance"]["junction_triangle_count"],
        "Sidewalls": mesh_spec["acceptance"]["sidewall_triangle_count"],
    }
    derived_counts = {
        "Anode": sum(value == groups["Anode"].tag for value in boundary_ids),
        "Cathode": sum(value == groups["Cathode"].tag for value in boundary_ids),
        "Junction": len(interface_triangles),
        "Sidewalls": sum(value == groups["Sidewalls"].tag for value in boundary_ids),
    }
    if source_surface_counts != expected_counts or derived_counts != expected_counts:
        raise Symmetry3DContractError(
            "physical-surface and tetrahedron-face counts do not match "
            "the mesh contract"
        )

    boundaries = []
    for name in ("Anode", "Cathode", "Sidewalls"):
        group = groups[name]
        boundaries.append(
            {
                "id": name.lower(),
                "name": name,
                "dimension": 2,
                "physical_tag": group.tag,
                "topology": "triangles",
                "topology_reference": "mesh.arrays.surface_triangles",
                "indices": surface_indices_by_tag[group.tag],
                "meaning": mesh_spec["physical_groups"][name]["meaning"],
            }
        )
    boundaries.append(
        {
            "id": "junction",
            "name": "Junction",
            "dimension": 2,
            "physical_tag": junction_group.tag,
            "topology": "triangles",
            "topology_reference": "mesh.arrays.interface_triangles",
            "indices": list(range(len(interface_triangles))),
            "meaning": mesh_spec["physical_groups"]["Junction"]["meaning"],
        }
    )
    topology = {
        "nodes": nodes,
        "edges": final_edges,
        "tetrahedra": tetrahedra,
        "element_edges": element_edges,
        "surface_triangles": surface,
        "surface_boundary_ids": boundary_ids,
        "surface_owner_tetrahedra": surface_owners,
        "interface_triangles": interface_triangles,
        "regions": [
            {
                "id": "bulk",
                "name": "Bulk",
                "dimension": 3,
                "physical_tag": bulk_tag,
                "topology": "tetrahedra",
                "topology_reference": "mesh.arrays.tetrahedra",
                "indices": list(range(len(tetrahedra))),
                "meaning": mesh_spec["physical_groups"]["Bulk"]["meaning"],
            }
        ],
        "boundaries": boundaries,
        "contacts": [
            {
                "id": "anode",
                "boundary_id": "anode",
                "position": "x-min",
                "outward_normal": [-1.0, 0.0, 0.0],
                "boundary_condition": "ideal-ohmic",
            },
            {
                "id": "cathode",
                "boundary_id": "cathode",
                "position": "x-max",
                "outward_normal": [1.0, 0.0, 0.0],
                "boundary_condition": "ideal-ohmic",
            },
        ],
        "orientation": {
            "tetrahedra": "positive-signed-six-volume-in-x-y-z",
            "edges": "DEVSIM-global-edge-node-0-to-node-1",
            "element_edges": "tetrahedron-major-six-local-edges-from-DEVSIM",
            "surface_triangles": "outward-from-owning-tetrahedron",
        },
    }
    mapping = {
        "source_index_by_internal": source_index_by_internal,
        "edge_position_by_index": edge_position_by_index,
    }
    return topology, mapping


def delete_device_and_mesh(devsim: Any) -> None:
    if DEVICE in devsim.get_device_list():
        devsim.delete_device(device=DEVICE)
    if MESH_NAME in devsim.get_mesh_list():
        devsim.delete_mesh(mesh=MESH_NAME)


def explicit_unit_conversions(study: dict[str, Any]) -> list[dict[str, Any]]:
    conversions = study["unit_boundary"]
    return [
        {
            "quantity": "coordinate",
            "adapter_input_unit": "m",
            "solver_native_unit": "cm",
            "input_to_native_factor": conversions["coordinate_m_to_cm_factor"],
        },
        {
            "quantity": "carrier-density-and-SRH-rate-density-factor",
            "solver_native_density_unit": "cm^-3",
            "bundle_density_unit": "m^-3",
            "native_to_bundle_factor": conversions[
                "node_density_per_cm3_to_per_m3_factor"
            ],
        },
        {
            "quantity": "electric-field",
            "solver_native_unit": "V/cm",
            "bundle_unit": "V/m",
            "native_to_bundle_factor": conversions[
                "electric_field_v_per_cm_to_v_per_m_factor"
            ],
        },
        {
            "quantity": "edge-and-element-edge-current-density",
            "solver_native_unit": "A/cm^2",
            "bundle_unit": "A/m^2",
            "native_to_bundle_factor": conversions[
                "current_density_a_per_cm2_to_a_per_m2_factor"
            ],
        },
        {
            "quantity": "contact-current-to-mean-current-density",
            "solver_native_unit": conversions["contact_current_native_unit"],
            "bundle_unit": "A/m^2",
            "contact_area_cm2": conversions["contact_area_cm2"],
            "formula": conversions["contact_mean_current_density_formula"],
        },
    ]


def edge_lengths_m(devsim: Any, mapping: dict[str, Any]) -> list[float]:
    return source_order_edge_values(
        devsim,
        "EdgeLength",
        mapping["edge_position_by_index"],
        1.0 / CM_PER_M,
    )


def topology_hash(topology: dict[str, Any]) -> str:
    return sha256_json(
        {
            key: topology[key]
            for key in (
                "nodes",
                "edges",
                "tetrahedra",
                "element_edges",
                "surface_triangles",
                "surface_boundary_ids",
                "surface_owner_tetrahedra",
                "interface_triangles",
                "regions",
                "boundaries",
            )
        }
    )


def mesh_byte_hash(path: Path) -> str:
    """Small compatibility alias used by producing-run manifests."""
    return sha256_bytes(path.read_bytes())
