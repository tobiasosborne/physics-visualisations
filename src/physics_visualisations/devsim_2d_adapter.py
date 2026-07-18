"""Thin DEVSIM/Gmsh adapter for the frozen 2D symmetry tracer.

Gmsh owns the mesh transformation and DEVSIM owns the semiconductor
discretisation, nonlinear solution, edge fluxes, and vector reconstruction.
This module owns only contract checks, the explicit SI/native-unit boundary,
topology mapping, and serialization into the dimension-aware field bundle.
"""

from __future__ import annotations

import contextlib
import copy
import io
import itertools
import math
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator

from .devsim_adapter import (
    CM_PER_M,
    SolverContractError,
    _create_equations,
    _enable_drift_diffusion,
    _jsonable,
    _set_material_and_doping,
    _solve,
    _solver_summary,
)
from .gmsh_mesh import ParsedMsh22, parse_msh22
from .io import load_json, sha256_bytes, sha256_json

ROOT = Path(__file__).resolve().parents[2]
BENCHMARK_SCHEMA_PATH = ROOT / "schemas" / "benchmark-2d-symmetry.schema.json"
BENCHMARK_V1_SCHEMA_PATH = ROOT / "schemas" / "benchmark-2d-symmetry-v1.schema.json"

DEVICE = "pn_junction_2d_symmetry_v0"
REGION = "silicon"
MESH_NAME = "pn_junction_2d_symmetry_v0_mesh"


class Symmetry2DContractError(SolverContractError):
    """The frozen 2D integration contract cannot be satisfied."""


def _root_path(relative: str) -> Path:
    path = (ROOT / relative).resolve()
    if not path.is_relative_to(ROOT):
        raise Symmetry2DContractError("contract path escapes the repository root")
    return path


def _require_json_hash(reference: dict[str, Any], path_key: str, hash_key: str) -> dict:
    path = _root_path(reference[path_key])
    value = load_json(path)
    observed = sha256_json(value)
    if observed != reference[hash_key]:
        raise Symmetry2DContractError(
            f"JSON hash mismatch for {reference[path_key]}: "
            f"expected {reference[hash_key]}, observed {observed}"
        )
    return value


def load_2d_benchmark(path: Path) -> tuple[dict[str, Any], str, dict, dict]:
    """Load the benchmark and every content-addressed upstream input."""
    revision = load_json(path)
    revision_hash = sha256_json(revision)
    if revision.get("schema_version") == "benchmark-2d-symmetry/v1":
        Draft202012Validator(load_json(BENCHMARK_V1_SCHEMA_PATH)).validate(revision)
        inherited = _require_json_hash(revision["supersedes"], "path", "sha256")
        Draft202012Validator(load_json(BENCHMARK_SCHEMA_PATH)).validate(inherited)
        benchmark = copy.deepcopy(inherited)
        benchmark["schema_version"] = revision["schema_version"]
        benchmark["id"] = revision["id"]
        benchmark["title"] = revision["title"]
        benchmark["purpose"] = revision["purpose"]
        benchmark["execution"]["canonical_command"] = revision["execution"][
            "canonical_command"
        ]
        benchmark["execution"]["output_dir"] = revision["execution"]["output_dir"]
        benchmark["validity_claim"] = revision["validity_claim"]
        benchmark["observable_definitions"]["horizontal_edge_transverse_symmetry"][
            "horizontal_definition"
        ] = revision["observable_correction"]["with"]
        benchmark["revision_provenance"] = {
            "revision_sha256": revision_hash,
            "supersedes": revision["supersedes"],
            "observable_correction": revision["observable_correction"],
        }
    else:
        benchmark = revision
        Draft202012Validator(load_json(BENCHMARK_SCHEMA_PATH)).validate(benchmark)

    base = _require_json_hash(benchmark["base_benchmark"], "path", "sha256")
    mesh_reference = benchmark["mesh_input"]
    mesh_spec = _require_json_hash(mesh_reference, "spec_path", "spec_sha256")
    mesh_manifest = _require_json_hash(
        mesh_reference, "manifest_path", "manifest_sha256"
    )
    one_d = benchmark["one_dimensional_reference"]
    _require_json_hash(one_d, "spec_path", "spec_sha256")
    one_d_bundle = _require_json_hash(one_d, "bundle_path", "bundle_sha256")

    msh_path = _root_path(mesh_reference["msh_path"])
    observed_msh_hash = sha256_bytes(msh_path.read_bytes())
    if observed_msh_hash != mesh_reference["msh_sha256"]:
        raise Symmetry2DContractError("immutable SI source mesh hash mismatch")
    if mesh_manifest["hashes"]["topology_sha256"] != mesh_reference["topology_sha256"]:
        raise Symmetry2DContractError("mesh-manifest topology hash mismatch")
    if mesh_manifest["status"] != "import-compatible":
        raise Symmetry2DContractError("source mesh seam is not import-compatible")
    if one_d_bundle["validation"]["status"] != one_d["validation_status"]:
        raise Symmetry2DContractError("1D reference bundle is not accepted")
    if one_d_bundle["hashes"]["mesh_sha256"] != one_d["mesh_sha256"]:
        raise Symmetry2DContractError("1D reference mesh hash mismatch")

    geometry = benchmark["geometry"]
    if geometry["length_m"] != base["geometry"]["length_m"]:
        raise Symmetry2DContractError("2D length differs from the base benchmark")
    if geometry["junction_position_m"] != base["geometry"]["junction_position_m"]:
        raise Symmetry2DContractError("2D junction differs from the base benchmark")
    if geometry["height_m"] != mesh_spec["geometry"]["height_m"]:
        raise Symmetry2DContractError("2D benchmark and mesh height differ")

    reference_states = {
        state["id"]: state["bias"]["anode_minus_cathode_v"]
        for state in one_d_bundle["states"]
    }
    benchmark_states = {
        state["id"]: state["anode_bias_v"] - state["cathode_bias_v"]
        for state in benchmark["bias_sweep"]["states"]
    }
    if benchmark_states != reference_states:
        raise Symmetry2DContractError("2D state set differs from the accepted 1D set")
    solve_order = benchmark["bias_sweep"]["solve_order_v"]
    maximum_step = benchmark["bias_sweep"]["maximum_continuation_step_v"]
    if any(
        abs(second - first) > maximum_step + 1e-15
        for first, second in zip(solve_order, solve_order[1:], strict=False)
    ):
        raise Symmetry2DContractError(
            "continuation path exceeds its frozen maximum step"
        )

    return benchmark, revision_hash, base, one_d_bundle


def create_solver_native_mesh(
    benchmark: dict[str, Any], destination: Path
) -> tuple[str, str]:
    """Use Gmsh to derive the centimetre-coordinate DEVSIM input mesh."""
    import gmsh

    required_version = "4.15.2"
    if gmsh.__version__ != required_version:
        raise Symmetry2DContractError(
            f"Gmsh {required_version} required; found {gmsh.__version__}"
        )
    source_path = _root_path(benchmark["mesh_input"]["msh_path"])
    destination.parent.mkdir(parents=True, exist_ok=True)
    captured = io.StringIO()
    with contextlib.redirect_stdout(captured), contextlib.redirect_stderr(captured):
        gmsh.initialize(["physics-vis-2d-native-mesh"], readConfigFiles=False)
        try:
            gmsh.option.setNumber("General.Terminal", 0)
            gmsh.option.setNumber("General.NumThreads", 1)
            gmsh.open(str(source_path))
            factor = benchmark["unit_boundary"]["coordinate_m_to_cm_factor"]
            gmsh.model.mesh.affineTransform(
                [factor, 0, 0, 0, 0, factor, 0, 0, 0, 0, factor, 0]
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
        benchmark,
    )
    return sha256_bytes(destination.read_bytes()), captured.getvalue()


def _assert_scaled_mesh_identity(
    source: ParsedMsh22,
    native: ParsedMsh22,
    benchmark: dict[str, Any],
) -> None:
    if source.physical_groups != native.physical_groups:
        raise Symmetry2DContractError("native mesh changed physical-group identity")
    factor = benchmark["unit_boundary"]["coordinate_m_to_cm_factor"]
    tolerance = benchmark["observable_definitions"]["coordinate_identity_tolerance_m"]

    source_coordinates = {
        _coordinate_key(coordinate, tolerance) for coordinate in source.nodes.values()
    }
    native_coordinates = {
        _coordinate_key(tuple(value / factor for value in coordinate), tolerance)
        for coordinate in native.nodes.values()
    }
    if source_coordinates != native_coordinates:
        raise Symmetry2DContractError("native mesh changed the scaled coordinate set")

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
                            tolerance,
                        )
                        for node_tag in element.node_tags
                    )
                ),
            )
            for element in mesh.elements
        }

    if canonical_elements(source, 1.0) != canonical_elements(native, factor):
        raise Symmetry2DContractError(
            "native mesh changed physical-group topology during unit conversion"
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
        raise Symmetry2DContractError(f"{label} is not exactly integer-valued")
    return result


def _coordinate_key(
    coordinate: tuple[float, float, float], tolerance: float
) -> tuple[int, int, int]:
    return tuple(int(round(value / tolerance)) for value in coordinate)


def _map_devsim_nodes_to_source(
    devsim: Any,
    source: ParsedMsh22,
    benchmark: dict[str, Any],
) -> tuple[list[int], list[list[float]]]:
    tolerance = benchmark["observable_definitions"]["coordinate_identity_tolerance_m"]
    factor = benchmark["unit_boundary"]["coordinate_m_to_cm_factor"]
    source_tags = sorted(source.nodes)
    source_index_by_tag = {tag: index for index, tag in enumerate(source_tags)}
    source_by_key: dict[tuple[int, int, int], list[int]] = {}
    for tag in source_tags:
        source_by_key.setdefault(
            _coordinate_key(source.nodes[tag], tolerance), []
        ).append(tag)

    x_values = _node_model_values(devsim, "x")
    y_values = _node_model_values(devsim, "y")
    z_values = _node_model_values(devsim, "z")
    internal_values = _integer_values(
        _node_model_values(devsim, "node_index"), "node_index"
    )
    if set(internal_values) != set(range(len(source_tags))):
        raise Symmetry2DContractError("DEVSIM node_index is not a contiguous bijection")

    source_index_by_internal = [-1] * len(source_tags)
    used_tags: set[int] = set()
    for position, internal_index in enumerate(internal_values):
        coordinate = (
            x_values[position] / factor,
            y_values[position] / factor,
            z_values[position] / factor,
        )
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
            if tag not in used_tags
            and max(
                abs(first - second)
                for first, second in zip(coordinate, source.nodes[tag], strict=True)
            )
            <= tolerance
        ]
        if len(candidates) != 1:
            raise Symmetry2DContractError(
                "DEVSIM/source node mapping is not unique for internal node "
                f"{internal_index}"
            )
        tag = candidates[0]
        used_tags.add(tag)
        source_index_by_internal[internal_index] = source_index_by_tag[tag]

    if -1 in source_index_by_internal or len(used_tags) != len(source_tags):
        raise Symmetry2DContractError("DEVSIM/source node mapping is incomplete")
    nodes = [list(source.nodes[tag]) for tag in source_tags]
    return source_index_by_internal, nodes


def _source_order_node_values(
    devsim: Any, name: str, source_index_by_internal: list[int], factor: float
) -> list[float]:
    raw = _node_model_values(devsim, name)
    internal_values = _integer_values(
        _node_model_values(devsim, "node_index"), "node_index"
    )
    result = [math.nan] * len(raw)
    for position, internal_index in enumerate(internal_values):
        result[source_index_by_internal[internal_index]] = raw[position] * factor
    if any(not math.isfinite(value) for value in result):
        raise Symmetry2DContractError(f"non-finite or missing node field {name}")
    return result


def _extract_topology(
    devsim: Any,
    source: ParsedMsh22,
    mesh_spec: dict[str, Any],
    benchmark: dict[str, Any],
) -> tuple[dict[str, Any], dict[str, Any]]:
    source_index_by_internal, nodes = _map_devsim_nodes_to_source(
        devsim, source, benchmark
    )
    devsim.edge_from_node_model(device=DEVICE, region=REGION, node_model="node_index")
    edge_indices = _integer_values(
        _edge_model_values(devsim, "edge_index"), "edge_index"
    )
    if set(edge_indices) != set(range(len(edge_indices))):
        raise Symmetry2DContractError("DEVSIM edge_index is not a contiguous bijection")
    edge_n0_internal = _integer_values(
        _edge_model_values(devsim, "node_index@n0"), "edge node 0"
    )
    edge_n1_internal = _integer_values(
        _edge_model_values(devsim, "node_index@n1"), "edge node 1"
    )
    edges: list[list[int] | None] = [None] * len(edge_indices)
    edge_position_by_index = [-1] * len(edge_indices)
    for position, edge_index in enumerate(edge_indices):
        edges[edge_index] = [
            source_index_by_internal[edge_n0_internal[position]],
            source_index_by_internal[edge_n1_internal[position]],
        ]
        edge_position_by_index[edge_index] = position
    if any(edge is None for edge in edges):
        raise Symmetry2DContractError("DEVSIM edge topology is incomplete")
    final_edges = [edge for edge in edges if edge is not None]

    internal_triangles = devsim.get_element_node_list(device=DEVICE, region=REGION)
    triangles = [
        [source_index_by_internal[int(node)] for node in triangle]
        for triangle in internal_triangles
    ]
    for triangle in triangles:
        first, second, third = (nodes[index] for index in triangle)
        signed_double_area = (second[0] - first[0]) * (third[1] - first[1]) - (
            third[0] - first[0]
        ) * (second[1] - first[1])
        if signed_double_area == 0.0:
            raise Symmetry2DContractError("DEVSIM returned a degenerate triangle")
        if signed_double_area < 0.0:
            triangle[1], triangle[2] = triangle[2], triangle[1]

    source_tags = sorted(source.nodes)
    source_index_by_tag = {tag: index for index, tag in enumerate(source_tags)}
    bulk_tag = mesh_spec["physical_groups"]["Bulk"]["tag"]
    source_triangles = {
        tuple(sorted(source_index_by_tag[tag] for tag in element.node_tags))
        for element in source.elements
        if element.element_type == 2 and element.physical_tag == bulk_tag
    }
    devsim_triangles = {tuple(sorted(triangle)) for triangle in triangles}
    if source_triangles != devsim_triangles:
        raise Symmetry2DContractError(
            "DEVSIM triangle topology differs from the SI mesh"
        )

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
    if len(flat_element_edges) != 3 * len(triangles):
        raise Symmetry2DContractError("2D element-edge mapping is not triangle-major")
    element_edges = [
        flat_element_edges[index : index + 3]
        for index in range(0, len(flat_element_edges), 3)
    ]
    for triangle, local_edges in zip(triangles, element_edges, strict=True):
        triangle_nodes = set(triangle)
        edge_pairs = {tuple(sorted(final_edges[index])) for index in local_edges}
        expected_pairs = {
            tuple(sorted(pair)) for pair in itertools.combinations(triangle_nodes, 2)
        }
        if edge_pairs != expected_pairs:
            raise Symmetry2DContractError(
                "element-edge mapping does not match triangle nodes"
            )

    edge_by_pair = {
        tuple(sorted(edge)): index for index, edge in enumerate(final_edges)
    }
    groups = {group.name: group for group in source.physical_groups}
    boundaries = []
    for name in ("Anode", "Cathode", "Junction", "Sidewalls"):
        group = groups[name]
        indices = []
        for element in source.elements:
            if element.element_type != 1 or element.physical_tag != group.tag:
                continue
            pair = tuple(sorted(source_index_by_tag[tag] for tag in element.node_tags))
            try:
                indices.append(edge_by_pair[pair])
            except KeyError as error:
                raise Symmetry2DContractError(
                    f"source boundary {name} is missing from DEVSIM edges"
                ) from error
        expected = mesh_spec["physical_groups"][name]
        boundaries.append(
            {
                "id": name.lower(),
                "name": name,
                "dimension": 1,
                "physical_tag": group.tag,
                "topology": "edges",
                "indices": sorted(indices),
                "meaning": expected["meaning"],
            }
        )

    mesh = {
        "dimension": 2,
        "coordinate_unit": "m",
        "axes": ["x", "y"],
        "nodes": nodes,
        "topology": {
            "edges": final_edges,
            "triangles": triangles,
            "tetrahedra": [],
            "element_edges": element_edges,
        },
        "regions": [
            {
                "id": "bulk",
                "name": "Bulk",
                "dimension": 2,
                "physical_tag": bulk_tag,
                "topology": "triangles",
                "indices": list(range(len(triangles))),
                "meaning": mesh_spec["physical_groups"]["Bulk"]["meaning"],
            }
        ],
        "boundaries": boundaries,
        "contacts": [
            {
                "id": "anode",
                "boundary_id": "anode",
                "position": "x-min",
                "outward_normal": [-1.0, 0.0],
                "boundary_condition": "ideal-ohmic",
            },
            {
                "id": "cathode",
                "boundary_id": "cathode",
                "position": "x-max",
                "outward_normal": [1.0, 0.0],
                "boundary_condition": "ideal-ohmic",
            },
        ],
        "orientation": {
            "triangles": "counterclockwise-positive-x-y",
            "edges": "DEVSIM-global-edge-node-0-to-node-1",
            "element_edges": "triangle-major-three-local-edges-from-DEVSIM",
        },
        "source": {
            "mesh_id": benchmark["mesh_input"]["id"],
            "format": "Gmsh MSH 2.2 ASCII",
            "coordinate_unit": "m",
            "msh_sha256": benchmark["mesh_input"]["msh_sha256"],
            "topology_sha256": benchmark["mesh_input"]["topology_sha256"],
        },
    }
    mapping = {
        "source_index_by_internal": source_index_by_internal,
        "edge_position_by_index": edge_position_by_index,
        "edge_indices": edge_indices,
    }
    return mesh, mapping


def _scalar_field(
    name: str,
    symbol: str,
    association: str,
    topology_reference: str,
    unit: str,
    values: list[float],
    source_operation: str,
    orientation: str,
    display_transform: str = "linear",
) -> dict[str, Any]:
    if not values or any(not math.isfinite(value) for value in values):
        raise Symmetry2DContractError(f"field {name} is empty or non-finite")
    return {
        "name": name,
        "symbol": symbol,
        "association": association,
        "topology_reference": topology_reference,
        "component_names": ["value" if association == "node" else "tangent"],
        "unit": unit,
        "basis_order": 1 if association == "node" else 0,
        "value_type": "float64",
        "value_count": len(values),
        "values": values,
        "component_min": [min(values)],
        "component_max": [max(values)],
        "source_operation": source_operation,
        "orientation": orientation,
        "display_transform": display_transform,
    }


def _vector_field(
    name: str,
    symbol: str,
    unit: str,
    x_values: list[float],
    y_values: list[float],
    source_operation: str,
) -> dict[str, Any]:
    if len(x_values) != len(y_values) or not x_values:
        raise Symmetry2DContractError(
            f"vector field {name} has inconsistent components"
        )
    if any(not math.isfinite(value) for value in [*x_values, *y_values]):
        raise Symmetry2DContractError(f"vector field {name} is non-finite")
    return {
        "name": name,
        "symbol": symbol,
        "association": "element-edge",
        "topology_reference": "mesh.topology.element_edges",
        "component_names": ["x", "y"],
        "unit": unit,
        "basis_order": 0,
        "value_type": "float64",
        "value_count": len(x_values),
        "values": [[x, y] for x, y in zip(x_values, y_values, strict=True)],
        "component_min": [min(x_values), min(y_values)],
        "component_max": [max(x_values), max(y_values)],
        "source_operation": source_operation,
        "orientation": (
            "Cartesian +x,+y; one reconstructed sample per triangle local edge"
        ),
        "display_transform": "signed-log10",
    }


def _source_order_edge_values(
    devsim: Any, name: str, mapping: dict[str, Any], factor: float
) -> list[float]:
    raw = _edge_model_values(devsim, name)
    result = [math.nan] * len(raw)
    for edge_index, position in enumerate(mapping["edge_position_by_index"]):
        result[edge_index] = raw[position] * factor
    if any(not math.isfinite(value) for value in result):
        raise Symmetry2DContractError(f"non-finite or missing edge field {name}")
    return result


def _extract_state(
    devsim: Any,
    base: dict[str, Any],
    benchmark: dict[str, Any],
    state_spec: dict[str, Any],
    solve_info: dict[str, Any],
    mesh: dict[str, Any],
    mapping: dict[str, Any],
) -> dict[str, Any]:
    source_index_by_internal = mapping["source_index_by_internal"]
    node_factor = benchmark["unit_boundary"]["node_density_per_cm3_to_per_m3_factor"]
    electric_factor = benchmark["unit_boundary"][
        "electric_field_v_per_cm_to_v_per_m_factor"
    ]
    current_factor = benchmark["unit_boundary"][
        "current_density_a_per_cm2_to_a_per_m2_factor"
    ]
    node_fields = {
        "electron_density": _scalar_field(
            "electron density",
            "n",
            "node",
            "mesh.nodes",
            "m^-3",
            _source_order_node_values(
                devsim, "Electrons", source_index_by_internal, node_factor
            ),
            "DEVSIM Electrons node model; explicit cm^-3 to m^-3 conversion",
            "scalar",
            "log10",
        ),
        "hole_density": _scalar_field(
            "hole density",
            "p",
            "node",
            "mesh.nodes",
            "m^-3",
            _source_order_node_values(
                devsim, "Holes", source_index_by_internal, node_factor
            ),
            "DEVSIM Holes node model; explicit cm^-3 to m^-3 conversion",
            "scalar",
            "log10",
        ),
        "net_doping": _scalar_field(
            "net doping",
            "N_D-N_A",
            "node",
            "mesh.nodes",
            "m^-3",
            _source_order_node_values(
                devsim, "NetDoping", source_index_by_internal, node_factor
            ),
            "DEVSIM NetDoping node model; explicit cm^-3 to m^-3 conversion",
            "scalar",
            "signed-log10",
        ),
        "charge_density": _scalar_field(
            "space charge density",
            "rho",
            "node",
            "mesh.nodes",
            "C/m^3",
            _source_order_node_values(
                devsim, "ChargeDensity", source_index_by_internal, node_factor
            ),
            (
                "DEVSIM ElectronCharge*(Holes-Electrons+NetDoping) node model; "
                "explicit C/cm^3 to C/m^3 conversion"
            ),
            "scalar",
            "signed-log10",
        ),
        "potential": _scalar_field(
            "electrostatic potential",
            "psi",
            "node",
            "mesh.nodes",
            "V",
            _source_order_node_values(
                devsim, "Potential", source_index_by_internal, 1.0
            ),
            "DEVSIM Potential node solution; volts unchanged",
            "scalar",
        ),
        "srh_recombination_rate": _scalar_field(
            "Shockley-Read-Hall recombination rate",
            "U_SRH",
            "node",
            "mesh.nodes",
            "m^-3*s^-1",
            _source_order_node_values(
                devsim, "USRH", source_index_by_internal, node_factor
            ),
            "DEVSIM USRH node model; explicit cm^-3*s^-1 to m^-3*s^-1 conversion",
            "scalar",
            "signed-log10",
        ),
    }

    raw_edge_specs = {
        "electric_field_edge_projection": (
            "electric field edge projection",
            "E_t",
            "ElectricField",
            "V/m",
            electric_factor,
        ),
        "electron_current_density_edge_projection": (
            "conventional electron current-density edge projection",
            "J_n,t",
            "ElectronCurrent",
            "A/m^2",
            current_factor,
        ),
        "hole_current_density_edge_projection": (
            "conventional hole current-density edge projection",
            "J_p,t",
            "HoleCurrent",
            "A/m^2",
            current_factor,
        ),
        "total_current_density_edge_projection": (
            "total conventional current-density edge projection",
            "J_t",
            "TotalCurrent",
            "A/m^2",
            current_factor,
        ),
    }
    edge_fields = {}
    for key, (name, symbol, devsim_name, unit, factor) in raw_edge_specs.items():
        edge_fields[key] = _scalar_field(
            name,
            symbol,
            "edge",
            "mesh.topology.edges",
            unit,
            _source_order_edge_values(devsim, devsim_name, mapping, factor),
            f"raw DEVSIM {devsim_name} edge model; explicit native-to-SI conversion",
            "signed projection from DEVSIM edge node 0 to node 1",
            "signed-log10",
        )

    vector_specs = {
        "electric_field": (
            "electric field",
            "E",
            "ElectricField",
            "V/m",
            electric_factor,
        ),
        "electron_current_density": (
            "conventional electron current density",
            "J_n",
            "ElectronCurrent",
            "A/m^2",
            current_factor,
        ),
        "hole_current_density": (
            "conventional hole current density",
            "J_p",
            "HoleCurrent",
            "A/m^2",
            current_factor,
        ),
        "total_current_density": (
            "total conventional current density",
            "J",
            "TotalCurrent",
            "A/m^2",
            current_factor,
        ),
    }
    vector_fields = {}
    for key, (name, symbol, devsim_name, unit, factor) in vector_specs.items():
        x_values = [
            value * factor
            for value in _element_model_values(devsim, f"{devsim_name}_x")
        ]
        y_values = [
            value * factor
            for value in _element_model_values(devsim, f"{devsim_name}_y")
        ]
        vector_fields[key] = _vector_field(
            name,
            symbol,
            unit,
            x_values,
            y_values,
            (
                f"DEVSIM element_from_edge_model({devsim_name}); "
                "explicit native-to-SI conversion"
            ),
        )

    contact_height_cm = benchmark["unit_boundary"]["contact_height_cm"]
    terminals = {}
    for contact, outward_normal_sign in (("anode", -1), ("cathode", 1)):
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
        electron = native_electron / contact_height_cm * current_factor
        hole = native_hole / contact_height_cm * current_factor
        terminals[contact] = {
            "electron_current_density_a_per_m2": electron,
            "hole_current_density_a_per_m2": hole,
            "total_current_density_a_per_m2": electron + hole,
            "outward_normal_sign": outward_normal_sign,
            "integration": (
                "DEVSIM integrated contact current per centimetre out-of-plane "
                "depth divided by the 1e-4 cm contact height, then A/cm^2 "
                "converted to A/m^2"
            ),
        }

    unitx = _source_order_edge_values(devsim, "unitx", mapping, 1.0)
    unity = _source_order_edge_values(devsim, "unity", mapping, 1.0)
    edge_lengths_m = _source_order_edge_values(
        devsim, "EdgeLength", mapping, 1.0 / CM_PER_M
    )
    if len(unitx) != len(mesh["topology"]["edges"]):
        raise Symmetry2DContractError("edge geometry diagnostics do not match topology")
    diagnostics = {
        "edge_unit_vectors": [
            [x_value, y_value] for x_value, y_value in zip(unitx, unity, strict=True)
        ],
        "edge_lengths_m": edge_lengths_m,
    }
    return {
        "id": state_spec["id"],
        "bias": {
            "anode_v": state_spec["anode_bias_v"],
            "cathode_v": state_spec["cathode_bias_v"],
            "anode_minus_cathode_v": state_spec["anode_bias_v"]
            - state_spec["cathode_bias_v"],
        },
        "solver": _solver_summary(solve_info),
        "fields": {**node_fields, **edge_fields, **vector_fields},
        "terminals": terminals,
        "diagnostics": diagnostics,
    }


def run_devsim_2d(
    benchmark: dict[str, Any],
    benchmark_sha256: str,
    base: dict[str, Any],
    solver_mesh_path: Path,
    solver_mesh_sha256: str,
    log_path: Path,
) -> dict[str, Any]:
    """Run the frozen continuation path and return a pending v1 bundle."""
    captured = io.StringIO()
    try:
        with contextlib.redirect_stdout(captured), contextlib.redirect_stderr(captured):
            import devsim
            from devsim.python_packages import model_create, simple_physics

            solver_info = devsim.get_parameter(name="info")
            required_version = benchmark["solver"]["required_version"]
            if solver_info["version"] != required_version:
                raise Symmetry2DContractError(
                    f"DEVSIM {required_version} required; found "
                    f"{solver_info['version']}"
                )
            if not solver_info.get("extended_precision", False):
                raise Symmetry2DContractError("DEVSIM extended precision is required")
            for parameter in ("extended_solver", "extended_model", "extended_equation"):
                devsim.set_parameter(name=parameter, value=True)

            devsim.create_gmsh_mesh(mesh=MESH_NAME, file=str(solver_mesh_path))
            devsim.add_gmsh_region(
                mesh=MESH_NAME,
                gmsh_name="Bulk",
                region=REGION,
                material="Si",
            )
            devsim.add_gmsh_contact(
                mesh=MESH_NAME,
                gmsh_name="Anode",
                region=REGION,
                name="anode",
                material="metal",
            )
            devsim.add_gmsh_contact(
                mesh=MESH_NAME,
                gmsh_name="Cathode",
                region=REGION,
                name="cathode",
                material="metal",
            )
            devsim.finalize_mesh(mesh=MESH_NAME)
            devsim.create_device(mesh=MESH_NAME, device=DEVICE)

            source_mesh = parse_msh22(_root_path(benchmark["mesh_input"]["msh_path"]))
            mesh_spec = load_json(_root_path(benchmark["mesh_input"]["spec_path"]))
            mesh, mapping = _extract_topology(devsim, source_mesh, mesh_spec, benchmark)
            _set_material_and_doping(
                devsim, model_create, simple_physics, base, DEVICE, REGION
            )
            _create_equations(
                devsim, model_create, simple_physics, base, DEVICE, REGION
            )
            potential_info = _solve(devsim, benchmark["solver"]["potential_solve"])
            _enable_drift_diffusion(
                devsim, model_create, simple_physics, DEVICE, REGION
            )
            model_create.CreateNodeModel(
                DEVICE,
                REGION,
                "ChargeDensity",
                "ElectronCharge*(Holes-Electrons+NetDoping)",
            )
            model_create.CreateEdgeModel(
                DEVICE, REGION, "TotalCurrent", "ElectronCurrent+HoleCurrent"
            )
            for edge_model in (
                "ElectricField",
                "ElectronCurrent",
                "HoleCurrent",
                "TotalCurrent",
            ):
                devsim.element_from_edge_model(
                    device=DEVICE, region=REGION, edge_model=edge_model
                )

            state_specs_by_bias = {
                state["anode_bias_v"]: state
                for state in benchmark["bias_sweep"]["states"]
            }
            state_by_bias: dict[float, dict[str, Any]] = {}
            for bias in benchmark["bias_sweep"]["solve_order_v"]:
                devsim.set_parameter(device=DEVICE, name="anode_bias", value=bias)
                devsim.set_parameter(device=DEVICE, name="cathode_bias", value=0.0)
                solve_info = _solve(
                    devsim, benchmark["solver"]["drift_diffusion_solve"]
                )
                if bias in state_specs_by_bias:
                    state_by_bias[bias] = _extract_state(
                        devsim,
                        base,
                        benchmark,
                        state_specs_by_bias[bias],
                        solve_info,
                        mesh,
                        mapping,
                    )

            states = [
                state_by_bias[state["anode_bias_v"]]
                for state in benchmark["bias_sweep"]["states"]
            ]
            bundle = _build_bundle(
                benchmark,
                benchmark_sha256,
                base,
                _jsonable(solver_info),
                _solver_summary(potential_info),
                solver_mesh_sha256,
                mesh,
                states,
            )
    except Exception:
        log_path.parent.mkdir(parents=True, exist_ok=True)
        log_path.write_text(captured.getvalue(), encoding="utf-8")
        raise
    log_path.parent.mkdir(parents=True, exist_ok=True)
    log_path.write_text(captured.getvalue(), encoding="utf-8")
    return bundle


def _build_bundle(
    benchmark: dict[str, Any],
    benchmark_sha256: str,
    base: dict[str, Any],
    solver_info: dict[str, Any],
    potential_solve: dict[str, Any],
    solver_mesh_sha256: str,
    mesh: dict[str, Any],
    states: list[dict[str, Any]],
) -> dict[str, Any]:
    conversions = benchmark["unit_boundary"]
    return {
        "$schema": "../../schemas/field-bundle-v1.schema.json",
        "schema_version": "field-bundle/v1",
        "benchmark": {
            "id": benchmark["id"],
            "schema_version": benchmark["schema_version"],
            "sha256": benchmark_sha256,
        },
        "provenance": {
            "producer": "physics-visualisations",
            "canonical_command": benchmark["execution"]["canonical_command"],
            "solver": {
                "name": "DEVSIM",
                "version": solver_info["version"],
                "license": solver_info["license"],
                "website": solver_info["website"],
                "direct_solver": solver_info["direct_solver"],
                "math_libraries": solver_info["math_libraries"],
                "numeric_precision": "extended",
                "export_value_type": "float64",
                "potential_solve": potential_solve,
            },
            "mesh_generator": {
                "name": "Gmsh",
                "version": "4.15.2",
                "license": "GPL-2.0-or-later with Gmsh linking exception",
                "operation": (
                    "affine SI-metre to DEVSIM-centimetre coordinate transform only"
                ),
            },
            "sources": {
                "two_dimensional_benchmark_revision": benchmark.get(
                    "revision_provenance",
                    {"revision_sha256": benchmark_sha256},
                ),
                "base_benchmark": benchmark["base_benchmark"],
                "mesh_input": benchmark["mesh_input"],
                "one_dimensional_reference": benchmark["one_dimensional_reference"],
            },
            "unit_conversions": [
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
                    "quantity": "edge-current-density",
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
                    "contact_height_cm": conversions["contact_height_cm"],
                    "formula": conversions["contact_mean_current_density_formula"],
                },
            ],
        },
        "model": {
            "dimension": 2,
            "temperature_k": base["material"]["temperature_k"],
            "statistics": base["physics"]["statistics"],
            "transport": base["physics"]["transport"],
            "flux_discretisation": base["physics"]["flux_discretisation"],
            "recombination": base["physics"]["recombination"],
            "material": base["material"],
            "doping": base["doping"],
            "contacts": base["contacts"],
            "sidewalls": benchmark["geometry"]["sidewalls"],
            "validity_claim": benchmark["validity_claim"],
        },
        "mesh": mesh,
        "states": states,
        "validation": {
            "status": "pending",
            "claim_level": "tracer-only",
            "report_sha256": None,
            "gates": [],
            "warnings": [],
        },
        "hashes": {
            "source_mesh_si_sha256": benchmark["mesh_input"]["msh_sha256"],
            "solver_mesh_native_sha256": solver_mesh_sha256,
            "topology_sha256": sha256_json(
                {
                    "topology": mesh["topology"],
                    "regions": mesh["regions"],
                    "boundaries": mesh["boundaries"],
                }
            ),
            "state_data_sha256": sha256_json(states),
        },
        "limitations": benchmark["limitations"],
    }
