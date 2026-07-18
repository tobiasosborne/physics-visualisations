from __future__ import annotations

import copy
import json
import math
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator

from physics_visualisations.io import load_json, sha256_bytes, sha256_json, write_json
from physics_visualisations.scalable_bundle import (
    FIELD_CONTRACT,
    BinaryChunkBuilder,
    ScalableBundleContractError,
    compact_surface,
    conformal_cut_plane,
    encode_coordinates_float32,
    encode_float32,
    exterior_surface,
    read_array,
    validate_bundle_index,
    write_bundle_index,
)

ROOT = Path(__file__).resolve().parents[1]
STUDY_PATH = ROOT / "benchmarks" / "pn-junction-3d-symmetry-study-v0.json"
STUDY_SCHEMA_PATH = ROOT / "schemas" / "benchmark-3d-symmetry-study.schema.json"


def _flatten(values: list[list[int | float]]) -> list[int | float]:
    return [value for row in values for value in row]


def _field_metadata(
    key: str,
    analysis: dict,
    values: list[float],
    render_builder: BinaryChunkBuilder,
    surface_nodes: list[int],
    cut_nodes: list[int],
) -> dict:
    association, unit, basis_order, components = FIELD_CONTRACT[key]
    if len(components) == 1:
        component_values = [values]
    else:
        component_values = [values[index::3] for index in range(3)]
    render = None
    if association == "node":
        surface_values = [values[index] for index in surface_nodes]
        cut_values = [values[index] for index in cut_nodes]
        converted = encode_float32([*surface_values, *cut_values], 1e-30)
        surface = render_builder.add(
            f"{key}-surface", "float32-le", [len(surface_values)], surface_values
        )
        cut = render_builder.add(
            f"{key}-cut", "float32-le", [len(cut_values)], cut_values
        )
        render = {
            "chunk_path": "",
            "surface": surface,
            "cut_planes": {"centre-y": cut},
            "conversion": {
                "value_type": "float32-le",
                "maximum_abs_reconstruction_error": converted.maximum_abs_error,
                "maximum_floor_relative_reconstruction_error": (
                    converted.maximum_floor_relative_error
                ),
                "relative_floor": 1e-30,
                "relative_threshold": 2e-7,
                "analysis_values_authoritative": True,
            },
        }
    return {
        "name": key.replace("_", " "),
        "symbol": key,
        "association": association,
        "topology_reference": {
            "node": "mesh.arrays.nodes",
            "edge": "mesh.arrays.edges",
            "element-edge": "mesh.arrays.element_edges",
        }[association],
        "component_names": list(components),
        "unit": unit,
        "basis_order": basis_order,
        "analysis": analysis,
        "component_min": [min(component) for component in component_values],
        "component_max": [max(component) for component in component_values],
        "source_operation": "test fixture preserving declared association",
        "orientation": "scalar" if association == "node" else "declared topology",
        "display_transform": (
            "log10"
            if key in {"electron_density", "hole_density"}
            else "signed-log10"
            if "current" in key or key in {"charge_density", "net_doping"}
            else "linear"
        ),
        "render": render,
    }


def _build_fixture(root: Path) -> Path:
    nodes = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ]
    edges = [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]
    tetrahedra = [[0, 1, 2, 3]]
    element_edges = [[0, 1, 2, 3, 4, 5]]
    surface, boundary_ids, owners = exterior_surface(nodes, tetrahedra)
    surface_nodes, surface_local = compact_surface(surface)
    cut_nodes, cut_triangles = conformal_cut_plane(
        nodes, tetrahedra, axis=1, position=0.0, tolerance=1e-15
    )

    mesh_builder = BinaryChunkBuilder()
    mesh_arrays = {
        "nodes": mesh_builder.add("nodes", "float64-le", [4, 3], _flatten(nodes)),
        "edges": mesh_builder.add("edges", "uint32-le", [6, 2], _flatten(edges)),
        "tetrahedra": mesh_builder.add(
            "tetrahedra", "uint32-le", [1, 4], _flatten(tetrahedra)
        ),
        "element_edges": mesh_builder.add(
            "element-edges", "uint32-le", [1, 6], _flatten(element_edges)
        ),
        "surface_triangles": mesh_builder.add(
            "surface-triangles", "uint32-le", [4, 3], _flatten(surface)
        ),
        "surface_boundary_ids": mesh_builder.add(
            "surface-boundary-ids", "uint32-le", [4], boundary_ids
        ),
        "surface_owner_tetrahedra": mesh_builder.add(
            "surface-owner-tetrahedra", "uint32-le", [4], owners
        ),
        "interface_triangles": mesh_builder.add(
            "interface-triangles", "uint32-le", [1, 3], [0, 1, 2]
        ),
    }
    region_indices = mesh_builder.add("bulk-indices", "uint32-le", [1], [0])
    boundary_indices = [
        mesh_builder.add(f"boundary-{index}", "uint32-le", [1], [index])
        for index in range(4)
    ]
    mesh_chunk = mesh_builder.write(root, "chunks/mesh-analysis.bin")

    origin, scale, encoded_coordinates, coordinate_error = encode_coordinates_float32(
        nodes
    )
    render_mesh_builder = BinaryChunkBuilder()
    surface_global = render_mesh_builder.add(
        "surface-global-nodes", "uint32-le", [4], surface_nodes
    )
    surface_coordinates = render_mesh_builder.add(
        "surface-coordinates",
        "float32-le",
        [4, 3],
        [
            encoded_coordinates[3 * node + component]
            for node in surface_nodes
            for component in range(3)
        ],
    )
    surface_triangles = render_mesh_builder.add(
        "surface-local-triangles", "uint32-le", [4, 3], _flatten(surface_local)
    )
    cut_global = render_mesh_builder.add(
        "cut-global-nodes", "uint32-le", [3], cut_nodes
    )
    cut_coordinates = render_mesh_builder.add(
        "cut-coordinates",
        "float32-le",
        [3, 3],
        [
            encoded_coordinates[3 * node + component]
            for node in cut_nodes
            for component in range(3)
        ],
    )
    cut_triangles_array = render_mesh_builder.add(
        "cut-triangles", "uint32-le", [1, 3], _flatten(cut_triangles)
    )
    render_mesh_chunk = render_mesh_builder.write(root, "chunks/mesh-render.bin")

    states = []
    for state_index, (state_id, bias) in enumerate(
        (("equilibrium", 0.0), ("forward-0p1V", 0.1))
    ):
        analysis_builder = BinaryChunkBuilder()
        render_builder = BinaryChunkBuilder()
        fields = {}
        for field_index, key in enumerate(FIELD_CONTRACT):
            association, _, _, components = FIELD_CONTRACT[key]
            count = {"node": 4, "edge": 6, "element-edge": 6}[association]
            shape = [count] if len(components) == 1 else [count, 3]
            values = [
                float(1 + state_index + field_index + value_index)
                for value_index in range(math.prod(shape))
            ]
            analysis = analysis_builder.add(key, "float64-le", shape, values)
            fields[key] = _field_metadata(
                key,
                analysis,
                values,
                render_builder,
                surface_nodes,
                cut_nodes,
            )
        analysis_chunk = analysis_builder.write(root, f"states/{state_id}.analysis.bin")
        render_chunk = render_builder.write(root, f"states/{state_id}.render.bin")
        for field in fields.values():
            if field["render"] is not None:
                field["render"]["chunk_path"] = render_chunk["path"]
        states.append(
            {
                "id": state_id,
                "bias": {
                    "anode_v": bias,
                    "cathode_v": 0.0,
                    "anode_minus_cathode_v": bias,
                },
                "solver": {"status": "converged", "precision": "extended"},
                "analysis_chunk": analysis_chunk,
                "render_chunk": render_chunk,
                "fields": fields,
                "terminals": {"anode": {}, "cathode": {}},
                "diagnostics": {},
            }
        )

    boundaries = [
        {
            "id": f"boundary-{index}",
            "name": f"Boundary {index}",
            "dimension": 2,
            "physical_tag": index + 1,
            "topology": "triangles",
            "topology_reference": "mesh.arrays.surface_triangles",
            "indices": boundary_indices[index],
            "meaning": "test boundary",
        }
        for index in range(4)
    ]
    index = {
        "$schema": "../../schemas/field-bundle-index.schema.json",
        "schema_version": "field-bundle-index/v0",
        "benchmark": {
            "id": "fixture",
            "schema_version": "fixture/v0",
            "sha256": "0" * 64,
        },
        "provenance": {
            "producer": "physics-visualisations",
            "canonical_command": "pytest fixture",
            "solver": {"name": "fixture"},
            "mesh_generator": {"name": "fixture"},
            "sources": {},
            "unit_conversions": [{"id": index} for index in range(4)],
        },
        "model": {"dimension": 3},
        "mesh": {
            "dimension": 3,
            "coordinate_unit": "m",
            "axes": ["x", "y", "z"],
            "counts": {
                "nodes": 4,
                "edges": 6,
                "tetrahedra": 1,
                "element_edges": 6,
                "surface_triangles": 4,
                "interface_triangles": 1,
            },
            "analysis_chunk": mesh_chunk,
            "arrays": mesh_arrays,
            "regions": [
                {
                    "id": "bulk",
                    "name": "Bulk",
                    "dimension": 3,
                    "physical_tag": 1,
                    "topology": "tetrahedra",
                    "topology_reference": "mesh.arrays.tetrahedra",
                    "indices": region_indices,
                    "meaning": "test bulk",
                }
            ],
            "boundaries": boundaries,
            "contacts": [{"id": "anode"}, {"id": "cathode"}],
            "orientation": {"tetrahedra": "positive"},
            "source": {"mesh": "fixture"},
            "render_geometry": {
                "chunk": render_mesh_chunk,
                "surface": {
                    "source": "oriented exterior tetrahedron faces",
                    "global_node_indices": surface_global,
                    "coordinates": surface_coordinates,
                    "triangles": surface_triangles,
                },
                "cut_planes": [
                    {
                        "id": "centre-y",
                        "axis": "y",
                        "position_m": 0.0,
                        "tolerance_m": 1e-15,
                        "source": "conformal-tetrahedron-faces-on-plane",
                        "global_node_indices": cut_global,
                        "coordinates": cut_coordinates,
                        "triangles": cut_triangles_array,
                        "supported_association": "node-first-order",
                    }
                ],
                "coordinate_encoding": {
                    "formula": "encoded=(coordinate-origin_m)/scale_m",
                    "origin_m": origin,
                    "scale_m": scale,
                    "value_type": "float32-le",
                    "maximum_abs_reconstruction_error_m": coordinate_error,
                    "threshold_m": 1e-6,
                },
                "analysis_values_authoritative": True,
            },
        },
        "states": states,
        "validation": {
            "status": "pending",
            "claim_level": "characterization-only",
            "report_path": None,
            "report_sha256": None,
            "gates": [],
            "warnings": [],
        },
        "content": {
            "hash_algorithm": "sha256",
            "chunk_count": 6,
            "range_requests_supported": True,
            "index_contains_raw_arrays": False,
        },
        "limitations": ["test fixture"],
    }
    path = root / "field-bundle-index.json"
    write_bundle_index(path, index)
    return path


def test_3d_study_contract_is_pre_solve_content_addressed_and_acceptance_capable() -> (
    None
):
    schema = load_json(STUDY_SCHEMA_PATH)
    study = load_json(STUDY_PATH)
    Draft202012Validator(schema).validate(study)
    assert sha256_json(study) == (
        "466e1be3a66519ba79fe6a90c2ad639a14c77c1a643e91dd6c88135735718722"
    )
    assert [level["expected_node_count"] for level in study["mesh_levels"]] == [
        6725,
        26313,
        86913,
    ]
    assert [level["expected_tetrahedron_count"] for level in study["mesh_levels"]] == [
        25728,
        115776,
        411648,
    ]
    independent = study["inputs"]["independent_reference"]
    report_path = ROOT / independent["report_path"]
    assert sha256_bytes(report_path.read_bytes()) == independent["report_sha256"]
    report = load_json(report_path)
    assert report["status"] == "accepted"
    assert len(report["gates"]) == 149
    assert all(gate["passed"] for gate in report["gates"])
    assert study["validity_claim"].startswith("Acceptance-capable")


def test_chunked_index_preserves_float64_ranges_and_hashes(tmp_path: Path) -> None:
    path = _build_fixture(tmp_path)
    index = validate_bundle_index(path)
    potential = index["states"][0]["fields"]["potential"]["analysis"]
    assert read_array(tmp_path, potential) == [5.0, 6.0, 7.0, 8.0]
    assert index["content"] == {
        "hash_algorithm": "sha256",
        "chunk_count": 6,
        "range_requests_supported": True,
        "index_contains_raw_arrays": False,
    }
    chunk_paths = {
        index["mesh"]["analysis_chunk"]["path"],
        index["mesh"]["render_geometry"]["chunk"]["path"],
        *(
            state[key]["path"]
            for state in index["states"]
            for key in ("analysis_chunk", "render_chunk")
        ),
    }
    assert len(chunk_paths) == index["content"]["chunk_count"]
    assert (
        index["states"][0]["analysis_chunk"]["path"]
        != index["states"][1]["analysis_chunk"]["path"]
    )


def test_hash_unit_association_and_float32_mutations_fail(tmp_path: Path) -> None:
    original_path = _build_fixture(tmp_path)
    original = load_json(original_path)

    chunk_path = tmp_path / original["states"][0]["analysis_chunk"]["path"]
    payload = bytearray(chunk_path.read_bytes())
    payload[0] ^= 1
    chunk_path.write_bytes(payload)
    with pytest.raises(ScalableBundleContractError, match="chunk hash mismatch"):
        validate_bundle_index(original_path)
    payload[0] ^= 1
    chunk_path.write_bytes(payload)

    for key, value, message in (
        ("unit", "cm^-3", "field contract mismatch"),
        ("association", "cell", "field contract mismatch"),
    ):
        mutated = copy.deepcopy(original)
        mutated["states"][0]["fields"]["electron_density"][key] = value
        mutated_path = tmp_path / f"mutated-{key}.json"
        write_json(mutated_path, mutated)
        with pytest.raises(ScalableBundleContractError, match=message):
            validate_bundle_index(mutated_path)

    mutated = copy.deepcopy(original)
    conversion = mutated["states"][0]["fields"]["potential"]["render"]["conversion"]
    conversion["maximum_floor_relative_reconstruction_error"] = 1e-3
    mutated_path = tmp_path / "mutated-float32.json"
    write_json(mutated_path, mutated)
    with pytest.raises(ScalableBundleContractError, match="float32 render error"):
        validate_bundle_index(mutated_path)


def test_pending_bundle_is_excluded_from_normal_render_path(tmp_path: Path) -> None:
    path = _build_fixture(tmp_path)
    with pytest.raises(ScalableBundleContractError, match="accepted bundle"):
        validate_bundle_index(path, require_accepted=True)


def test_surface_orientation_and_conformal_cut_retain_mesh_identity() -> None:
    nodes = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ]
    tetrahedra = [[0, 1, 2, 3]]
    triangles, _, owners = exterior_surface(nodes, tetrahedra)
    assert len(triangles) == 4
    assert owners == [0, 0, 0, 0]
    for face in triangles:
        opposite = next(index for index in tetrahedra[0] if index not in face)
        first, second, third = (nodes[index] for index in face)
        ab = [second[index] - first[index] for index in range(3)]
        ac = [third[index] - first[index] for index in range(3)]
        normal = [
            ab[1] * ac[2] - ab[2] * ac[1],
            ab[2] * ac[0] - ab[0] * ac[2],
            ab[0] * ac[1] - ab[1] * ac[0],
        ]
        inward = [nodes[opposite][index] - first[index] for index in range(3)]
        assert sum(a * b for a, b in zip(normal, inward, strict=True)) < 0.0

    global_nodes, cut = conformal_cut_plane(
        nodes, tetrahedra, axis=1, position=0.0, tolerance=1e-15
    )
    assert global_nodes == [0, 1, 3]
    assert cut == [[0, 1, 2]]
    affine = [2.0 * x - 3.0 * y + 4.0 * z + 5.0 for x, y, z in nodes]
    assert [affine[index] for index in global_nodes] == [5.0, 7.0, 9.0]


def test_float32_encoding_reports_error_without_replacing_analysis() -> None:
    values = [1e-9, math.pi, 1e22, -1e-12]
    encoded = encode_float32(values, relative_floor=1e-30)
    assert len(encoded.payload) == 4 * len(values)
    assert encoded.maximum_abs_error > 0.0
    assert encoded.maximum_floor_relative_error < 2e-7


def test_nonconformal_cut_and_nonfinite_binary_array_fail_loudly() -> None:
    nodes = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ]
    with pytest.raises(ScalableBundleContractError, match="not a conformal"):
        conformal_cut_plane(
            nodes, [[0, 1, 2, 3]], axis=1, position=0.5, tolerance=1e-15
        )
    builder = BinaryChunkBuilder()
    with pytest.raises(ScalableBundleContractError, match="non-finite"):
        builder.add("bad", "float64-le", [1], [math.nan])


def test_index_json_contains_descriptors_not_embedded_raw_fields(
    tmp_path: Path,
) -> None:
    path = _build_fixture(tmp_path)
    raw = json.loads(path.read_text(encoding="utf-8"))
    field = raw["states"][0]["fields"]["electron_density"]
    assert "values" not in field
    assert field["analysis"]["dtype"] == "float64-le"
    assert field["render"]["surface"]["dtype"] == "float32-le"
