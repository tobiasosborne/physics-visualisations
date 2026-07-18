from __future__ import annotations

import json
import math
from pathlib import Path

import pytest

from physics_visualisations import mfem_annular_v8_d1_topology_d0_v2 as d0
from physics_visualisations.gmsh_mesh_3d import MeshElement
from physics_visualisations.io import load_json


def _gate_inputs() -> tuple[
    dict[str, object],
    dict[str, object],
    dict[str, object],
    dict[str, object],
    dict[str, object],
]:
    contract = {
        "acceptance": {
            "resource_caps": {
                "tetrahedra": 600_000,
                "hcurl_true_dofs": 750_000,
                "hdiv_true_dofs": 1_250_000,
                "memory_bytes": 12_884_901_888,
                "wall_timeout_s": 600,
            },
            "tetrahedron_mean_ratio_minimum": 0.1,
            "source_area_relative_tolerance": 1e-12,
            "disk_area_relative_tolerance": 1e-3,
        }
    }
    topology = {
        "tetrahedron_count": 10,
        "predicted_serial_true_dofs": {"ND_P1_Hcurl": 20, "RT_P0_Hdiv": 30},
        "minimum_tetrahedron_mean_ratio": 0.5,
        "maximum_face_owner_count": 2,
        "source_surface_two_source_owners": True,
        "disk_surfaces_two_air_owners": True,
        "all_embedded_normals_positive": True,
        "source_surface_matches_declared_rectangle": True,
        "disk_attributes_match_declared_geometry": True,
        "outer_surface_one_air_owner": True,
        "outer_surface_is_all_and_only_exterior_faces": True,
        "outer_surface_matches_declared_sphere": True,
        "outer_surface_normals_outward": True,
        "source_area_relative_error": 1e-14,
        "disk_area_relative_errors": [1e-4, 1e-4, 1e-4],
        "outer_only_essential_attribute_indices": [1],
    }
    oracle = {
        "points": [
            {
                "high_order_routes_agree": True,
                "reference_agrees": True,
                "routes": {
                    "direct": {"ordinary_high_agree": True},
                    "elliptic": {"ordinary_high_agree": True},
                },
            }
        ]
    }
    api = {
        "native": {
            "compiled_apis": {"discrete_curl": True, "flux_form": True},
            "operations": {"mesh": False, "solve": False},
        }
    }
    resources = {
        "wall_elapsed_s": 10.0,
        "peak_rss_bytes": 1_000_000,
        "address_space_limit_bytes": 12_884_901_888,
    }
    return contract, topology, oracle, api, resources


def test_every_v2_gate_is_named_and_a_deliberate_perturbation_fails() -> None:
    contract, topology, oracle, api, resources = _gate_inputs()
    gates = d0.evaluate_gates(contract, topology, oracle, api, resources)
    assert len(gates) == 25
    assert all(gates.values())

    topology["minimum_tetrahedron_mean_ratio"] = 0.099
    assert not d0.evaluate_gates(contract, topology, oracle, api, resources)[
        "tetrahedron_quality_within_gate"
    ]
    topology["minimum_tetrahedron_mean_ratio"] = 0.5
    topology["disk_attributes_match_declared_geometry"] = False
    assert not d0.evaluate_gates(contract, topology, oracle, api, resources)[
        "disk_attributes_match_declared_geometry"
    ]
    topology["disk_attributes_match_declared_geometry"] = True
    topology["outer_surface_is_all_and_only_exterior_faces"] = False
    assert not d0.evaluate_gates(contract, topology, oracle, api, resources)[
        "outer_surface_is_all_and_only_exterior_faces"
    ]
    topology["outer_surface_is_all_and_only_exterior_faces"] = True
    resources["peak_rss_bytes"] = 12_884_901_889
    assert not d0.evaluate_gates(contract, topology, oracle, api, resources)[
        "peak_rss_within_cap"
    ]
    resources["peak_rss_bytes"] = 1_000_000
    oracle["points"][0]["routes"]["direct"]["ordinary_high_agree"] = False
    assert not d0.evaluate_gates(contract, topology, oracle, api, resources)[
        "fixed_order_ordinary_high_repeats_agree"
    ]


def test_tetrahedron_mean_ratio_normalization_and_sliver_detection() -> None:
    equilateral_nodes = {
        1: (0.0, 0.0, 0.0),
        2: (1.0, 0.0, 0.0),
        3: (0.5, math.sqrt(3.0) / 2.0, 0.0),
        4: (0.5, math.sqrt(3.0) / 6.0, math.sqrt(2.0 / 3.0)),
    }
    element = MeshElement(1, 4, 1, 1, (1, 2, 3, 4))
    assert math.isclose(
        d0._tetrahedron_mean_ratio(equilateral_nodes, element),
        1.0,
        rel_tol=2e-15,
    )
    sliver_nodes = {**equilateral_nodes, 4: (0.5, math.sqrt(3.0) / 6.0, 1e-9)}
    assert d0._tetrahedron_mean_ratio(sliver_nodes, element) < 0.1


def test_producer_checksum_seal_rejects_inventory_and_byte_drift(
    tmp_path: Path,
) -> None:
    (tmp_path / "one").write_text("one\n")
    (tmp_path / "two").write_text("two\n")
    d0._write_checksum_manifest(tmp_path, {"one", "two"}, "SHA256SUMS")
    d0._verify_checksum_manifest(tmp_path, {"one", "two"}, "SHA256SUMS")

    (tmp_path / "unsealed").write_text("extra\n")
    with pytest.raises(d0.D1TopologyError, match="unsealed producer artifacts"):
        d0._verify_checksum_manifest(tmp_path, {"one", "two"}, "SHA256SUMS")
    (tmp_path / "unsealed").unlink()
    (tmp_path / "two").write_text("changed\n")
    with pytest.raises(d0.D1TopologyError, match="sealed artifact changed"):
        d0._verify_checksum_manifest(tmp_path, {"one", "two"}, "SHA256SUMS")


def test_build_rejects_existing_output_before_starting_worker(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    output = tmp_path / "existing"
    output.mkdir()
    monkeypatch.setattr(d0, "load_contract", lambda _path: {})
    with pytest.raises(d0.D1TopologyError, match="must be fresh"):
        d0.build(output, Path("unused.json"))


def test_v2_validator_binds_complete_evidence_not_only_high_oracle_values() -> None:
    source = Path(d0.__file__).read_text()
    for fragment in (
        "if snapshot != contract:",
        'if oracle != report["fixed_order_oracle"]:',
        'if api != report["api_compile_probe"]:',
        'if gates != report["gates"]:',
        'if report["status"] != expected_status:',
        '"VALIDATION_SHA256SUMS"',
    ):
        assert fragment in source


def test_v2_make_path_is_bounded_and_v1_has_no_execution_target() -> None:
    makefile = (d0.ROOT / "Makefile").read_text()
    build_script = (
        d0.ROOT / "magnetics" / "build_mfem_annular_v8_d1_api_probe_v2.sh"
    ).read_text()
    for fragment in (
        "mfem-annular-v8-d1-d0-v2-api-image:",
        "build_mfem_annular_v8_d1_api_probe_v2.sh",
        "timeout --signal=TERM --kill-after=10s 610s",
        "prlimit --as=12884901888",
    ):
        assert fragment in makefile
    for fragment in (
        "--network none --provenance=false",
        "--memory 12g --memory-swap 12g --cpus 1 --pids-limit 64",
        "sha256:2255cb24d160aa61ade1e305a3ba1cba",
        "docker image inspect",
    ):
        assert fragment in build_script
    assert "mfem-annular-v8-d1-d0-v1-preflight:" in makefile
    assert "Rejected immutable v1: execution is disabled" in makefile
    assert "physics_visualisations.mfem_annular_v8_d1_topology_d0_v1" not in makefile


def test_v2_preserves_v1_physics_topology_and_future_d1_contract() -> None:
    v1 = load_json(
        d0.ROOT / "benchmarks" / "mfem-annular-loop-v8-d1-topology-d0-v1.json"
    )
    v2 = load_json(d0.CONTRACT_PATH)
    preserved = (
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
    )
    for field in preserved:
        assert v2[field] == v1[field]

    source = Path(d0.__file__).read_text()
    assert 'v1 = load_json(predecessor_paths["v8-d0-v1-contract"])' in source
    assert "v2 changed preserved v1 field" in source


def test_v2_schemas_have_fixed_gate_inventory() -> None:
    report_schema = load_json(d0.REPORT_SCHEMA_PATH)
    validation_schema = load_json(d0.VALIDATION_SCHEMA_PATH)
    report_gates = report_schema["$defs"]["gates"]
    validation_gates = validation_schema["$defs"]["gates"]
    assert report_gates["additionalProperties"] is False
    assert len(report_gates["required"]) == 25
    assert validation_gates["minProperties"] == 25
    assert validation_gates["maxProperties"] == 25


def test_v2_contract_json_remains_finite() -> None:
    value = load_json(d0.CONTRACT_PATH)
    json.dumps(value, allow_nan=False)
