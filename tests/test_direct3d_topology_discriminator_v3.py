from __future__ import annotations

from pathlib import Path

import pytest
from jsonschema import Draft202012Validator

from physics_visualisations import direct3d_topology_discriminator_v3 as v3
from physics_visualisations.io import load_json


def test_v3_contract_is_hash_distinct_no_solve_and_source_bound() -> None:
    contract, contract_hash = v3.load_contract(v3.DEFAULT_BENCHMARK)

    assert len(contract_hash) == 64
    assert contract["execution"]["pde_solve"] is False
    assert contract["execution"]["repeat_count"] == 2
    assert contract["predecessor_v2"]["required_status"] == "rejected"
    assert (
        contract["upstream_source_evidence"]["commit"]
        == "58a9a87083db00c6cadc0b4011c801db2cec5844"
    )
    assert [candidate["family"] for candidate in contract["candidates"]] == [
        "reflection-symmetric-yz-extrusion",
        "native-3d-delaunay",
        "native-3d-hxt",
    ]


def test_v3_schemas_require_source_hashes_and_short_circuit_fields() -> None:
    benchmark_schema = load_json(v3.BENCHMARK_SCHEMA)
    report_schema = load_json(v3.REPORT_SCHEMA)
    Draft202012Validator.check_schema(benchmark_schema)
    Draft202012Validator.check_schema(report_schema)

    dependencies = set(report_schema["properties"]["dependencies"]["required"])
    candidate = set(report_schema["$defs"]["candidate"]["required"])
    assert {
        "discriminator_source_sha256",
        "v2_audit_source_sha256",
        "gmsh_parser_source_sha256",
        "devsim_mesh_adapter_source_sha256",
        "benchmark_schema_sha256",
        "report_schema_sha256",
    } <= dependencies
    assert {
        "devsim_import_performed",
        "pde_solve_performed",
        "not_evaluated_gates",
        "failure",
    } <= candidate


@pytest.mark.integration
def test_three_small_topology_families_fail_closed_without_pde(
    tmp_path: Path,
) -> None:
    pytest.importorskip("gmsh")
    pytest.importorskip("devsim")
    output = tmp_path / "run"

    report = v3.generate(v3.DEFAULT_BENCHMARK, output)
    reopened = v3.validate(v3.DEFAULT_BENCHMARK, output / "report.json")

    assert reopened == report
    assert report["decision"] == "rejected"
    assert report["eligible_candidate_ids"] == []
    assert report["pde_solve_performed"] is False
    extrusion, delaunay, hxt = report["candidates"]

    assert extrusion["surface_automorphisms"] == {
        "reflect_y": 1.0,
        "reflect_z": 1.0,
        "rotate_yz_180": 1.0,
        "exchange_yz": 1.0,
    }
    assert extrusion["audit"]["dual"]["dual_to_physical_volume_ratio"] == pytest.approx(
        1.1875
    )
    assert extrusion["audit"]["volume_automorphisms"] == {
        "reflect_y": 0.0,
        "reflect_z": 0.0,
        "rotate_yz_180": 0.0,
        "exchange_yz": 0.5,
    }
    assert (
        extrusion["audit"]["dual"]["edge_couple_builtin_replay_max_global_scaled_error"]
        < 1e-10
    )
    assert extrusion["audit"]["dual"][
        "edge_couple_builtin_replay_max_pointwise_scaled_error"
    ] == pytest.approx(1.0)

    assert delaunay["audit"]["dual"]["dual_to_physical_volume_ratio"] == pytest.approx(
        1.2083333333333333
    )
    assert delaunay["mesh_preflight"]["topology_repeat_matches"] is True
    assert delaunay["mesh_preflight"]["raw_mesh_bytes_repeat_match"] is True

    assert hxt["status"] == "rejected-pre-import"
    assert hxt["devsim_import_performed"] is False
    assert hxt["audit"] is None
    assert hxt["failure"]["stage"] == "mesh-preflight"
    assert (
        hxt["mesh_preflight"]["minimum_normalized_six_volume"]
        < load_json(v3.DEFAULT_BENCHMARK)["admission"]["minimum_normalized_six_volume"]
    )
    assert "total-dual-volume" in hxt["not_evaluated_gates"]
