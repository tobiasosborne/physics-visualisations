from __future__ import annotations

from pathlib import Path

import pytest
from jsonschema import Draft202012Validator

from physics_visualisations import direct3d_bcc_discriminator_v4 as v4
from physics_visualisations.io import load_json


def test_v4_contract_is_no_solve_source_bound_and_gmsh_owned() -> None:
    contract, contract_hash = v4.load_contract(v4.DEFAULT_BENCHMARK)

    assert len(contract_hash) == 64
    assert contract["execution"]["pde_solve"] is False
    assert contract["execution"]["repeat_count"] == 2
    assert contract["predecessor_v3"]["required_decision"] == "rejected"
    assert (
        contract["analytic_discriminator"]["production_connectivity_permitted"] is False
    )
    families = [candidate["family"] for candidate in contract["production_candidates"]]
    assert families == [
        "gmsh-embedded-bcc-delaunay",
        "gmsh-embedded-bcc-hxt",
    ]
    assert (
        contract["upstream_source_evidence"]["commit"]
        == "58a9a87083db00c6cadc0b4011c801db2cec5844"
    )


def test_v4_analytic_bcc_is_diagnostic_only_and_locally_exact() -> None:
    contract, _ = v4.load_contract(v4.DEFAULT_BENCHMARK)

    analytic = v4.analytic_discriminator(contract)

    assert analytic["role"] == "diagnostic-only"
    assert analytic["production_connectivity_permitted"] is False
    assert analytic["status"] == "locally-viable-diagnostic"
    assert analytic["interior_disphenoid"][
        "dual_to_physical_volume_ratio"
    ] == pytest.approx(1.0)
    assert analytic["interior_disphenoid"]["barycentric_coordinates"] == pytest.approx(
        [0.25, 0.25, 0.25, 0.25]
    )
    assert analytic["boundary_orthoscheme"][
        "dual_to_physical_volume_ratio"
    ] == pytest.approx(1.0)
    for stencil_name in ("central_corner_stencil", "central_body_stencil"):
        stencil = analytic[stencil_name]
        assert stencil["incident_tetrahedron_count"] == 24
        assert stencil["incident_edge_count"] == 14
        assert stencil["node_volume"] == pytest.approx(0.5)
        assert stencil["linear_x_row_per_length"] == pytest.approx(0.0, abs=2e-15)
        assert stencil["quadratic_x_row"] == pytest.approx(-2.0)
        assert stencil["x_flux_imbalance"] < 2e-15
        assert stencil["left_right_coefficient_deviation"] == 0.0
        assert set(stencil["automorphisms"].values()) == {1.0}


def test_v4_schemas_bind_provenance_and_short_circuit_fields() -> None:
    benchmark_schema = load_json(v4.BENCHMARK_SCHEMA)
    report_schema = load_json(v4.REPORT_SCHEMA)
    Draft202012Validator.check_schema(benchmark_schema)
    Draft202012Validator.check_schema(report_schema)

    assert "upstream_source_evidence" in report_schema["required"]
    dependencies = set(report_schema["properties"]["dependencies"]["required"])
    candidate = set(report_schema["$defs"]["candidate"]["required"])
    assert {
        "discriminator_source_sha256",
        "v3_audit_source_sha256",
        "v2_geometry_source_sha256",
        "gmsh_parser_source_sha256",
        "devsim_mesh_adapter_source_sha256",
        "benchmark_schema_sha256",
        "report_schema_sha256",
    } <= dependencies
    assert {
        "requested_site_count",
        "gmsh_output_node_count",
        "devsim_import_performed",
        "pde_solve_performed",
        "not_evaluated_gates",
        "failure",
    } <= candidate


@pytest.mark.integration
def test_gmsh_owned_bcc_candidates_fail_closed_without_pde(tmp_path: Path) -> None:
    pytest.importorskip("gmsh")
    pytest.importorskip("devsim")
    output = tmp_path / "run"

    report = v4.generate(v4.DEFAULT_BENCHMARK, output)
    reopened = v4.validate(v4.DEFAULT_BENCHMARK, output / "report.json")

    assert reopened == report
    assert report["decision"] == "rejected"
    assert report["eligible_candidate_ids"] == []
    assert report["pde_solve_performed"] is False
    assert report["integration_gap"] == {
        "demonstrated": True,
        "summary": (
            "Ideal BCC cells are locally dual-exact, but neither supported "
            "Gmsh embedded-site Delaunay nor HXT emitted a conformal topology "
            "that passed the frozen dual, row, and symmetry gates."
        ),
        "architecture_review_required": True,
    }
    delaunay, hxt = report["production_candidates"]
    assert [delaunay["requested_site_count"], hxt["requested_site_count"]] == [
        113,
        113,
    ]
    assert [delaunay["gmsh_output_node_count"], hxt["gmsh_output_node_count"]] == [
        189,
        189,
    ]
    assert [
        delaunay["mesh_preflight"]["tetrahedron_count"],
        hxt["mesh_preflight"]["tetrahedron_count"],
    ] == [683, 667]
    assert delaunay["audit"]["dual"]["dual_to_physical_volume_ratio"] == pytest.approx(
        1.100911458333344
    )
    assert hxt["audit"]["dual"]["dual_to_physical_volume_ratio"] == pytest.approx(
        1.1184895833333428
    )
    for candidate in report["production_candidates"]:
        assert candidate["status"] == "rejected"
        assert candidate["devsim_import_performed"] is True
        assert candidate["pde_solve_performed"] is False
        assert candidate["mesh_preflight"]["topology_repeat_matches"] is True
        assert candidate["mesh_preflight"]["raw_mesh_bytes_repeat_match"] is True
        failed = {gate["name"] for gate in candidate["gates"] if not gate["passed"]}
        assert {
            "surface-exchange_yz",
            "total-dual-volume",
            "x-flux-row-invariance",
            "normalized-coefficient-invariance",
            "quadratic-patch-row-invariance",
            "volume-reflect_y",
            "volume-reflect_z",
            "volume-rotate_yz_180",
            "volume-exchange_yz",
        } <= failed
