from __future__ import annotations

import copy

import pytest
from jsonschema import Draft202012Validator

from physics_visualisations import charge_transport_3d_tracer_evidence as evidence
from physics_visualisations.io import load_json


def test_v2_contract_is_hash_distinct_bounded_and_not_production() -> None:
    contract = load_json(evidence.DEFAULT_BENCHMARK)
    schema = load_json(evidence.BENCHMARK_SCHEMA)
    Draft202012Validator.check_schema(schema)
    Draft202012Validator(schema).validate(contract)

    assert contract["schema_version"] == "charge-transport-direct3d-tracer/v2"
    assert contract["claim_level"] == (
        "integration-architecture-tracer-not-production-acceptance"
    )
    assert contract["mesh"]["owner"] == "ExtendableGrids.simplexgrid"
    assert contract["mesh"]["custom_connectivity"] is False
    assert contract["solver_control"]["value_type"] == "Float64"
    assert contract["execution"]["process_timeout_s"] == 180
    assert contract["execution"]["julia_compile_policy"] == [
        "--compile=min",
        "--optimize=0",
    ]
    assert contract["predecessor_v0"]["required_status"] == "rejected-timeout"
    assert contract["predecessor_v1"]["required_status"] == "rejected-timeout"


def test_v2_preflight_audits_actual_contact_faces_and_coordinates() -> None:
    contract = load_json(evidence.DEFAULT_BENCHMARK)
    report = load_json(evidence.DEFAULT_REPORT)
    preflight = load_json(evidence.DEFAULT_REPORT.parent / report["preflight"]["path"])

    evidence._validate_preflight(contract, preflight)

    assert [
        (item["node_count"], item["cell_count"]) for item in preflight["audits"]
    ] == [
        (17, 16),
        (34, 32),
        (68, 96),
    ]
    for audit in preflight["audits"]:
        assert audit["passed"] is True
        assert audit["unexpected_positive_boundary_regions"] == []
        for contact in audit["contacts"].values():
            assert contact["passed"] is True
            assert contact["maximum_x_error_m"] == 0.0
            assert (
                contact["transverse_extents_m"]
                == contact["expected_transverse_extents_m"]
            )

    perturbed = copy.deepcopy(preflight)
    perturbed["audits"][2]["contacts"]["anode"]["maximum_x_error_m"] = 1e-9
    with pytest.raises(
        evidence.ChargeTransport3DEvidenceError,
        match="dimension-3 anode audit changed",
    ):
        evidence._validate_preflight(contract, perturbed)


def test_v2_timeout_evidence_validates_read_only_and_fails_closed() -> None:
    report = evidence.validate(evidence.DEFAULT_BENCHMARK, evidence.DEFAULT_REPORT)

    assert report["status"] == "rejected-timeout"
    assert report["decision"] == "not-eligible-for-direct3d-acceptance"
    assert report["preflight"]["all_boundary_audits_passed"] is True
    assert report["progress"]["pde_solve_started"] is True
    assert report["progress"]["completed_state_count"] == 0
    assert report["progress"]["pde_result_available"] is False
    scientific = {
        gate["name"]: gate["status"]
        for gate in report["gates"]
        if gate["name"] in load_json(evidence.DEFAULT_BENCHMARK)["gates"]
    }
    assert scientific
    assert set(scientific.values()) == {"not-evaluated-timeout"}


def test_adr_keeps_oracle_independence_and_custom_numerics_boundaries() -> None:
    adr = (
        evidence.ROOT
        / "docs"
        / "adr"
        / "0001-direct-3d-semiconductor-solver-candidate.md"
    ).read_text(encoding="utf-8")

    assert "DEVSIM remains the accepted 1D and 2D" in adr
    assert "ChargeTransport/VoronoiFVM becomes the direct-3D" in adr
    assert "not independent evidence" in adr
    assert "Charon is reserved" in adr
    assert "may not implement mesh connectivity" in adr
