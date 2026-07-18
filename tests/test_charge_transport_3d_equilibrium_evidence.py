from __future__ import annotations

import copy

import pytest
from jsonschema import Draft202012Validator

from physics_visualisations import charge_transport_3d_equilibrium_evidence as evidence
from physics_visualisations.io import load_json


def test_v3_adapter_failure_evidence_validates_read_only() -> None:
    report = evidence.validate(evidence.DEFAULT_BENCHMARK, evidence.DEFAULT_REPORT)

    assert report["status"] == "adapter-contract-invalid-before-equilibrium"
    assert report["decision"] == (
        "hash-distinct-positive-sidewall-mapping-review-required"
    )
    assert report["failure"]["category"] == ("project-adapter-boundary-region-mapping")
    assert report["execution"]["exit_code"] == 1
    assert report["execution"]["elapsed_wall_s"] == 69.05
    assert report["progress"]["equilibrium_checkpoint_present"] is False
    assert report["progress"]["result_present"] is False


def test_v3_physics_gates_are_not_evaluated() -> None:
    report = load_json(evidence.DEFAULT_REPORT)
    statuses = {gate["name"]: gate["status"] for gate in report["gates"]}

    assert statuses["finite_active_unknown_count"] == ("not-evaluated-adapter-contract")
    assert statuses["total_active_unknown_count"] == ("not-evaluated-adapter-contract")
    assert statuses["finite_potential_extrema"] == ("not-evaluated-adapter-contract")
    assert not (evidence.DEFAULT_REPORT.parent / "checkpoint-equilibrium.json").exists()
    assert not (evidence.DEFAULT_REPORT.parent / "result.json").exists()


def test_v3_checkpoint_perturbation_fails_closed() -> None:
    contract = load_json(evidence.DEFAULT_BENCHMARK)
    report = load_json(evidence.DEFAULT_REPORT)
    checkpoint = load_json(
        evidence.DEFAULT_REPORT.parent / report["progress"]["system_checkpoint_path"]
    )
    perturbed = copy.deepcopy(checkpoint)
    perturbed["boundary_audit"]["sidewall_region"] = 3

    with pytest.raises(
        evidence.ChargeTransport3DEquilibriumEvidenceError,
        match="boundary audit changed",
    ):
        evidence._validate_checkpoint(
            contract, perturbed, report["benchmark"]["sha256"]
        )


def test_v3_positive_interface_none_mapping_is_proposal_only() -> None:
    report = load_json(evidence.DEFAULT_REPORT)
    review = report["adapter_review"]
    proposal = review["proposed_hash_distinct_mapping"]

    assert review["outcome"] == (
        "supported-positive-region-interface-none-mapping-identified-proposal-only"
    )
    assert proposal == {
        "contacts": [1, 2],
        "sidewall_region": 3,
        "sidewall_type": "InterfaceNone",
        "implemented": False,
        "run": False,
    }
    source = (
        evidence.DEFAULT_REPORT.parent / review["source_evidence"]["path"]
    ).read_text(encoding="utf-8")
    assert "data.boundaryType = BoundaryModelType[InterfaceNone" in source
    assert "breaction!" in source
    assert "bstorage!" in source
    assert "bregionNoFlux = 5" in source


def test_v3_report_schema_rejects_backend_nogo_relabelling() -> None:
    schema = load_json(evidence.REPORT_SCHEMA)
    report = load_json(evidence.DEFAULT_REPORT)
    Draft202012Validator.check_schema(schema)
    Draft202012Validator(schema).validate(report)

    perturbed = copy.deepcopy(report)
    perturbed["status"] = "rejected-backend-api-error"
    assert list(Draft202012Validator(schema).iter_errors(perturbed))
