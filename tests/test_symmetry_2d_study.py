from __future__ import annotations

import hashlib
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator

from physics_visualisations.io import load_json, sha256_bytes, sha256_json
from physics_visualisations.symmetry_2d_study import (
    _overlap_error,
    _voltage_drop,
    load_study,
)

ROOT = Path(__file__).resolve().parents[1]
STUDY_PATH = ROOT / "benchmarks" / "pn-junction-2d-refinement-study-v0.json"
RUN = ROOT / "runs" / "2026-07-16-pn-junction-2d-refinement-study-v0"


def test_refinement_study_contract_is_frozen_and_content_addressed() -> None:
    study, study_hash, _, _ = load_study(STUDY_PATH)
    Draft202012Validator(
        load_json(ROOT / "schemas" / "benchmark-2d-refinement-study.schema.json")
    ).validate(study)
    assert study_hash == sha256_json(study)
    assert (
        study_hash == "caa97c2061ba61e1f11c57e5946f9b0b3f8f0e918644b541605684facf28f279"
    )
    assert [level["x_nodes_per_half"] for level in study["mesh_levels"]] == [
        135,
        269,
        537,
    ]
    assert study["validity_claim"].startswith("This study may characterize")


def test_exact_overlap_integral_is_partition_independent_and_detects_mutation() -> None:
    coarse = [[0.0, 0.5, 2.0], [0.5, 1.0, 4.0]]
    same_refined = [
        [0.0, 0.2, 2.0],
        [0.2, 0.5, 2.0],
        [0.5, 0.7, 4.0],
        [0.7, 1.0, 4.0],
    ]
    mutated = [segment.copy() for segment in same_refined]
    mutated[2][2] = 4.2
    assert _overlap_error(coarse, same_refined) == pytest.approx(0.0, abs=1e-16)
    assert _voltage_drop(coarse, 0.0, 1.0) == pytest.approx(3.0)
    assert _voltage_drop(same_refined, 0.0, 1.0) == pytest.approx(3.0)
    assert _overlap_error(coarse, mutated) > 0.01


def test_canonical_study_report_is_characterization_not_acceptance() -> None:
    report = load_json(RUN / "validation-report.json")
    Draft202012Validator(
        load_json(
            ROOT / "schemas" / "validation-report-2d-refinement-study.schema.json"
        )
    ).validate(report)
    assert report["status"] == "characterized"
    assert report["claim_level"] == "refinement-evidence-only"
    assert len(report["gates"]) == 132
    assert all(gate["passed"] for gate in report["gates"])
    assert max(
        value
        for states in report["potential_transverse_floor_v"].values()
        for value in states.values()
    ) == pytest.approx(5.286771020962533e-12)
    fine = report["summaries"]["fine_to_1d"]
    assert max(
        state["electric_field_overlap_relative_l2"] for state in fine
    ) == pytest.approx(0.0052667549783061264)
    assert (
        report["summaries"]["controls"]["fine-double-control"]["status"]
        == "nonconverged-control"
    )
    assert "does not alter v1" in report["limitations"][0]


def test_study_input_and_run_bundle_hashes_are_self_consistent() -> None:
    report = load_json(RUN / "validation-report.json")
    hashes = report["input_hashes"]
    assert hashes["mesh_manifest_sha256"] == sha256_bytes(
        (RUN / "mesh-manifest.json").read_bytes()
    )
    assert hashes["raw_study_result_sha256"] == sha256_bytes(
        (RUN / "raw-study-result.json").read_bytes()
    )
    assert hashes["study_file_sha256"] == sha256_bytes(
        (RUN / "study.json").read_bytes()
    )
    assert report["study_sha256"] == sha256_json(load_json(RUN / "study.json"))
    for line in (RUN / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        expected, filename = line.split("  ", 1)
        assert hashlib.sha256((RUN / filename).read_bytes()).hexdigest() == expected


def test_double_precision_nonconvergence_control_is_content_addressed() -> None:
    control = load_json(RUN / "result-fine-double-control.json")
    assert control["status"] == "nonconverged-control"
    assert control["return_code"] == 1
    assert control["states"] == []
    assert control["log_sha256"] == sha256_bytes(
        (RUN / "solver-fine-double-control.log").read_bytes()
    )
