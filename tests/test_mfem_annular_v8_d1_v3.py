from __future__ import annotations

import copy

import pytest
from jsonschema import Draft202012Validator
from jsonschema.exceptions import ValidationError

from physics_visualisations import mfem_annular_v8_d1_v3 as d1
from physics_visualisations.io import load_json


def test_source_uses_shared_oracle_key() -> None:
    source = d1._source()
    assert source["normalization_coefficient"] == 36.0
    assert "compact_normalization_coefficient" not in source


def test_sealed_v2_full_gate_replay_is_no_solve_and_exact() -> None:
    replay = d1.replay_rejected_v2(d1.load_contract())
    assert replay["pde_solve_run"] is False
    assert replay["full_gate_construction_exercised"] is True
    assert replay["failed_gate_count"] == 9
    assert replay["producer_seal_sha256"] == d1.V2_PRODUCER_SEAL_SHA256


def test_projector_patches_propagate_and_expose_same_marker() -> None:
    projector = (
        d1.ROOT / "magnetics/pfem-extras-outer-only-projector.patch"
    ).read_text()
    tesla = (d1.ROOT / "magnetics/tesla-projector-boundary-marker.patch").read_text()
    producer = (d1.ROOT / "magnetics/annular_loop_v8_d1_producer_v3.patch").read_text()
    assert "SetEssentialBoundaryMarker" in projector
    assert "DivFreeProj_->SetEssentialBoundaryMarker(marker);" in tesla
    assert "GetSourceProjectorBoundaryMarker" in producer
    assert "source_projector_boundary_marker" in producer


def test_producer_schema_rejects_permuted_disk_identity() -> None:
    value = load_json(d1.V2_BUNDLE / "producer-observables.json")
    value["schema_version"] = "mfem-annular-v8-d1-producer/v1"
    value["source_projector_boundary_marker"] = [1] + [0] * 103
    schema = load_json(d1.PRODUCER_SCHEMA_PATH)
    Draft202012Validator(schema).validate(value)
    permuted = copy.deepcopy(value)
    permuted["observation_disks"][0], permuted["observation_disks"][1] = (
        permuted["observation_disks"][1],
        permuted["observation_disks"][0],
    )
    with pytest.raises(ValidationError):
        Draft202012Validator(schema).validate(permuted)


@pytest.mark.parametrize(
    "status", ["d1-pass-proceed-to-convergence", "d1-rejected"]
)
def test_report_schema_accepts_both_terminal_scientific_statuses(status: str) -> None:
    gate = {
        "id": "synthetic:gate",
        "observed": 0.0,
        "comparison": "<=",
        "threshold": 1.0,
        "unit": "1",
        "passed": status == "d1-pass-proceed-to-convergence",
    }
    report = {
        "$schema": "../../schemas/mfem-annular-v8-d1-report-v3.schema.json",
        "schema_version": "mfem-annular-v8-d1-report/v3",
        "status": status,
        "claim": "single-mesh-analytic-discriminator-not-field-acceptance",
        "benchmark": {"id": "mfem-annular-loop-v8-d1-v3", "semantic_sha256": "0" * 64},
        "lineage": {
            "accepted_d0_mesh_sha256": "1" * 64,
            "accepted_d0_report_sha256": "2" * 64,
            "rejected_v1_producer_seal_sha256": d1.V1_PRODUCER_SEAL_SHA256,
            "rejected_v2_producer_seal_sha256": d1.V2_PRODUCER_SEAL_SHA256,
            "scientific_successor_axis": (
                "outer-only-source-projector-boundary-marker"
            ),
        },
        "producer": {
            "image_id": d1.IMAGE_ID,
            "producer_executable_sha256": d1.PRODUCER_EXECUTABLE_SHA256,
            "preflight_executable_sha256": d1.PREFLIGHT_EXECUTABLE_SHA256,
            "mfem_version": "4.9.0",
            "mfem_commit": "d9d6526cc1749980a2ba1da16e2c1ca1e07d82ec",
            "mpi_ranks": 1,
            "threads": 1,
        },
        "execution": {
            "preflight_exit_code": 0,
            "preflight_wall_elapsed_s": 1.0,
            "solve_exit_code": 0,
            "solve_wall_elapsed_s": 2.0,
            "container_memory_peak_bytes": 1,
            "retry_count": 0,
        },
        "preflight": {},
        "scientific": {"source_projector_boundary_marker": [1] + [0] * 103},
        "gates": [copy.deepcopy(gate) for _ in range(32)],
        "next_step": "separate convergence successor",
        "release_acceptance": False,
    }
    Draft202012Validator(load_json(d1.REPORT_SCHEMA_PATH)).validate(report)


def test_v3_contract_only_preflight_does_not_load_mesh_or_solve() -> None:
    result = d1.preflight()
    assert result["production_mesh_loaded"] is False
    assert result["pde_solve_run"] is False
    assert result["sealed_v2_replay"]["pde_solve_run"] is False
    assert result["report_source_key_contract"] is True


def test_canonical_output_is_fresh_before_one_shot() -> None:
    assert not (d1.ROOT / "runs" / d1.OUTPUT_NAME).exists()
    assert not (d1.ROOT / "runs" / f".{d1.OUTPUT_NAME}.in-progress").exists()
