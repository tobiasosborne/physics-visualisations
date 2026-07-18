from __future__ import annotations

from copy import deepcopy

import pytest

from physics_visualisations.mfem_annular_v7_d0_v3 import (
    CONTRACT_PATH,
    ProducerAuditError,
    load_contract,
    preflight,
    validate_native,
)


def _native() -> dict:
    residual = {
        "mass_times_stored_h_norm": 2.0,
        "rhs_norm": 2.0,
        "residual_norm": 0.1,
        "denominator": "max(rhs_l2,min_positive_float64)",
        "relative_residual": 0.05,
    }
    return {
        "schema_version": "mfem-annular-v7-d0-v3-producer-audit/v0",
        "artifact_id": "fine",
        "measurement_boundary": (
            "immediately-after-TeslaSolver-Solve-before-serialization"
        ),
        "mpi_ranks": 1,
        "system": "M_H H = M_HDiv_to_HCurl(mu^-1) B",
        "spaces": {
            "h_fec": "ND_3D_P1",
            "b_fec": "RT_3D_P0",
            "h_order": 1,
            "b_order": 1,
            "h_vsize": 10,
            "b_vsize": 12,
            "h_true_vsize": 10,
            "b_true_vsize": 12,
            "h_global_true_vsize": 10,
            "b_global_true_vsize": 12,
        },
        "assembly": {
            "mass_form": "TeslaSolver::hCurlMass_",
            "mixed_form": "TeslaSolver::hDivHCurlMuInv_",
            "stored_rhs": "TeslaSolver::bd_",
            "true_dof_transform": (
                "ParBilinearForm::FormLinearSystem(copy_interior=1)"
            ),
        },
        "stored_tesla_dual_residual": deepcopy(residual),
        "mixed_recomputed_dual_residual": deepcopy(residual),
        "stored_vs_recomputed_dual": {
            "stored_dual_local_l2": 2.0,
            "difference_local_l2": 0.1,
            "relative_difference": 0.05,
        },
        "operations": {
            "producer_solve": True,
            "additional_h_recovery_solve": False,
            "serialization_before_measurement": False,
            "mesh_generation": False,
            "projection": False,
            "coefficient_reordering": False,
            "rescaling": False,
        },
    }


def test_preflight_reopens_hashes_and_freezes_two_existing_inputs() -> None:
    contract = load_contract(CONTRACT_PATH)
    result = preflight(CONTRACT_PATH)
    assert [item["id"] for item in contract["artifacts"]] == [
        "fine",
        "air-large",
    ]
    assert result["status"] == "ready-to-run-bounded-producer-audit"
    assert result["inputs_byte_identical"] is True
    assert result["producer_solve_run"] is False
    assert result["d1_run"] is False


def test_native_recomputes_residual_and_dual_delta() -> None:
    native = _native()
    validate_native(native)
    native["stored_tesla_dual_residual"]["relative_residual"] = 0.04
    with pytest.raises(ProducerAuditError, match="relative residual"):
        validate_native(native)


def test_native_rejects_nonidentical_one_rank_true_sizes() -> None:
    native = _native()
    native["spaces"]["h_true_vsize"] += 1
    with pytest.raises(ProducerAuditError, match="one-rank H sizes differ"):
        validate_native(native)
