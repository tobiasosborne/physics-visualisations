from __future__ import annotations

import copy

import pytest

from physics_visualisations import charge_transport_3d_tracer_v6_evidence as v6
from physics_visualisations.charge_transport_3d_tracer_v6_evidence_v1 import (
    DEFAULT_AUDIT_DIR,
    DEFAULT_CORRECTION,
    ChargeTransport3DV6EvidenceV1Error,
    _corrected_gates,
    _corrected_validate_result,
    _export_recomputed_result,
    _validate_audit_output,
    validate_audit,
    validate_correction,
)
from physics_visualisations.io import load_json, sha256_bytes


def test_v6_evidence_v1_reproduces_only_export_diagnostic_blocker() -> None:
    correction = validate_correction(DEFAULT_CORRECTION)
    contract = load_json(v6.DEFAULT_BENCHMARK)
    result_path = v6.DEFAULT_RUN_DIR / "raw" / "result.json"
    result = load_json(result_path)
    original = copy.deepcopy(result)
    recomputed, discrepancies = _export_recomputed_result(contract, result)
    assert result == original
    assert discrepancies["equilibrium.mass_action_max_abs_log_error"] == {
        "producer_double64_pre_export": 3.9999999999999997e-32,
        "recomputed_float64_export": 2.2204460492503136e-16,
    }
    assert recomputed["states"][0]["raw_nodes"] == result["states"][0]["raw_nodes"]
    validated = _corrected_validate_result(
        contract,
        result_path,
        sha256_bytes(v6.DEFAULT_BENCHMARK.read_bytes()),
    )
    assert validated == result
    assert correction["correction_policy"]["pde_solver_rerun"] is False


def test_all_19_v6_gates_pass_from_independent_float64_exports() -> None:
    contract = load_json(v6.DEFAULT_BENCHMARK)
    result = load_json(v6.DEFAULT_RUN_DIR / "raw" / "result.json")
    gates = _corrected_gates(contract, result)
    gate_map = {gate["name"]: gate for gate in gates}
    assert len(gates) == 19
    assert {gate["status"] for gate in gates} == {"passed"}
    assert gate_map["equilibrium_current_density_abs_a_per_m2"]["measured"] == (
        2.5251631687823276e-11
    )
    assert gate_map["equilibrium_mass_action_max_abs_log_error"]["measured"] == (
        2.2204460492503136e-16
    )


def test_complete_no_solve_audit_reopens_and_detects_digest_mutation() -> None:
    correction = load_json(DEFAULT_CORRECTION)
    output = validate_audit(DEFAULT_CORRECTION, DEFAULT_AUDIT_DIR)
    assert output["pde_solve_performed"] is False
    assert (
        output["audit"]["data_digest_before"]
        == output["audit"]["data_digest_after_unknowns"]
    )
    broken = copy.deepcopy(output)
    broken["audit"]["target_unknown_digest"] = "0" * 64
    with pytest.raises(ChargeTransport3DV6EvidenceV1Error, match="audit"):
        _validate_audit_output(
            correction,
            broken,
            sha256_bytes(v6.DEFAULT_BENCHMARK.read_bytes()),
        )
