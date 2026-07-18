from __future__ import annotations

from physics_visualisations import charge_transport_3d_tracer_v5_evidence as v5
from physics_visualisations.charge_transport_3d_tracer_v5_evidence_v1 import (
    DEFAULT_CORRECTION,
    _match_coordinates,
    validate_correction,
    validate_screen,
)
from physics_visualisations.io import load_json


def test_correction_reproduces_only_binary64_coordinate_blocker() -> None:
    correction = validate_correction(DEFAULT_CORRECTION)
    contract = load_json(v5.DEFAULT_BENCHMARK)
    result = load_json(v5.DEFAULT_RUN_DIR / "raw" / "result.json")
    normalized, mismatch_count = _match_coordinates(contract, result)
    assert mismatch_count > 0
    for original_state, normalized_state in zip(
        result["states"], normalized["states"], strict=True
    ):
        assert (
            original_state["raw_nodes"]["potential_v"]
            == normalized_state["raw_nodes"]["potential_v"]
        )
        assert (
            original_state["raw_nodes"]["electron_density_per_m3"]
            == (normalized_state["raw_nodes"]["electron_density_per_m3"])
        )
        assert (
            original_state["raw_nodes"]["hole_density_per_m3"]
            == normalized_state["raw_nodes"]["hole_density_per_m3"]
        )
        assert original_state["sections"] == normalized_state["sections"]
        assert original_state["terminal"] == normalized_state["terminal"]
        assert original_state["diagnostics"] == normalized_state["diagnostics"]
    assert correction["correction_policy"]["solver_rerun"] is False


def test_corrected_seal_reopens_as_narrow_scientific_rejection() -> None:
    report = validate_screen(DEFAULT_CORRECTION, v5.DEFAULT_REPORT)
    failed = [gate for gate in report["gates"] if gate["status"] == "failed"]
    assert report["status"] == "rejected-scientific-gates"
    assert [gate["name"] for gate in failed] == [
        "equilibrium_current_density_abs_a_per_m2"
    ]
