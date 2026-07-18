import copy
import hashlib
from pathlib import Path

import pytest

from physics_visualisations.dc_study import (
    StudyValidationFailure,
    evaluate_study_result,
    load_study_spec,
    validate_study_result,
)
from physics_visualisations.io import load_json, sha256_json

ROOT = Path(__file__).resolve().parents[1]
SPEC_PATH = ROOT / "benchmarks" / "pn-junction-1d-dc-study-v1.json"
RESULT_PATH = ROOT / "runs" / "2026-07-16-pn-junction-dc-study-v1" / "study-result.json"
REJECTED_SPEC_PATH = ROOT / "benchmarks" / "pn-junction-1d-dc-study-v0.json"
REJECTED_RESULT_PATH = (
    ROOT / "runs" / "2026-07-16-pn-junction-dc-study-v0-rejected" / "study-result.json"
)


def test_study_spec_freezes_envelope_denominators_and_refinement() -> None:
    spec, _ = load_study_spec(SPEC_PATH)
    assert spec["bias_sweep"]["accepted_biases_v"] == [
        -0.5,
        -0.4,
        -0.3,
        -0.2,
        -0.1,
        0.0,
        0.1,
        0.2,
        0.3,
        0.4,
        0.5,
    ]
    assert spec["observable_definitions"]["current_relative_difference"] == {
        "formula": "abs(a-b)/max(abs(a),abs(b),floor)",
        "floor_a_per_m2": 1e-30,
    }
    assert [level["id"] for level in spec["mesh_refinement"]["levels"]] == [
        "coarse",
        "medium",
        "fine",
    ]
    assert all(
        path["disposition"] == "excluded"
        for path in spec["bias_sweep"]["diagnostic_paths"]
    )
    assert (
        spec["observable_definitions"]["electric_field_overlap_relative_l2"][
            "integration"
        ]
        == "exact-over-union-of-the-two-edge-partitions"
    )


def test_rejected_v0_candidate_remains_rejected_evidence() -> None:
    spec, _ = load_study_spec(REJECTED_SPEC_PATH)
    result = load_json(REJECTED_RESULT_PATH)
    report = evaluate_study_result(result, spec)
    assert report["status"] == "rejected"
    assert any(
        not gate["passed"] and "electric-field-probes" in gate["id"]
        for gate in report["gates"]
    )
    with pytest.raises(StudyValidationFailure, match="mesh-electric-field-probes"):
        validate_study_result(result, spec)


def test_curated_dc_study_passes_all_frozen_gates() -> None:
    spec, _ = load_study_spec(SPEC_PATH)
    result = load_json(RESULT_PATH)
    report = validate_study_result(result, spec)
    assert report["status"] == "accepted"
    assert all(gate["passed"] for gate in report["gates"])
    assert {item["bias_v"] for item in result["diagnostic_states"]} == {
        -1.0,
        0.6,
        0.7,
    }
    assert all(
        item["disposition"] == "excluded" for item in result["diagnostic_states"]
    )


def test_raw_observables_are_separate_from_recomputed_comparisons() -> None:
    run_dir = RESULT_PATH.parent
    raw = load_json(run_dir / "raw-study-result.json")
    final = load_json(RESULT_PATH)
    assert raw["validation"]["status"] == "pending"
    assert "electric_field_edge_values_v_per_m" in raw["mesh_runs"][0]["states"][0]
    assert "edge_partition_x_m" in raw["mesh_runs"][0]
    assert all("passed" not in item for item in raw["mesh_comparisons"])
    assert final["validation"]["status"] == "accepted"
    assert (
        final["validation"]["report_sha256"]
        == hashlib.sha256((run_dir / "validation-report.json").read_bytes()).hexdigest()
    )


def test_excess_low_injection_state_is_rejected() -> None:
    spec, _ = load_study_spec(SPEC_PATH)
    broken = copy.deepcopy(load_json(RESULT_PATH))
    broken["mesh_runs"][2]["states"][-1]["low_injection_ratio"] = 0.02
    broken["hashes"]["scientific_data_sha256"] = sha256_json(
        {
            "mesh_runs": broken["mesh_runs"],
            "tolerance_runs": broken["tolerance_runs"],
            "diagnostic_states": broken["diagnostic_states"],
        }
    )
    with pytest.raises(StudyValidationFailure, match="low-injection"):
        validate_study_result(broken, spec)


def test_mesh_current_mutation_is_detected() -> None:
    spec, _ = load_study_spec(SPEC_PATH)
    broken = copy.deepcopy(load_json(RESULT_PATH))
    comparison = broken["mesh_comparisons"][0]
    comparison["terminal_current_relative_change"] = 0.01
    broken["hashes"]["comparison_data_sha256"] = sha256_json(
        {
            "mesh_comparisons": broken["mesh_comparisons"],
            "tolerance_comparisons": broken["tolerance_comparisons"],
            "asymptotic_indicators": broken["asymptotic_indicators"],
        }
    )
    with pytest.raises(StudyValidationFailure, match="mesh-terminal-current"):
        validate_study_result(broken, spec)


def test_nonuniform_raw_current_edge_is_rejected_after_summary_rehash() -> None:
    spec, _ = load_study_spec(SPEC_PATH)
    broken = copy.deepcopy(load_json(RESULT_PATH))
    state = broken["mesh_runs"][2]["states"][-1]
    values = state["total_current_density_edge_values_a_per_m2"]
    values[10] *= 1.1
    state["current_density_min_a_per_m2"] = min(values)
    state["current_density_max_a_per_m2"] = max(values)
    state["current_density_max_abs_a_per_m2"] = max(abs(value) for value in values)
    state["current_uniformity_relative_error"] = (max(values) - min(values)) / state[
        "current_density_max_abs_a_per_m2"
    ]
    broken["hashes"]["scientific_data_sha256"] = sha256_json(
        {
            "mesh_runs": broken["mesh_runs"],
            "tolerance_runs": broken["tolerance_runs"],
            "diagnostic_states": broken["diagnostic_states"],
        }
    )
    with pytest.raises(StudyValidationFailure, match="current-uniformity"):
        validate_study_result(broken, spec)
