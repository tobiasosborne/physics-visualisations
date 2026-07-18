import copy
import hashlib
from pathlib import Path

import pytest

from physics_visualisations.dc_sweep import (
    SweepValidationFailure,
    load_sweep_spec,
    validate_sweep_bundle,
)
from physics_visualisations.io import load_json, sha256_json

ROOT = Path(__file__).resolve().parents[1]
SPEC_PATH = ROOT / "benchmarks" / "pn-junction-1d-dc-sweep-v0.json"
RUN_DIR = ROOT / "runs" / "2026-07-16-pn-junction-dc-sweep-v0"
BUNDLE_PATH = RUN_DIR / "field-bundle.json"
FIXTURE_PATH = (
    ROOT / "viewer" / "public" / "data" / "pn-junction-1d-dc-sweep-v0.field-bundle.json"
)


def test_sweep_spec_freezes_exact_accepted_states_and_fine_mesh() -> None:
    spec, _ = load_sweep_spec(SPEC_PATH)
    assert [state["anode_bias_v"] for state in spec["states"]] == [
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
    assert spec["mesh"]["study_level"] == "fine"
    assert spec["mesh"]["expected_node_count"] == 2147


def test_curated_sweep_reproduces_the_accepted_study() -> None:
    spec, _ = load_sweep_spec(SPEC_PATH)
    bundle = load_json(BUNDLE_PATH)
    report = validate_sweep_bundle(bundle, spec)
    assert report["status"] == "accepted"
    assert all(gate["passed"] for gate in report["gates"])
    assert [state["id"] for state in bundle["states"]] == [
        state["id"] for state in spec["states"]
    ]
    assert BUNDLE_PATH.read_bytes() == FIXTURE_PATH.read_bytes()
    assert (
        bundle["validation"]["report_sha256"]
        == hashlib.sha256((RUN_DIR / "validation-report.json").read_bytes()).hexdigest()
    )


def test_sweep_excludes_every_diagnostic_bias() -> None:
    spec, _ = load_sweep_spec(SPEC_PATH)
    bundle = load_json(BUNDLE_PATH)
    accepted = {state["anode_bias_v"] for state in spec["states"]}
    assert accepted == {
        state["bias"]["anode_minus_cathode_v"] for state in bundle["states"]
    }
    assert {-1.0, 0.6, 0.7}.isdisjoint(accepted)


def test_raw_current_nonuniformity_mutation_is_rejected() -> None:
    spec, _ = load_sweep_spec(SPEC_PATH)
    broken = copy.deepcopy(load_json(BUNDLE_PATH))
    field = broken["states"][-1]["fields"]["total_current_density"]
    field["values"][10] *= 1.1
    field["min"] = min(field["values"])
    field["max"] = max(field["values"])
    broken["hashes"]["state_data_sha256"] = sha256_json(broken["states"])
    with pytest.raises(SweepValidationFailure, match="current-uniformity"):
        validate_sweep_bundle(broken, spec)


def test_out_of_envelope_state_is_rejected_even_after_rehash() -> None:
    spec, _ = load_sweep_spec(SPEC_PATH)
    broken = copy.deepcopy(load_json(BUNDLE_PATH))
    broken["states"][-1]["bias"]["anode_v"] = 0.7
    broken["states"][-1]["bias"]["anode_minus_cathode_v"] = 0.7
    broken["hashes"]["state_data_sha256"] = sha256_json(broken["states"])
    with pytest.raises(SweepValidationFailure, match="state-contract"):
        validate_sweep_bundle(broken, spec)
