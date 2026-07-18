import copy
import json
from pathlib import Path

import pytest

from physics_visualisations.io import sha256_json
from physics_visualisations.validation import ValidationFailure, validate_bundle

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "viewer" / "public" / "data" / "pn-junction-1d-v0.field-bundle.json"
BENCHMARK = ROOT / "benchmarks" / "pn-junction-1d-v0.json"


def load_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def test_committed_bundle_passes_all_numeric_gates() -> None:
    report = validate_bundle(load_json(FIXTURE), load_json(BENCHMARK))
    assert report["status"] == "accepted"
    assert report["gates"]
    assert all(gate["passed"] for gate in report["gates"])


def test_negative_carrier_density_is_rejected() -> None:
    bundle = load_json(FIXTURE)
    broken = copy.deepcopy(bundle)
    field = broken["states"][0]["fields"]["electron_density"]
    field["values"][10] = -1.0
    field["min"] = -1.0
    broken["hashes"]["state_data_sha256"] = sha256_json(broken["states"])
    with pytest.raises(ValidationFailure, match="positive-carriers"):
        validate_bundle(broken, load_json(BENCHMARK))


def test_nonconverged_state_is_rejected() -> None:
    bundle = load_json(FIXTURE)
    broken = copy.deepcopy(bundle)
    broken["states"][1]["solver"]["converged"] = False
    broken["hashes"]["state_data_sha256"] = sha256_json(broken["states"])
    with pytest.raises(ValidationFailure, match="solver-converged"):
        validate_bundle(broken, load_json(BENCHMARK))
