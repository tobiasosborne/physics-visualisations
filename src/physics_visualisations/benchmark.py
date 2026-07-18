"""Load and structurally validate frozen benchmark specifications."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator

from .io import load_json, sha256_json

ROOT = Path(__file__).resolve().parents[2]
SCHEMA_PATH = ROOT / "schemas" / "benchmark.schema.json"


def load_benchmark(path: Path) -> tuple[dict[str, Any], str]:
    benchmark = load_json(path)
    schema = load_json(SCHEMA_PATH)
    Draft202012Validator(schema).validate(benchmark)
    _validate_semantics(benchmark)
    return benchmark, sha256_json(benchmark)


def _validate_semantics(benchmark: dict[str, Any]) -> None:
    geometry = benchmark["geometry"]
    if geometry["junction_position_m"] >= geometry["length_m"]:
        raise ValueError("junction_position_m must lie inside the device")

    states = benchmark["states"]
    if [state["id"] for state in states] != ["equilibrium", "forward-0p1V"]:
        raise ValueError("benchmark states must be equilibrium then forward-0p1V")

    if states[0]["anode_bias_v"] != states[0]["cathode_bias_v"]:
        raise ValueError("equilibrium contacts must have equal bias")

    allowed = benchmark["validity_envelope"]["allowed_state_ids"]
    if allowed != [state["id"] for state in states]:
        raise ValueError("validity envelope and state list disagree")
