"""Fast contract and precision-mutation tests for the v2 reference lane."""

from __future__ import annotations

import copy
import importlib.util
import json
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


COMPARE = load_module("charge_transport_compare_v2", HERE / "compare_v2.py")
SCREEN = load_module("charge_transport_screen_v2", HERE / "screen_study.py")
PRECISION_PATH = (
    ROOT
    / "runs"
    / "2026-07-16-charge-transport-v1-rejected"
    / "artifacts"
    / "precision-probe.json"
)


def test_float64_precision_control_is_a_detected_mutation() -> None:
    probe = json.loads(PRECISION_PATH.read_text())
    float_state = next(
        state
        for state in probe["body"]["Float64"]["states"]
        if state["id"] == "forward-0p1V"
    )
    double_state = next(
        state
        for state in probe["body"]["Double64"]["states"]
        if state["id"] == "forward-0p1V"
    )
    threshold = COMPARE.LOCAL_CONSERVATION_MAX_RELATIVE
    assert float_state["diagnostics"]["cut_current_uniformity_relative"] > threshold
    assert double_state["diagnostics"]["cut_current_uniformity_relative"] <= threshold

    accepted_reference = {"precision": "Double64"}
    COMPARE.require_double64(accepted_reference)
    mutated_reference = copy.deepcopy(accepted_reference)
    mutated_reference["precision"] = "Float64"
    with pytest.raises(ValueError, match="did not use Double64"):
        COMPARE.require_double64(mutated_reference)


def test_predeclared_screen_and_full_comparison_gates_are_identical() -> None:
    assert SCREEN.COMMON_NODE_COUNT == COMPARE.COMMON_NODE_COUNT == 201
    assert (
        SCREEN.CARRIER_COMPARISON_FLOOR_PER_M3
        == COMPARE.CARRIER_COMPARISON_FLOOR_PER_M3
        == 1.0e6
    )
    assert SCREEN.POTENTIAL_MAX_ABS_V == COMPARE.POTENTIAL_MAX_ABS_V == 1.0e-3
    assert SCREEN.CARRIER_MAX_ABS_DECADES == COMPARE.CARRIER_MAX_ABS_DECADES == 2.0e-2
