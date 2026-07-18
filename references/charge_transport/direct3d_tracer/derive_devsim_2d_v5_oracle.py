"""Derive the frozen 17-point v5 oracle from a jq-reduced DEVSIM 2D bundle.

Expected stdin is produced without changing numeric values by:

    jq -c '<the projection frozen in the v5 benchmark>' FIELD_BUNDLE

The full jq projection is retained in the benchmark's oracle derivation
command so this module remains readable and lintable.
"""

from __future__ import annotations

import json
import math
import sys
from typing import Any

SOURCE = {
    "path": "runs/2026-07-16-pn-junction-2d-symmetry-v2/field-bundle.json",
    "sha256": "48ec1890143b0e14ace9cc9bb72b71593b04c8a600f1be70d9cdfe3d9fee3356",
}
TARGET_X = [4.0e-6 * index / 16 for index in range(17)]


def interpolate(x: list[float], values: list[float], sample: float) -> float:
    """Piecewise-linear interpolation without extrapolation."""
    if sample == x[0]:
        return values[0]
    if sample == x[-1]:
        return values[-1]
    upper = next(index for index, value in enumerate(x) if value >= sample)
    lower = upper - 1
    weight = (sample - x[lower]) / (x[upper] - x[lower])
    return values[lower] + weight * (values[upper] - values[lower])


def derive(source: dict[str, Any]) -> dict[str, Any]:
    """Transverse-average source planes, then sample the frozen x coordinates."""
    nodes = source["nodes"]
    states = {state["id"]: state for state in source["states"]}
    if set(states) != {"equilibrium", "forward-0p1V"}:
        raise ValueError("source state inventory changed")
    groups: dict[float, list[int]] = {}
    for index, node in enumerate(nodes):
        groups.setdefault(round(float(node[0]), 18), []).append(index)
    source_x = sorted(groups)
    if source_x[0] != 0.0 or source_x[-1] != 4.0e-6:
        raise ValueError("source x envelope changed")

    derived_states = []
    for identifier in ("equilibrium", "forward-0p1V"):
        state = states[identifier]
        output: dict[str, Any] = {
            "id": identifier,
            "terminal_current_density_a_per_m2": state[
                "terminal_current_density_a_per_m2"
            ],
        }
        for field, logarithmic in (
            ("potential_v", False),
            ("electron_density_per_m3", True),
            ("hole_density_per_m3", True),
        ):
            values = state[field]
            if len(values) != len(nodes):
                raise ValueError(f"source association changed: {field}")
            plane_values = [
                sum(values[index] for index in groups[x]) / len(groups[x])
                for x in source_x
            ]
            if logarithmic:
                if min(plane_values) <= 0.0:
                    raise ValueError(f"non-positive source carrier: {field}")
                samples = [
                    10.0
                    ** interpolate(
                        source_x,
                        [math.log10(value) for value in plane_values],
                        sample,
                    )
                    for sample in TARGET_X
                ]
            else:
                samples = [
                    interpolate(source_x, plane_values, sample) for sample in TARGET_X
                ]
            output[field] = samples
        derived_states.append(output)
    return {
        "schema_version": "devsim-2d-direct3d-oracle/v5",
        "source_bundle": SOURCE,
        "sampling": {
            "x_m": TARGET_X,
            "source_plane_reduction": (
                "arithmetic mean over all nodes at x rounded to 18 decimal places"
            ),
            "potential_interpolation": "piecewise-linear in x",
            "carrier_interpolation": "piecewise-linear in log10 density versus x",
            "potential_gauge": "native shared ohmic-contact gauge; no fitted offset",
        },
        "states": derived_states,
    }


def main() -> None:
    value = derive(json.load(sys.stdin))
    json.dump(value, sys.stdout, indent=2, sort_keys=True, allow_nan=False)
    sys.stdout.write("\n")


if __name__ == "__main__":
    main()
