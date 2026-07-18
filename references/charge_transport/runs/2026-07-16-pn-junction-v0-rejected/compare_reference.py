#!/usr/bin/env python3
"""Compare independent ChargeTransport samples with the curated DEVSIM bundle."""

from __future__ import annotations

import bisect
import datetime as dt
import hashlib
import json
import math
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
REFERENCE_PATH = HERE / "output" / "reference-samples.json"
PRODUCTION_PATH = ROOT / "runs" / "2026-07-16-pn-junction-tracer" / "field-bundle.json"
BENCHMARK_PATH = ROOT / "benchmarks" / "pn-junction-1d-v0.json"
REPORT_PATH = HERE / "output" / "comparison-report.json"
COMMON_SAMPLE_COUNT = 201
CURRENT_PROFILE_RELATIVE_TARGET = 1.0e-2


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def interpolate(x: list[float], values: list[float], sample: float) -> float:
    index = bisect.bisect_right(x, sample) - 1
    if index < 0:
        return values[0]
    if index >= len(x) - 1:
        return values[-1]
    weight = (sample - x[index]) / (x[index + 1] - x[index])
    return values[index] + weight * (values[index + 1] - values[index])


def max_error(
    production_x: list[float],
    production_values: list[float],
    reference_x: list[float],
    reference_values: list[float],
    common_x: list[float],
    transform=lambda value: value,
) -> tuple[float, float]:
    errors = []
    for sample in common_x:
        production = transform(interpolate(production_x, production_values, sample))
        reference = transform(interpolate(reference_x, reference_values, sample))
        errors.append(abs(production - reference))
    observed = max(errors)
    return observed, common_x[errors.index(observed)]


def edge_value(nodes: list[float], values: list[float], sample: float) -> float:
    index = bisect.bisect_right(nodes, sample) - 1
    return values[min(max(index, 0), len(values) - 1)]


def gate(
    gate_id: str, observed: float, threshold: float, unit: str, state: str
) -> dict[str, Any]:
    return {
        "id": gate_id,
        "state_id": state,
        "passed": math.isfinite(observed) and observed <= threshold,
        "observed": observed,
        "threshold": threshold,
        "unit": unit,
    }


def compare() -> dict[str, Any]:
    benchmark = json.loads(BENCHMARK_PATH.read_text())
    reference = json.loads(REFERENCE_PATH.read_text())
    production = json.loads(PRODUCTION_PATH.read_text())

    if (
        reference["benchmark"]["id"] != benchmark["id"]
        or production["benchmark"]["id"] != benchmark["id"]
    ):
        raise ValueError("benchmark identity mismatch")
    if reference["benchmark"]["source_sha256"] != sha256(BENCHMARK_PATH):
        raise ValueError("reference benchmark byte hash mismatch")
    if production["validation"]["status"] != "accepted":
        raise ValueError("production bundle is not accepted by project validation")

    production_x = [float(node[0]) for node in production["mesh"]["nodes"]]
    length = float(benchmark["geometry"]["length_m"])
    common_x = [
        length * index / (COMMON_SAMPLE_COUNT - 1)
        for index in range(COMMON_SAMPLE_COUNT)
    ]
    common_edge_x = [
        length * (index + 0.5) / (COMMON_SAMPLE_COUNT - 1)
        for index in range(COMMON_SAMPLE_COUNT - 1)
    ]
    production_states = {state["id"]: state for state in production["states"]}
    reference_states = {state["id"]: state for state in reference["states"]}
    if production_states.keys() != reference_states.keys():
        raise ValueError("state coverage mismatch")

    targets = reference["comparison"]["targets"]
    gates: list[dict[str, Any]] = [
        gate(
            "reference-local-validation",
            0.0 if reference["local_validation"]["passed"] else 1.0,
            0.0,
            "boolean-failure-count",
            "all",
        )
    ]
    extrema: dict[str, Any] = {}
    field_pairs = (
        (
            "potential",
            "potential_v",
            "potential",
            float(targets["potential_max_abs_v"]),
            "V",
            lambda x: x,
        ),
        (
            "electron_density",
            "electron_density_per_m3",
            "electron-density-log10",
            float(targets["carrier_max_abs_decades"]),
            "decades",
            math.log10,
        ),
        (
            "hole_density",
            "hole_density_per_m3",
            "hole-density-log10",
            float(targets["carrier_max_abs_decades"]),
            "decades",
            math.log10,
        ),
    )
    for state_id in production_states:
        production_state = production_states[state_id]
        reference_state = reference_states[state_id]
        reference_x = reference_state["fields"]["x_m"]
        extrema[state_id] = {}
        for (
            production_name,
            reference_name,
            label,
            threshold,
            unit,
            transform,
        ) in field_pairs:
            production_values = production_state["fields"][production_name]["values"]
            reference_values = reference_state["fields"][reference_name]
            if transform is math.log10 and (
                min(production_values) <= 0 or min(reference_values) <= 0
            ):
                raise ValueError(f"non-positive carrier density in {state_id}")
            observed, location = max_error(
                production_x,
                production_values,
                reference_x,
                reference_values,
                common_x,
                transform,
            )
            result = gate(f"{state_id}-{label}", observed, threshold, unit, state_id)
            result["x_at_max_error_m"] = location
            gates.append(result)
            extrema[state_id][label] = {
                "max_abs_error": observed,
                "x_m": location,
                "unit": unit,
            }

        if state_id != "equilibrium":
            production_terminal = abs(
                float(
                    production_state["terminals"]["anode"][
                        "total_current_density_a_per_m2"
                    ]
                )
            )
            reference_terminal = abs(
                float(reference_state["terminal_current_density_a_per_m2"])
            )
            denominator = max(
                production_terminal, reference_terminal, float.fromhex("0x1.0p-1022")
            )
            relative_error = abs(production_terminal - reference_terminal) / denominator
            gates.append(
                gate(
                    f"{state_id}-terminal-current",
                    relative_error,
                    float(targets["terminal_current_relative"]),
                    "relative",
                    state_id,
                )
            )
            extrema[state_id]["terminal-current"] = {
                "production_a_per_m2": production_terminal,
                "reference_a_per_m2": reference_terminal,
                "relative_error": relative_error,
            }
            production_current = production_state["fields"]["total_current_density"][
                "values"
            ]
            reference_current = reference_state["fields"][
                "total_current_density_a_per_m2"
            ]
            profile_errors = []
            for sample in common_edge_x:
                production_value = edge_value(production_x, production_current, sample)
                reference_value = edge_value(reference_x, reference_current, sample)
                denominator = max(
                    abs(production_value),
                    abs(reference_value),
                    float.fromhex("0x1.0p-1022"),
                )
                profile_errors.append(
                    abs(production_value - reference_value) / denominator
                )
            profile_error = max(profile_errors)
            profile_location = common_edge_x[profile_errors.index(profile_error)]
            profile_gate = gate(
                f"{state_id}-total-current-profile",
                profile_error,
                CURRENT_PROFILE_RELATIVE_TARGET,
                "relative",
                state_id,
            )
            profile_gate["x_at_max_error_m"] = profile_location
            gates.append(profile_gate)
            extrema[state_id]["total-current-profile"] = {
                "max_relative_error": profile_error,
                "x_m": profile_location,
            }
        else:
            threshold = float(
                benchmark["acceptance"]["equilibrium_current_density_abs_a_per_m2"]
            )
            observed = abs(float(reference_state["terminal_current_density_a_per_m2"]))
            gates.append(
                gate(
                    "equilibrium-reference-current-floor",
                    observed,
                    threshold,
                    "A/m^2",
                    state_id,
                )
            )

    passed = all(item["passed"] for item in gates)
    return {
        "schema_version": "cross-solver-comparison/v0",
        "status": "accepted" if passed else "rejected",
        "generated_at_utc": dt.datetime.now(dt.UTC).isoformat().replace("+00:00", "Z"),
        "benchmark_id": benchmark["id"],
        "sources": {
            "production": {
                "path": str(PRODUCTION_PATH.relative_to(ROOT)),
                "sha256": sha256(PRODUCTION_PATH),
            },
            "reference": {
                "path": str(REFERENCE_PATH.relative_to(ROOT)),
                "sha256": sha256(REFERENCE_PATH),
            },
            "benchmark": {
                "path": str(BENCHMARK_PATH.relative_to(ROOT)),
                "sha256": sha256(BENCHMARK_PATH),
            },
        },
        "common_grid": {
            "definition": (
                "201 uniformly spaced physical-x samples including contacts "
                "and junction"
            ),
            "count": COMMON_SAMPLE_COUNT,
            "minimum_m": common_x[0],
            "maximum_m": common_x[-1],
            "nodal_interpolation": "piecewise-linear independently on each native mesh",
            "edge_sampling": (
                "200 uniform cell-centre cuts evaluated piecewise-constantly on "
                "each native edge mesh"
            ),
        },
        "gates": gates,
        "metrics": extrema,
        "limitations": [
            (
                "This report compares the current frozen meshes; it is not a "
                "mesh-convergence study."
            ),
            (
                "Equilibrium terminal current uses an absolute floor because "
                "relative error is undefined at zero current."
            ),
        ],
    }


def main() -> int:
    report = compare()
    REPORT_PATH.parent.mkdir(parents=True, exist_ok=True)
    pending = REPORT_PATH.with_suffix(".json.pending")
    pending.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    pending.replace(REPORT_PATH)
    print(f"{report['status']}: wrote {REPORT_PATH}")
    for item in report["gates"]:
        print(
            f"{'PASS' if item['passed'] else 'FAIL'} {item['id']}: "
            f"{item['observed']:.9g} <= {item['threshold']:.9g} {item['unit']}"
        )
    return 0 if report["status"] == "accepted" else 1


if __name__ == "__main__":
    raise SystemExit(main())
