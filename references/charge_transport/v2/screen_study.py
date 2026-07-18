#!/usr/bin/env python3
"""Screen the v2 reverse-bias mesh trend before authorizing a full sweep."""

# ruff: noqa: E501 -- literal SVG elements are kept one element per line.

from __future__ import annotations

import bisect
import csv
import hashlib
import json
import math
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
STUDY_PATH = HERE / "output" / "mesh-study.json"
PRODUCTION_PATH = (
    ROOT / "runs" / "2026-07-16-pn-junction-dc-sweep-v0" / "field-bundle.json"
)
REPORT_PATH = HERE / "output" / "reverse-screen.json"
CSV_PATH = HERE / "output" / "reverse-error-profile.csv"
SVG_PATH = HERE / "output" / "reverse-error-profile.svg"

# Frozen before the v2 mesh study is run; identical to the full comparison.
STATE_ID = "reverse-0p5V"
COMMON_NODE_COUNT = 201
CARRIER_COMPARISON_FLOOR_PER_M3 = 1.0e6
POTENTIAL_MAX_ABS_V = 1.0e-3
CARRIER_MAX_ABS_DECADES = 2.0e-2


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


def gate(
    gate_id: str,
    observed: float,
    threshold: float,
    unit: str,
    comparison: str = "<=",
) -> dict[str, Any]:
    if comparison == "<=":
        passed = math.isfinite(observed) and observed <= threshold
    elif comparison == "<":
        passed = math.isfinite(observed) and observed < threshold
    else:
        raise ValueError(f"unsupported comparison {comparison}")
    return {
        "id": gate_id,
        "observed": observed,
        "comparison": comparison,
        "threshold": threshold,
        "unit": unit,
        "passed": passed,
    }


def svg_profile(rows: list[dict[str, float]]) -> str:
    width, height = 960, 540
    left, right, top, bottom = 80, 30, 45, 65
    plot_width = width - left - right
    plot_height = height - top - bottom
    x_values = [row["x_m"] * 1.0e6 for row in rows]
    series = {
        "fine electron": ("#b45309", [row["fine_electron_decades"] for row in rows]),
        "ultrafine electron": (
            "#ea580c",
            [row["ultrafine_electron_decades"] for row in rows],
        ),
        "fine hole": ("#1d4ed8", [row["fine_hole_decades"] for row in rows]),
        "ultrafine hole": (
            "#0284c7",
            [row["ultrafine_hole_decades"] for row in rows],
        ),
    }
    y_max = max(
        CARRIER_MAX_ABS_DECADES * 1.25,
        max(value for _, values in series.values() for value in values) * 1.05,
    )

    def x_position(value: float) -> float:
        return left + plot_width * (value - min(x_values)) / (
            max(x_values) - min(x_values)
        )

    def y_position(value: float) -> float:
        return top + plot_height * (1.0 - value / y_max)

    paths = []
    legend = []
    for index, (label, (colour, values)) in enumerate(series.items()):
        points = " ".join(
            f"{x_position(x):.2f},{y_position(y):.2f}"
            for x, y in zip(x_values, values, strict=True)
        )
        paths.append(
            f'<polyline fill="none" stroke="{colour}" stroke-width="2" '
            f'points="{points}" />'
        )
        legend_y = top + 18 * index
        legend.append(
            f'<line x1="{left + 15}" y1="{legend_y}" x2="{left + 45}" '
            f'y2="{legend_y}" stroke="{colour}" stroke-width="3" />'
            f'<text x="{left + 52}" y="{legend_y + 4}" font-size="13">'
            f"{label}</text>"
        )
    threshold_y = y_position(CARRIER_MAX_ABS_DECADES)
    return f"""<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">
<rect width="100%" height="100%" fill="white" />
<text x="{width / 2}" y="25" text-anchor="middle" font-size="18">-0.5 V carrier log-error profile</text>
<line x1="{left}" y1="{top + plot_height}" x2="{left + plot_width}" y2="{top + plot_height}" stroke="black" />
<line x1="{left}" y1="{top}" x2="{left}" y2="{top + plot_height}" stroke="black" />
<line x1="{left}" y1="{threshold_y:.2f}" x2="{left + plot_width}" y2="{threshold_y:.2f}" stroke="#991b1b" stroke-dasharray="7 5" />
<text x="{left + plot_width - 5}" y="{threshold_y - 7:.2f}" text-anchor="end" fill="#991b1b" font-size="12">0.02-decade gate</text>
{"".join(paths)}
{"".join(legend)}
<text x="{width / 2}" y="{height - 18}" text-anchor="middle" font-size="14">x (µm)</text>
<text x="18" y="{height / 2}" transform="rotate(-90 18 {height / 2})" text-anchor="middle" font-size="14">absolute log10 error (decades)</text>
<text x="{left}" y="{top + plot_height + 25}" font-size="12">{min(x_values):.3f}</text>
<text x="{left + plot_width}" y="{top + plot_height + 25}" text-anchor="end" font-size="12">{max(x_values):.3f}</text>
<text x="{left - 10}" y="{top + plot_height}" text-anchor="end" font-size="12">0</text>
<text x="{left - 10}" y="{top + 5}" text-anchor="end" font-size="12">{y_max:.3f}</text>
</svg>
"""


def screen() -> tuple[dict[str, Any], list[dict[str, float]]]:
    study = json.loads(STUDY_PATH.read_text())
    production = json.loads(PRODUCTION_PATH.read_text())
    levels = study["body"]["levels"]
    if [level["id"] for level in levels] != ["fine", "ultrafine"]:
        raise ValueError("unexpected v2 mesh levels")
    production_state = next(
        state for state in production["states"] if state["id"] == STATE_ID
    )
    production_x = [float(node[0]) for node in production["mesh"]["nodes"]]
    length_m = production_x[-1]
    common_x = [
        length_m * index / (COMMON_NODE_COUNT - 1) for index in range(COMMON_NODE_COUNT)
    ]
    production_fields = {
        name: [float(value) for value in production_state["fields"][name]["values"]]
        for name in ("potential", "electron_density", "hole_density")
    }
    for name in production_fields:
        if production_state["fields"][name]["association"] != "node":
            raise ValueError(f"production {name} is not node-associated")

    rows = [{"x_m": sample} for sample in common_x]
    metrics: dict[str, Any] = {}
    gates: list[dict[str, Any]] = []
    for level in levels:
        level_id = str(level["id"])
        state = next(item for item in level["states"] if item["id"] == STATE_ID)
        reference_x = [float(value) for value in state["fields"]["x_m"]]
        metrics[level_id] = {}
        for production_name, reference_name in (
            ("potential", "potential_v"),
            ("electron_density", "electron_density_per_m3"),
            ("hole_density", "hole_density_per_m3"),
        ):
            reference_values = [
                float(value) for value in state["fields"][reference_name]
            ]
            errors: list[tuple[float, float]] = []
            excluded = 0
            for index, sample in enumerate(common_x):
                production_value = interpolate(
                    production_x, production_fields[production_name], sample
                )
                reference_value = interpolate(reference_x, reference_values, sample)
                if production_name == "potential":
                    error = abs(production_value - reference_value)
                    rows[index][f"{level_id}_potential_v"] = error
                elif (
                    min(production_value, reference_value)
                    < CARRIER_COMPARISON_FLOOR_PER_M3
                ):
                    excluded += 1
                    continue
                else:
                    error = abs(
                        math.log10(production_value) - math.log10(reference_value)
                    )
                    carrier = production_name.removesuffix("_density")
                    rows[index][f"{level_id}_{carrier}_decades"] = error
                errors.append((error, sample))
            observed, location = max(errors)
            metrics[level_id][production_name] = {
                "max_abs_error": observed,
                "x_at_max_error_m": location,
                "included_samples": len(errors),
                "floor_excluded_samples": excluded,
                "unit": "V" if production_name == "potential" else "decades",
            }
            gates.append(
                gate(
                    f"{level_id}:{production_name}:no-floor-exclusions",
                    float(excluded),
                    0.0,
                    "sample-count",
                )
            )

    for name, threshold, unit in (
        ("potential", POTENTIAL_MAX_ABS_V, "V"),
        ("electron_density", CARRIER_MAX_ABS_DECADES, "decades"),
        ("hole_density", CARRIER_MAX_ABS_DECADES, "decades"),
    ):
        gates.append(
            gate(
                f"ultrafine:{name}:cross-solver-screen",
                float(metrics["ultrafine"][name]["max_abs_error"]),
                threshold,
                unit,
            )
        )
        if name != "potential":
            gates.append(
                gate(
                    f"{name}:strict-downward-mesh-trend",
                    float(metrics["ultrafine"][name]["max_abs_error"]),
                    float(metrics["fine"][name]["max_abs_error"]),
                    "decades",
                    comparison="<",
                )
            )
    accepted = all(item["passed"] for item in gates)
    return (
        {
            "schema_version": "charge-transport-v2-reverse-screen/0",
            "status": "accepted" if accepted else "rejected",
            "purpose": (
                "authorize the expensive full 11-state ultrafine sweep only after "
                "the worst v1 reverse-bias state trends down and passes unchanged gates"
            ),
            "state_id": STATE_ID,
            "sources": {
                "study": {
                    "path": str(STUDY_PATH.relative_to(ROOT)),
                    "sha256": sha256(STUDY_PATH),
                },
                "production": {
                    "path": str(PRODUCTION_PATH.relative_to(ROOT)),
                    "sha256": sha256(PRODUCTION_PATH),
                },
            },
            "common_grid": {
                "association": "node",
                "count": COMMON_NODE_COUNT,
                "carrier_floor_per_m3": CARRIER_COMPARISON_FLOOR_PER_M3,
                "definition": "uniform physical-x samples including contacts and junction",
            },
            "metrics": metrics,
            "gates": gates,
        },
        rows,
    )


def main() -> int:
    report, rows = screen()
    pending = REPORT_PATH.with_suffix(".json.pending")
    pending.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    pending.replace(REPORT_PATH)
    with CSV_PATH.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    SVG_PATH.write_text(svg_profile(rows))
    print(f"{report['status']}: wrote {REPORT_PATH}")
    for item in report["gates"]:
        print(
            f"{'PASS' if item['passed'] else 'FAIL'} {item['id']}: "
            f"{item['observed']:.9g} {item['comparison']} "
            f"{item['threshold']:.9g} {item['unit']}"
        )
    return 0 if report["status"] == "accepted" else 1


if __name__ == "__main__":
    raise SystemExit(main())
