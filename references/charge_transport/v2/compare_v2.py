#!/usr/bin/env python3
"""Validate the Double64 reference and compare it to the accepted DEVSIM sweep."""

from __future__ import annotations

import bisect
import datetime as dt
import hashlib
import json
import math
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
OUTPUT = HERE / "output"
BENCHMARK_PATH = ROOT / "benchmarks" / "pn-junction-1d-v0.json"
SWEEP_SPEC_PATH = ROOT / "benchmarks" / "pn-junction-1d-dc-sweep-v0.json"
PRODUCTION_PATH = (
    ROOT / "runs" / "2026-07-16-pn-junction-dc-sweep-v0" / "field-bundle.json"
)
REFERENCE_PATH = OUTPUT / "reference-sweep.json"
MESH_STUDY_PATH = OUTPUT / "mesh-study.json"
PRECISION_PROBE_PATH = (
    ROOT
    / "runs"
    / "2026-07-16-charge-transport-v1-rejected"
    / "artifacts"
    / "precision-probe.json"
)
REPORT_PATH = OUTPUT / "comparison-report.json"

# Frozen before the v2 full-sweep result is generated; unchanged from v1.
COMMON_NODE_COUNT = 201
CARRIER_COMPARISON_FLOOR_PER_M3 = 1.0e6
POTENTIAL_MAX_ABS_V = 1.0e-3
CARRIER_MAX_ABS_DECADES = 2.0e-2
TERMINAL_CURRENT_MAX_RELATIVE = 1.0e-2
CURRENT_PROFILE_MAX_RELATIVE = 1.0e-2
LOCAL_CONSERVATION_MAX_RELATIVE = 1.0e-6
MESH_TERMINAL_CHANGE_MAX_RELATIVE = 5.0e-3
EQUILIBRIUM_CURRENT_MAX_ABS_A_PER_M2 = 1.0e-10


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def canonical_float_hash(values: list[float]) -> str:
    payload = "\n".join(float(value).hex() for value in values).encode()
    return hashlib.sha256(payload).hexdigest()


def interpolate(x: list[float], values: list[float], sample: float) -> float:
    index = bisect.bisect_right(x, sample) - 1
    if index < 0:
        return values[0]
    if index >= len(x) - 1:
        return values[-1]
    weight = (sample - x[index]) / (x[index + 1] - x[index])
    return values[index] + weight * (values[index + 1] - values[index])


def edge_value(nodes: list[float], values: list[float], sample: float) -> float:
    index = bisect.bisect_right(nodes, sample) - 1
    return values[min(max(index, 0), len(values) - 1)]


def gate(
    gate_id: str,
    observed: float,
    threshold: float,
    unit: str,
    *,
    state_id: str = "all",
    comparison: str = "<=",
) -> dict[str, Any]:
    if comparison == "<=":
        passed = math.isfinite(observed) and observed <= threshold
    elif comparison == ">":
        passed = math.isfinite(observed) and observed > threshold
    else:
        raise ValueError(f"unsupported comparison {comparison}")
    return {
        "id": gate_id,
        "state_id": state_id,
        "comparison": comparison,
        "observed": observed,
        "threshold": threshold,
        "unit": unit,
        "passed": passed,
    }


def exact_state_ids(states: list[dict[str, Any]]) -> list[str]:
    ids = [str(state["id"]) for state in states]
    if len(ids) != len(set(ids)):
        raise ValueError("duplicate state ID")
    return ids


def state_map(states: list[dict[str, Any]]) -> dict[str, dict[str, Any]]:
    return {str(state["id"]): state for state in states}


def require_double64(reference: dict[str, Any]) -> None:
    if reference["precision"] != "Double64":
        raise ValueError("reference sweep did not use Double64")


def validate_local_state(state: dict[str, Any], level_id: str) -> list[dict[str, Any]]:
    state_id = str(state["id"])
    diagnostics = state["diagnostics"]
    gates = [
        gate(
            f"{level_id}:{state_id}:positive-carriers",
            min(
                float(diagnostics["minimum_electron_density_per_m3"]),
                float(diagnostics["minimum_hole_density_per_m3"]),
            ),
            0.0,
            "m^-3",
            state_id=state_id,
            comparison=">",
        )
    ]
    if state_id == "equilibrium":
        for name, observed in (
            (
                "terminal-current-floor",
                abs(float(state["terminal_current_density_a_per_m2"])),
            ),
            (
                "cut-current-floor",
                float(diagnostics["cut_current_max_abs_a_per_m2"]),
            ),
            (
                "assembled-total-residual-floor",
                float(
                    diagnostics["assembled_residual"][
                        "interior_total_carrier_residual_max_abs"
                    ]
                ),
            ),
        ):
            gates.append(
                gate(
                    f"{level_id}:{state_id}:{name}",
                    observed,
                    EQUILIBRIUM_CURRENT_MAX_ABS_A_PER_M2,
                    "A/m^2",
                    state_id=state_id,
                )
            )
    else:
        for name, observed in (
            ("cut-current-uniformity", diagnostics["cut_current_uniformity_relative"]),
            ("terminal-balance", diagnostics["terminal_to_cut_mean_relative"]),
            (
                "assembled-total-residual",
                diagnostics["assembled_residual"][
                    "interior_total_carrier_residual_relative"
                ],
            ),
        ):
            gates.append(
                gate(
                    f"{level_id}:{state_id}:{name}",
                    float(observed),
                    LOCAL_CONSERVATION_MAX_RELATIVE,
                    "relative",
                    state_id=state_id,
                )
            )
    return gates


def validate_mesh_study(mesh_study: dict[str, Any]) -> list[dict[str, Any]]:
    levels = mesh_study["body"]["levels"]
    if [level["id"] for level in levels] != ["fine", "ultrafine"]:
        raise ValueError("unexpected mesh-refinement level order")
    gates = [
        gate(
            "mesh-node-count-strictly-increasing",
            0.0
            if all(
                int(levels[index]["mesh"]["node_count"])
                < int(levels[index + 1]["mesh"]["node_count"])
                for index in range(len(levels) - 1)
            )
            else 1.0,
            0.0,
            "boolean-failure-count",
        )
    ]
    for level in levels:
        for state in level["states"]:
            gates.extend(validate_local_state(state, str(level["id"])))

    comparisons = mesh_study["body"]["successive_comparisons"]
    if [(item["coarser"], item["finer"]) for item in comparisons] != [
        ("fine", "ultrafine"),
    ]:
        raise ValueError("unexpected successive mesh comparisons")
    finest = comparisons[-1]["metrics"]
    for state_id, metrics in finest.items():
        gates.extend(
            [
                gate(
                    f"fine-to-ultrafine:{state_id}:potential-stability",
                    float(metrics["potential_v"]["max_abs_change"]),
                    POTENTIAL_MAX_ABS_V,
                    "V",
                    state_id=state_id,
                ),
                gate(
                    f"fine-to-ultrafine:{state_id}:electron-stability",
                    float(metrics["electron_density_per_m3"]["max_abs_change"]),
                    CARRIER_MAX_ABS_DECADES,
                    "decades",
                    state_id=state_id,
                ),
                gate(
                    f"fine-to-ultrafine:{state_id}:hole-stability",
                    float(metrics["hole_density_per_m3"]["max_abs_change"]),
                    CARRIER_MAX_ABS_DECADES,
                    "decades",
                    state_id=state_id,
                ),
            ]
        )
        if state_id != "equilibrium":
            gates.append(
                gate(
                    f"fine-to-ultrafine:{state_id}:terminal-current-stability",
                    float(metrics["terminal_current"]["relative_change"]),
                    MESH_TERMINAL_CHANGE_MAX_RELATIVE,
                    "relative",
                    state_id=state_id,
                )
            )
    return gates


def compare() -> dict[str, Any]:
    benchmark = json.loads(BENCHMARK_PATH.read_text())
    sweep_spec = json.loads(SWEEP_SPEC_PATH.read_text())
    production = json.loads(PRODUCTION_PATH.read_text())
    reference_envelope = json.loads(REFERENCE_PATH.read_text())
    mesh_study = json.loads(MESH_STUDY_PATH.read_text())
    precision_probe = json.loads(PRECISION_PROBE_PATH.read_text())
    reference = reference_envelope["body"]["reference"]

    if production["validation"]["status"] != "accepted":
        raise ValueError("production sweep is not accepted")
    expected_ids = exact_state_ids(sweep_spec["states"])
    for label, states in (
        ("production", production["states"]),
        ("reference", reference["states"]),
    ):
        observed_ids = exact_state_ids(states)
        if observed_ids != expected_ids:
            raise ValueError(f"{label} state order/set mismatch")
    require_double64(reference)
    if int(reference["mesh"]["node_count"]) != 1341:
        raise ValueError("reference sweep is not the evidenced finest mesh")

    for envelope, label in (
        (reference_envelope, "reference"),
        (mesh_study, "mesh study"),
    ):
        inputs = envelope["inputs"]
        if inputs["base_benchmark"]["sha256"] != sha256(BENCHMARK_PATH):
            raise ValueError(f"{label} benchmark hash mismatch")
        if inputs["sweep_spec"]["sha256"] != sha256(SWEEP_SPEC_PATH):
            raise ValueError(f"{label} sweep-spec hash mismatch")
        if inputs["production_sweep"]["sha256"] != sha256(PRODUCTION_PATH):
            raise ValueError(f"{label} production-sweep hash mismatch")

    gates = validate_mesh_study(mesh_study)
    for state in reference["states"]:
        gates.extend(validate_local_state(state, "full-sweep-ultrafine"))

    float_forward = next(
        state
        for state in precision_probe["body"]["Float64"]["states"]
        if state["id"] == "forward-0p1V"
    )
    double_forward = next(
        state
        for state in precision_probe["body"]["Double64"]["states"]
        if state["id"] == "forward-0p1V"
    )
    gates.extend(
        [
            gate(
                "precision-control:Double64-conserves",
                float(double_forward["diagnostics"]["cut_current_uniformity_relative"]),
                LOCAL_CONSERVATION_MAX_RELATIVE,
                "relative",
                state_id="forward-0p1V",
            ),
            gate(
                "precision-mutation:Float64-is-rejected",
                0.0
                if float(
                    float_forward["diagnostics"]["cut_current_uniformity_relative"]
                )
                > LOCAL_CONSERVATION_MAX_RELATIVE
                else 1.0,
                0.0,
                "boolean-failure-count",
                state_id="forward-0p1V",
            ),
        ]
    )

    production_x = [float(node[0]) for node in production["mesh"]["nodes"]]
    if len(production["mesh"]["elements"]) != len(production_x) - 1:
        raise ValueError("production mesh is not a contiguous 1D edge mesh")
    reference_x = [float(value) for value in reference["states"][0]["fields"]["x_m"]]
    length_m = float(benchmark["geometry"]["length_m"])
    common_x = [
        length_m * index / (COMMON_NODE_COUNT - 1) for index in range(COMMON_NODE_COUNT)
    ]
    reference_cuts = [
        float(value) for value in reference["states"][0]["fields"]["cut_x_m"]
    ]
    for state in reference["states"]:
        if [float(value) for value in state["fields"]["x_m"]] != reference_x:
            raise ValueError("reference nodal mesh changes by state")
        if [float(value) for value in state["fields"]["cut_x_m"]] != reference_cuts:
            raise ValueError("reference current-cut grid changes by state")

    production_states = state_map(production["states"])
    reference_states = state_map(reference["states"])
    metrics: dict[str, Any] = {}
    for state_id in expected_ids:
        production_state = production_states[state_id]
        reference_state = reference_states[state_id]
        state_metrics: dict[str, Any] = {}
        for production_name, reference_name, threshold, unit in (
            ("potential", "potential_v", POTENTIAL_MAX_ABS_V, "V"),
            (
                "electron_density",
                "electron_density_per_m3",
                CARRIER_MAX_ABS_DECADES,
                "decades",
            ),
            (
                "hole_density",
                "hole_density_per_m3",
                CARRIER_MAX_ABS_DECADES,
                "decades",
            ),
        ):
            production_field = production_state["fields"][production_name]
            if production_field["association"] != "node":
                raise ValueError(f"{production_name} is not node-associated")
            production_values = [float(value) for value in production_field["values"]]
            reference_values = [
                float(value) for value in reference_state["fields"][reference_name]
            ]
            errors: list[tuple[float, float]] = []
            excluded = 0
            for sample in common_x:
                production_value = interpolate(production_x, production_values, sample)
                reference_value = interpolate(reference_x, reference_values, sample)
                if production_name == "potential":
                    error = abs(production_value - reference_value)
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
                errors.append((error, sample))
            if not errors:
                raise ValueError(f"carrier floor excluded every point for {state_id}")
            observed, location = max(errors)
            gates.append(
                gate(
                    f"cross:{state_id}:{production_name}",
                    observed,
                    threshold,
                    unit,
                    state_id=state_id,
                )
            )
            state_metrics[production_name] = {
                "max_abs_error": observed,
                "x_at_max_error_m": location,
                "unit": unit,
                "included_samples": len(errors),
                "floor_excluded_samples": excluded,
            }

        if state_id == "equilibrium":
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
            gates.extend(
                [
                    gate(
                        "cross:equilibrium:production-current-floor",
                        production_terminal,
                        EQUILIBRIUM_CURRENT_MAX_ABS_A_PER_M2,
                        "A/m^2",
                        state_id=state_id,
                    ),
                    gate(
                        "cross:equilibrium:reference-current-floor",
                        reference_terminal,
                        EQUILIBRIUM_CURRENT_MAX_ABS_A_PER_M2,
                        "A/m^2",
                        state_id=state_id,
                    ),
                ]
            )
        else:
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
            terminal_error = abs(production_terminal - reference_terminal) / max(
                production_terminal,
                reference_terminal,
                EQUILIBRIUM_CURRENT_MAX_ABS_A_PER_M2,
            )
            gates.append(
                gate(
                    f"cross:{state_id}:terminal-current",
                    terminal_error,
                    TERMINAL_CURRENT_MAX_RELATIVE,
                    "relative",
                    state_id=state_id,
                )
            )

            production_current = production_state["fields"]["total_current_density"]
            if production_current["association"] != "edge":
                raise ValueError("production total current is not edge-associated")
            production_values = [float(value) for value in production_current["values"]]
            if len(production_values) != len(production_x) - 1:
                raise ValueError("production total-current edge cardinality mismatch")
            reference_values = [
                float(value)
                for value in reference_state["fields"]["total_current_density_a_per_m2"]
            ]
            if len(reference_values) != len(reference_cuts):
                raise ValueError("reference cut-current cardinality mismatch")
            profile_errors = []
            for sample, reference_value in zip(
                reference_cuts, reference_values, strict=True
            ):
                production_value = edge_value(production_x, production_values, sample)
                denominator = max(
                    abs(production_value),
                    abs(reference_value),
                    EQUILIBRIUM_CURRENT_MAX_ABS_A_PER_M2,
                )
                profile_errors.append(
                    (abs(production_value - reference_value) / denominator, sample)
                )
            profile_error, profile_location = max(profile_errors)
            gates.append(
                gate(
                    f"cross:{state_id}:total-current-profile",
                    profile_error,
                    CURRENT_PROFILE_MAX_RELATIVE,
                    "relative",
                    state_id=state_id,
                )
            )
            state_metrics["terminal_current"] = {
                "production_a_per_m2": production_terminal,
                "reference_a_per_m2": reference_terminal,
                "relative_error": terminal_error,
            }
            state_metrics["total_current_profile"] = {
                "max_relative_error": profile_error,
                "x_at_max_error_m": profile_location,
            }
        metrics[state_id] = state_metrics

    accepted = all(item["passed"] for item in gates)
    return {
        "schema_version": "charge-transport-cross-solver-comparison-v2/0",
        "status": "accepted" if accepted else "rejected",
        "generated_at_utc": dt.datetime.now(dt.UTC).isoformat().replace("+00:00", "Z"),
        "sources": {
            "benchmark": {
                "path": str(BENCHMARK_PATH.relative_to(ROOT)),
                "sha256": sha256(BENCHMARK_PATH),
            },
            "sweep_spec": {
                "path": str(SWEEP_SPEC_PATH.relative_to(ROOT)),
                "sha256": sha256(SWEEP_SPEC_PATH),
            },
            "production": {
                "path": str(PRODUCTION_PATH.relative_to(ROOT)),
                "sha256": sha256(PRODUCTION_PATH),
            },
            "reference": {
                "path": str(REFERENCE_PATH.relative_to(ROOT)),
                "sha256": sha256(REFERENCE_PATH),
            },
            "mesh_study": {
                "path": str(MESH_STUDY_PATH.relative_to(ROOT)),
                "sha256": sha256(MESH_STUDY_PATH),
            },
            "precision_probe": {
                "path": str(PRECISION_PROBE_PATH.relative_to(ROOT)),
                "sha256": sha256(PRECISION_PROBE_PATH),
            },
        },
        "state_order": expected_ids,
        "comparison_grids": {
            "nodal": {
                "association": "node",
                "definition": (
                    "201 uniform physical-x samples including contacts and junction"
                ),
                "count": len(common_x),
                "sha256_float_hex_lines": canonical_float_hash(common_x),
                "interpolation": (
                    "piecewise linear independently on each native nodal mesh"
                ),
            },
            "current_cuts": {
                "production_association": "edge",
                "reference_association": "physical cut integral",
                "definition": reference["cut_recipe"],
                "count": len(reference_cuts),
                "sha256_float_hex_lines": canonical_float_hash(reference_cuts),
                "production_sampling": "containing native edge, piecewise constant",
                "reference_sampling": (
                    "VoronoiFVM.integrate_∇TxFlux evaluated at each cut"
                ),
            },
            "carrier_mask": {
                "definition": (
                    "include only samples where both native-mesh interpolants are "
                    "at least the declared floor"
                ),
                "floor_per_m3": CARRIER_COMPARISON_FLOOR_PER_M3,
            },
        },
        "thresholds": {
            "potential_max_abs_v": POTENTIAL_MAX_ABS_V,
            "carrier_max_abs_decades": CARRIER_MAX_ABS_DECADES,
            "terminal_current_max_relative": TERMINAL_CURRENT_MAX_RELATIVE,
            "current_profile_max_relative": CURRENT_PROFILE_MAX_RELATIVE,
            "local_conservation_max_relative": LOCAL_CONSERVATION_MAX_RELATIVE,
            "mesh_terminal_change_max_relative": MESH_TERMINAL_CHANGE_MAX_RELATIVE,
            "equilibrium_current_max_abs_a_per_m2": (
                EQUILIBRIUM_CURRENT_MAX_ABS_A_PER_M2
            ),
        },
        "gates": gates,
        "metrics": metrics,
        "limitations": [
            (
                "The independent 1,341-node mesh is not topologically matched to the "
                "accepted 2,147-node DEVSIM mesh."
            ),
            (
                "Equilibrium current and residual gates use an absolute floor because "
                "relative error at zero current is undefined."
            ),
            (
                "The Float64 precision case is a deliberate same-mesh rejected "
                "control, not an accuracy reference."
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
            f"{item['observed']:.9g} {item['comparison']} "
            f"{item['threshold']:.9g} {item['unit']}"
        )
    return 0 if report["status"] == "accepted" else 1


if __name__ == "__main__":
    raise SystemExit(main())
