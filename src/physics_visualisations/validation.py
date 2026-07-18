"""Independent structural and physical validation of exported field bundles."""

from __future__ import annotations

import copy
import math
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator

from .io import json_bytes, load_json, sha256_bytes, sha256_json

ROOT = Path(__file__).resolve().parents[2]
BUNDLE_SCHEMA = ROOT / "schemas" / "field-bundle.schema.json"


class ValidationFailure(RuntimeError):
    """Raised when one or more named acceptance gates fail."""


EXPECTED_FIELDS = {
    "electron_density": ("node", "m^-3"),
    "hole_density": ("node", "m^-3"),
    "net_doping": ("node", "m^-3"),
    "charge_density": ("node", "C/m^3"),
    "potential": ("node", "V"),
    "electric_field": ("edge", "V/m"),
    "electron_current_density": ("edge", "A/m^2"),
    "hole_current_density": ("edge", "A/m^2"),
    "total_current_density": ("edge", "A/m^2"),
    "srh_recombination_rate": ("node", "m^-3*s^-1"),
}


def _gate(
    gate_id: str,
    observed: float,
    threshold: float,
    unit: str,
) -> dict[str, Any]:
    return {
        "id": gate_id,
        "passed": bool(observed <= threshold),
        "observed": float(observed),
        "threshold": float(threshold),
        "comparison": "<=",
        "unit": unit,
    }


def _state(bundle: dict[str, Any], state_id: str) -> dict[str, Any]:
    matches = [state for state in bundle["states"] if state["id"] == state_id]
    if len(matches) != 1:
        raise ValidationFailure(f"state-identity: expected one {state_id!r} state")
    return matches[0]


def _structural_checks(bundle: dict[str, Any], benchmark: dict[str, Any]) -> None:
    Draft202012Validator(load_json(BUNDLE_SCHEMA)).validate(bundle)
    if bundle["benchmark"]["id"] != benchmark["id"]:
        raise ValidationFailure("benchmark-identity: bundle and specification differ")
    if bundle["benchmark"]["sha256"] != sha256_json(benchmark):
        raise ValidationFailure("benchmark-hash: bundle and specification differ")
    if (
        bundle["provenance"]["solver"]["version"]
        != benchmark["solver"]["required_version"]
    ):
        raise ValidationFailure(
            "solver-version: bundle was produced by the wrong DEVSIM version"
        )

    nodes = bundle["mesh"]["nodes"]
    elements = bundle["mesh"]["elements"]
    if len(elements) != len(nodes) - 1:
        raise ValidationFailure("mesh-topology: expected one connected line")
    x_values = [node[0] for node in nodes]
    if not all(
        right > left for left, right in zip(x_values, x_values[1:], strict=False)
    ):
        raise ValidationFailure("mesh-orientation: node x coordinates must increase")
    if elements != [[index, index + 1] for index in range(len(nodes) - 1)]:
        raise ValidationFailure("mesh-connectivity: edges must follow increasing x")

    for state in bundle["states"]:
        for field_name, (association, unit) in EXPECTED_FIELDS.items():
            field = state["fields"].get(field_name)
            if field is None:
                raise ValidationFailure(f"field-presence: missing {field_name}")
            if field["association"] != association or field["unit"] != unit:
                raise ValidationFailure(
                    f"field-contract: {field_name} must be "
                    f"{association}-associated in {unit}"
                )
            expected_length = len(nodes) if association == "node" else len(elements)
            if len(field["values"]) != expected_length:
                observed_length = len(field["values"])
                raise ValidationFailure(
                    f"field-length: {field_name} has {observed_length}, "
                    f"expected {expected_length}"
                )
            values = field["values"]
            if not all(math.isfinite(value) for value in values):
                raise ValidationFailure(
                    f"finite-fields: {field_name} contains non-finite data"
                )
            if field["min"] != min(values) or field["max"] != max(values):
                raise ValidationFailure(
                    f"field-extrema: stale metadata for {field_name}"
                )

    if bundle["hashes"]["mesh_sha256"] != sha256_json(bundle["mesh"]):
        raise ValidationFailure("mesh-hash: mesh content does not match its hash")
    if bundle["hashes"]["state_data_sha256"] != sha256_json(bundle["states"]):
        raise ValidationFailure("state-hash: state content does not match its hash")


def validate_bundle(
    bundle: dict[str, Any], benchmark: dict[str, Any]
) -> dict[str, Any]:
    """Validate a pending or final bundle and return its deterministic report."""
    _structural_checks(bundle, benchmark)
    thresholds = benchmark["acceptance"]
    gates: list[dict[str, Any]] = []

    for state in bundle["states"]:
        solver_gate = _gate(
            f"solver-converged:{state['id']}",
            0.0 if state["solver"]["converged"] else 1.0,
            0.0,
            "boolean-failure-count",
        )
        gates.append(solver_gate)
        gates.append(
            _gate(
                f"solver-final-relative-error:{state['id']}",
                abs(state["solver"]["final_relative_error"]),
                thresholds["solver_final_relative_error"],
                "dimensionless",
            )
        )
        n = state["fields"]["electron_density"]["values"]
        p = state["fields"]["hole_density"]["values"]
        minimum_carrier = min(min(n), min(p))
        gates.append(
            {
                "id": f"positive-carriers:{state['id']}",
                "passed": bool(minimum_carrier > 0.0),
                "observed": float(minimum_carrier),
                "threshold": 0.0,
                "comparison": ">=",
                "unit": "m^-3",
            }
        )
        if minimum_carrier <= 0.0:
            raise ValidationFailure(f"positive-carriers:{state['id']}")

    equilibrium = _state(bundle, "equilibrium")
    forward = _state(bundle, "forward-0p1V")
    material = benchmark["material"]
    doping = benchmark["doping"]
    n_i = material["intrinsic_carrier_density_per_m3"]
    n_eq = equilibrium["fields"]["electron_density"]["values"]
    p_eq = equilibrium["fields"]["hole_density"]["values"]
    mass_action = max(
        abs(math.log((electron * hole) / (n_i * n_i)))
        for electron, hole in zip(n_eq, p_eq, strict=True)
    )
    gates.append(
        _gate(
            "equilibrium-mass-action",
            mass_action,
            thresholds["mass_action_max_abs_log_error"],
            "abs(log(np/ni^2))",
        )
    )

    thermal_voltage = (
        material["boltzmann_constant_j_per_k"]
        * material["temperature_k"]
        / material["elementary_charge_c"]
    )
    expected_built_in = thermal_voltage * math.log(
        doping["acceptor_density_per_m3"] * doping["donor_density_per_m3"] / (n_i * n_i)
    )
    potential = equilibrium["fields"]["potential"]["values"]
    observed_built_in = abs(potential[-1] - potential[0])
    gates.append(
        _gate(
            "equilibrium-built-in-potential",
            abs(observed_built_in - expected_built_in),
            thresholds["built_in_potential_abs_error_v"],
            "V",
        )
    )

    net_doping = equilibrium["fields"]["net_doping"]["values"]
    doping_profile_error = max(
        abs(abs(net_doping[0]) - doping["acceptor_density_per_m3"])
        / doping["acceptor_density_per_m3"],
        abs(abs(net_doping[-1]) - doping["donor_density_per_m3"])
        / doping["donor_density_per_m3"],
    )
    gates.append(
        _gate(
            "frozen-doping-profile",
            doping_profile_error,
            thresholds["doping_profile_relative_error"],
            "relative",
        )
    )
    neutrality = max(
        abs(p_eq[index] - n_eq[index] + net_doping[index])
        / max(abs(net_doping[index]), n_i)
        for index in (0, len(n_eq) - 1)
    )
    gates.append(
        _gate(
            "equilibrium-bulk-neutrality",
            neutrality,
            thresholds["bulk_neutrality_relative_error"],
            "relative",
        )
    )

    equilibrium_current = max(
        abs(value) for value in equilibrium["fields"]["total_current_density"]["values"]
    )
    gates.append(
        _gate(
            "equilibrium-zero-current",
            equilibrium_current,
            thresholds["equilibrium_current_density_abs_a_per_m2"],
            "A/m^2",
        )
    )

    anode_current = forward["terminals"]["anode"]["total_current_density_a_per_m2"]
    cathode_current = forward["terminals"]["cathode"]["total_current_density_a_per_m2"]
    current_scale = max(abs(anode_current), abs(cathode_current))
    terminal_balance = abs(anode_current + cathode_current) / current_scale
    gates.append(
        _gate(
            "forward-terminal-balance",
            terminal_balance,
            thresholds["forward_terminal_balance_relative_error"],
            "relative",
        )
    )

    forward_current = forward["fields"]["total_current_density"]["values"]
    uniformity_scale = max(abs(value) for value in forward_current)
    current_uniformity = (
        max(forward_current) - min(forward_current)
    ) / uniformity_scale
    gates.append(
        _gate(
            "forward-current-uniformity",
            current_uniformity,
            thresholds["forward_current_uniformity_relative_error"],
            "relative",
        )
    )

    failures = [gate["id"] for gate in gates if not gate["passed"]]
    if failures:
        raise ValidationFailure("; ".join(failures))

    return {
        "$schema": "../../schemas/validation-report.schema.json",
        "schema_version": "validation-report/v0",
        "benchmark_id": benchmark["id"],
        "input_bundle_sha256": sha256_json(bundle),
        "status": "accepted",
        "gates": gates,
        "warnings": [],
    }


def finalize_bundle(
    pending_bundle: dict[str, Any], benchmark: dict[str, Any]
) -> tuple[dict[str, Any], dict[str, Any]]:
    report = validate_bundle(pending_bundle, benchmark)
    final_bundle = copy.deepcopy(pending_bundle)
    final_bundle["validation"] = {
        "status": "accepted",
        "report_sha256": sha256_bytes(json_bytes(report)),
        "gates": report["gates"],
        "warnings": report["warnings"],
    }
    Draft202012Validator(load_json(BUNDLE_SCHEMA)).validate(final_bundle)
    return final_bundle, report
