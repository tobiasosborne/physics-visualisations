"""No-solve contracts and diagnostics for semiconductor operator verification.

This module does not discretise or solve a PDE.  It supplies analytic
manufactured fields, a high-precision Bernoulli oracle, a tiny DEVSIM
expression probe, and an independent balance audit for solver-assembled
edge fluxes and dual-cell source integrals.
"""

from __future__ import annotations

import argparse
import json
import math
import uuid
from pathlib import Path
from typing import Any

import mpmath
from jsonschema import Draft202012Validator

from .io import load_json, sha256_json

ROOT = Path(__file__).resolve().parents[2]
SPEC_SCHEMA = ROOT / "schemas" / "manufactured-semiconductor-benchmark.schema.json"
EVIDENCE_SCHEMA = ROOT / "schemas" / "manufactured-solver-evidence.schema.json"
REPORT_SCHEMA = ROOT / "schemas" / "manufactured-verification-report.schema.json"
RESIDUAL_MAP_SCHEMA = ROOT / "schemas" / "dual-cell-continuity-residual-map.schema.json"
DEFAULT_SPEC = ROOT / "benchmarks" / "semiconductor-manufactured-operators-v2.json"

ERROR_FIELDS = (
    "potential",
    "electron_density",
    "hole_density",
    "electron_current_density",
    "hole_current_density",
)


class ManufacturedVerificationError(RuntimeError):
    """Raised when a manufactured-verification input violates its contract."""


def _finite(value: Any, label: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ManufacturedVerificationError(f"{label} must be numeric")
    converted = float(value)
    if not math.isfinite(converted):
        raise ManufacturedVerificationError(f"{label} must be finite")
    return converted


def _schema_messages(value: Any, schema_path: Path) -> list[str]:
    validator = Draft202012Validator(load_json(schema_path))
    errors = sorted(
        validator.iter_errors(value),
        key=lambda error: (
            tuple(str(part) for part in error.absolute_path),
            error.message,
        ),
    )
    return [
        f"{'.'.join(str(part) for part in error.absolute_path) or '<root>'}: "
        f"{error.message}"
        for error in errors
    ]


def _nonfinite_paths(value: Any, path: str = "<root>") -> list[str]:
    if isinstance(value, dict):
        return [
            item
            for key in sorted(value)
            for item in _nonfinite_paths(value[key], f"{path}.{key}")
        ]
    if isinstance(value, list):
        return [
            item
            for index, child in enumerate(value)
            for item in _nonfinite_paths(child, f"{path}[{index}]")
        ]
    if isinstance(value, float) and not math.isfinite(value):
        return [f"{path}: numeric value must be finite"]
    return []


def validate_specification(spec: dict[str, Any]) -> None:
    """Validate the JSON shape and the load-bearing semantic invariants."""
    errors = _schema_messages(spec, SPEC_SCHEMA) + _nonfinite_paths(spec)
    if errors:
        raise ManufacturedVerificationError("; ".join(errors))

    cases = spec["bernoulli"]["cases"]
    case_ids = [case["id"] for case in cases]
    if len(case_ids) != len(set(case_ids)):
        raise ManufacturedVerificationError("Bernoulli case ids must be unique")
    arguments = [float(case["argument"]) for case in cases]
    if min(arguments) > -100.0 or max(arguments) < 100.0 or 0.0 not in arguments:
        raise ManufacturedVerificationError(
            "Bernoulli cases must cover zero and both large signs"
        )

    solution = spec["manufactured_solution"]
    if (
        solution["electron_density"]["shape"] != "sin(k*x)"
        or solution["hole_density"]["shape"] != "cos(k*x)"
    ):
        raise ManufacturedVerificationError(
            "manufactured carrier shapes do not match the analytic evaluator"
        )

    levels = spec["mesh_refinement"]["levels"]
    level_ids = [level["id"] for level in levels]
    if len(level_ids) != len(set(level_ids)):
        raise ManufacturedVerificationError("mesh-refinement ids must be unique")
    spacings = [float(level["maximum_spacing_m"]) for level in levels]
    if not all(
        left > right for left, right in zip(spacings, spacings[1:], strict=False)
    ):
        raise ManufacturedVerificationError(
            "mesh-refinement maximum spacings must strictly decrease"
        )

    x_min = float(spec["domain"]["x_min_m"])
    x_max = float(spec["domain"]["x_max_m"])
    for name, x in (("x_min", x_min), ("x_max", x_max)):
        exact = manufactured_values(spec, x)
        boundary = spec["boundary_conditions"][name]
        for field_name, boundary_name in (
            ("potential_v", "potential_v"),
            ("electron_density_per_m3", "electron_density_per_m3"),
            ("hole_density_per_m3", "hole_density_per_m3"),
        ):
            expected = exact[field_name]
            observed = float(boundary[boundary_name])
            if not math.isclose(observed, expected, rel_tol=1e-14, abs_tol=1e-15):
                raise ManufacturedVerificationError(
                    f"{name}.{boundary_name} does not match the analytic field"
                )


def manufactured_values(spec: dict[str, Any], x_m: float) -> dict[str, float]:
    """Evaluate the exact continuum fields and manufactured charge sources.

    ``electron_generation_charge_density_a_per_m3`` and its hole counterpart
    are independent mathematical forcing terms.  They are not a shared
    physical generation/recombination law.
    """
    x = _finite(x_m, "x_m")
    domain = spec["domain"]
    x_min = float(domain["x_min_m"])
    x_max = float(domain["x_max_m"])
    if x < x_min or x > x_max:
        raise ManufacturedVerificationError("x_m lies outside the frozen domain")

    material = spec["material"]
    solution = spec["manufactured_solution"]
    length = x_max - x_min
    k = 2.0 * math.pi * int(solution["wave_cycles"]) / length
    phase = k * (x - x_min)
    sine = math.sin(phase)
    cosine = math.cos(phase)

    potential_spec = solution["potential"]
    potential_amplitude = float(potential_spec["amplitude_v"])
    potential = float(potential_spec["offset_v"]) + potential_amplitude * sine
    electric_field = -potential_amplitude * k * cosine
    electric_field_derivative = potential_amplitude * k * k * sine

    electron_spec = solution["electron_density"]
    electron_baseline = float(electron_spec["baseline_per_m3"])
    electron_amplitude = float(electron_spec["amplitude_fraction"])
    electron_density = electron_baseline * (1.0 + electron_amplitude * sine)
    electron_gradient = electron_baseline * electron_amplitude * k * cosine
    electron_laplacian = -electron_baseline * electron_amplitude * k * k * sine

    hole_spec = solution["hole_density"]
    hole_baseline = float(hole_spec["baseline_per_m3"])
    hole_amplitude = float(hole_spec["amplitude_fraction"])
    hole_density = hole_baseline * (1.0 + hole_amplitude * cosine)
    hole_gradient = -hole_baseline * hole_amplitude * k * sine
    hole_laplacian = -hole_baseline * hole_amplitude * k * k * cosine

    q = float(material["elementary_charge_c"])
    thermal_voltage = (
        float(material["boltzmann_constant_j_per_k"])
        * float(material["temperature_k"])
        / q
    )
    electron_mobility = float(material["electron_mobility_m2_per_v_s"])
    hole_mobility = float(material["hole_mobility_m2_per_v_s"])
    permittivity = float(material["relative_permittivity"]) * float(
        material["vacuum_permittivity_f_per_m"]
    )

    electron_current = (
        q
        * electron_mobility
        * (electron_density * electric_field + thermal_voltage * electron_gradient)
    )
    electron_current_derivative = (
        q
        * electron_mobility
        * (
            electron_gradient * electric_field
            + electron_density * electric_field_derivative
            + thermal_voltage * electron_laplacian
        )
    )
    hole_current = (
        q
        * hole_mobility
        * (hole_density * electric_field - thermal_voltage * hole_gradient)
    )
    hole_current_derivative = (
        q
        * hole_mobility
        * (
            hole_gradient * electric_field
            + hole_density * electric_field_derivative
            - thermal_voltage * hole_laplacian
        )
    )

    return {
        "x_m": x,
        "potential_v": potential,
        "electric_field_v_per_m": electric_field,
        "poisson_charge_density_c_per_m3": (
            permittivity * potential_amplitude * k * k * sine
        ),
        "electron_density_per_m3": electron_density,
        "hole_density_per_m3": hole_density,
        "electron_current_density_a_per_m2": electron_current,
        "hole_current_density_a_per_m2": hole_current,
        "electron_generation_charge_density_a_per_m3": (-electron_current_derivative),
        "hole_generation_charge_density_a_per_m3": -hole_current_derivative,
        "thermal_voltage_v": thermal_voltage,
    }


def bernoulli_reference(argument: float, decimal_digits: int = 80) -> float:
    """Return a high-precision analytic Bernoulli value rounded to float64."""
    value = _finite(argument, "Bernoulli argument")
    if value == 0.0:
        return 1.0
    with mpmath.workdps(decimal_digits):
        x = mpmath.mpf(value)
        return float(x / mpmath.expm1(x))


def probe_devsim_bernoulli(spec: dict[str, Any]) -> dict[str, Any]:
    """Evaluate DEVSIM's supported ``B`` expression without solving a PDE."""
    validate_specification(spec)
    import devsim

    info = devsim.get_parameter(name="info")
    required_version = spec["dependencies"]["devsim"]["required_version"]
    if info.get("version") != required_version:
        raise ManufacturedVerificationError(
            f"DEVSIM {required_version} required; found {info.get('version')!r}"
        )

    suffix = uuid.uuid4().hex
    mesh = f"manufactured_bernoulli_mesh_{suffix}"
    device = f"manufactured_bernoulli_device_{suffix}"
    region = "probe_region"
    created_device = False
    created_mesh = False
    try:
        devsim.create_1d_mesh(mesh=mesh)
        created_mesh = True
        for position, tag in ((0.0, "left"), (1.0, "right")):
            devsim.add_1d_mesh_line(
                mesh=mesh,
                pos=position,
                ps=1.0,
                tag=tag,
            )
            devsim.add_1d_contact(
                mesh=mesh,
                name=tag,
                tag=tag,
                material="metal",
            )
        devsim.add_1d_region(
            mesh=mesh,
            material="Si",
            region=region,
            tag1="left",
            tag2="right",
        )
        devsim.finalize_mesh(mesh=mesh)
        devsim.create_device(mesh=mesh, device=device)
        created_device = True
        devsim.node_solution(device=device, region=region, name="Argument")
        devsim.edge_from_node_model(device=device, region=region, node_model="Argument")
        devsim.edge_model(
            device=device,
            region=region,
            name="BernoulliProbe",
            equation="B(Argument@n0)",
        )
        observed: dict[str, float] = {}
        for case in spec["bernoulli"]["cases"]:
            argument = float(case["argument"])
            devsim.set_node_values(
                device=device,
                region=region,
                name="Argument",
                values=[argument, 0.0],
            )
            values = devsim.get_edge_model_values(
                device=device,
                region=region,
                name="BernoulliProbe",
            )
            if len(values) != 1:
                raise ManufacturedVerificationError(
                    "DEVSIM Bernoulli probe did not produce exactly one edge value"
                )
            observed[case["id"]] = _finite(values[0], f"B({argument})")
    finally:
        if created_device:
            devsim.delete_device(device=device)
        if created_mesh:
            devsim.delete_mesh(mesh=mesh)

    digits = int(spec["bernoulli"]["reference_precision_decimal_digits"])
    gates = []
    for case in spec["bernoulli"]["cases"]:
        expected = bernoulli_reference(float(case["argument"]), digits)
        actual = observed[case["id"]]
        if case["comparison"] == "absolute":
            error = abs(actual - expected)
            unit = "absolute"
        else:
            error = abs(actual - expected) / abs(expected)
            unit = "relative"
        gates.append(
            _gate_le(
                f"bernoulli:{case['id']}",
                error,
                float(case["tolerance"]),
                unit,
            )
        )
    failures = [gate["id"] for gate in gates if not gate["passed"]]
    return {
        "schema_version": "manufactured-bernoulli-probe/v0",
        "benchmark_id": spec["id"],
        "benchmark_sha256": sha256_json(spec),
        "solver": {"name": "DEVSIM", "version": info["version"]},
        "solve_performed": False,
        "expression": "B(Argument@n0)",
        "status": "accepted-no-solve-probe" if not failures else "rejected",
        "gates": gates,
        "failures": failures,
    }


def dual_cell_continuity_residual_map(
    *,
    edges: list[list[int]],
    edge_current_density_a_per_m2: list[float],
    edge_interface_measure_m2: list[float],
    dual_cell_volume_m3: list[float],
    integrated_node_source_a: list[float],
    boundary_outward_current_a: list[float],
    normalisation_floor_a: float,
) -> dict[str, Any]:
    """Audit a solver-owned finite-volume balance on node dual cells.

    Edge values are conventional current oriented from edge node 0 to node 1.
    The caller supplies solver-owned interface measures and already integrated
    node sources; this function performs no mesh quadrature or reconstruction.
    """
    node_count = len(dual_cell_volume_m3)
    if node_count == 0:
        raise ManufacturedVerificationError("dual-cell map must contain nodes")
    if not (
        len(integrated_node_source_a) == len(boundary_outward_current_a) == node_count
    ):
        raise ManufacturedVerificationError(
            "dual-cell volume, source, and boundary arrays must have equal length"
        )
    if not (
        len(edges)
        == len(edge_current_density_a_per_m2)
        == len(edge_interface_measure_m2)
    ):
        raise ManufacturedVerificationError(
            "edge topology, current, and interface arrays must have equal length"
        )
    floor = _finite(normalisation_floor_a, "normalisation_floor_a")
    if floor <= 0.0:
        raise ManufacturedVerificationError("normalisation_floor_a must be positive")

    volumes = [_finite(value, "dual-cell volume") for value in dual_cell_volume_m3]
    if any(value <= 0.0 for value in volumes):
        raise ManufacturedVerificationError("dual-cell volumes must be positive")
    sources = [
        _finite(value, "integrated node source") for value in integrated_node_source_a
    ]
    boundaries = [
        _finite(value, "boundary outward current")
        for value in boundary_outward_current_a
    ]
    residual = [
        source + boundary for source, boundary in zip(sources, boundaries, strict=True)
    ]
    throughput = [
        abs(source) + abs(boundary)
        for source, boundary in zip(sources, boundaries, strict=True)
    ]

    for index, (edge, current, measure) in enumerate(
        zip(
            edges,
            edge_current_density_a_per_m2,
            edge_interface_measure_m2,
            strict=True,
        )
    ):
        if (
            len(edge) != 2
            or isinstance(edge[0], bool)
            or isinstance(edge[1], bool)
            or not isinstance(edge[0], int)
            or not isinstance(edge[1], int)
            or edge[0] == edge[1]
            or min(edge) < 0
            or max(edge) >= node_count
        ):
            raise ManufacturedVerificationError(f"edge {index} has invalid node ids")
        current_value = _finite(current, f"edge current {index}")
        measure_value = _finite(measure, f"edge interface measure {index}")
        if measure_value <= 0.0:
            raise ManufacturedVerificationError(
                f"edge interface measure {index} must be positive"
            )
        integrated_flux = current_value * measure_value
        node0, node1 = edge
        residual[node0] += integrated_flux
        residual[node1] -= integrated_flux
        throughput[node0] += abs(integrated_flux)
        throughput[node1] += abs(integrated_flux)

    density = [value / volume for value, volume in zip(residual, volumes, strict=True)]
    local_relative = [
        abs(value) / max(scale, floor)
        for value, scale in zip(residual, throughput, strict=True)
    ]
    global_scale = max(
        sum(abs(value) for value in boundaries),
        sum(abs(value) for value in sources),
        floor,
    )
    result = {
        "$schema": "../../schemas/dual-cell-continuity-residual-map.schema.json",
        "schema_version": "dual-cell-continuity-residual-map/v0",
        "integrated_residual": {
            "association": "node-dual-cell",
            "basis_order": 0,
            "unit": "A",
            "value_type": "float64",
            "values": residual,
        },
        "residual_density": {
            "association": "node-dual-cell",
            "basis_order": 0,
            "unit": "A/m^3",
            "value_type": "float64",
            "values": density,
        },
        "local_relative_residual": {
            "association": "node-dual-cell",
            "basis_order": 0,
            "unit": "relative",
            "value_type": "float64",
            "values": local_relative,
        },
        "metrics": {
            "maximum_local_relative": max(local_relative),
            "global_relative": abs(sum(residual)) / global_scale,
            "maximum_abs_integrated_a": max(abs(value) for value in residual),
            "l1_integrated_a": sum(abs(value) for value in residual),
            "definition": (
                "oriented edge current from node 0 to node 1 plus boundary "
                "outward current and solver-integrated node source"
            ),
        },
    }
    Draft202012Validator(load_json(RESIDUAL_MAP_SCHEMA)).validate(result)
    return result


def _gate_le(
    gate_id: str, observed: float, threshold: float, unit: str
) -> dict[str, Any]:
    return {
        "id": gate_id,
        "passed": bool(math.isfinite(observed) and observed <= threshold),
        "observed": float(observed) if math.isfinite(observed) else 1.0,
        "threshold": float(threshold),
        "comparison": "<=",
        "unit": unit,
    }


def _gate_ge(
    gate_id: str, observed: float, threshold: float, unit: str
) -> dict[str, Any]:
    return {
        "id": gate_id,
        "passed": bool(math.isfinite(observed) and observed >= threshold),
        "observed": float(observed) if math.isfinite(observed) else -1.0,
        "threshold": float(threshold),
        "comparison": ">=",
        "unit": unit,
    }


def _contract_gate(gate_id: str, passed: bool) -> dict[str, Any]:
    return _gate_le(gate_id, 0.0 if passed else 1.0, 0.0, "failure-count")


def preflight(spec: dict[str, Any]) -> dict[str, Any]:
    """Return deterministic pure-function/schema evidence; perform no solve."""
    validate_specification(spec)
    samples = [
        manufactured_values(
            spec,
            float(spec["domain"]["x_min_m"])
            + fraction
            * (float(spec["domain"]["x_max_m"]) - float(spec["domain"]["x_min_m"])),
        )
        for fraction in (0.0, 0.125, 0.25, 0.5, 0.75, 0.875, 1.0)
    ]
    minimum_carrier = min(
        min(sample["electron_density_per_m3"], sample["hole_density_per_m3"])
        for sample in samples
    )
    gates = [
        _contract_gate("specification-schema-and-semantics", True),
        _gate_ge("analytic-positive-carriers", minimum_carrier, 0.0, "m^-3"),
        _contract_gate(
            "analytic-fields-finite",
            all(
                math.isfinite(value) for sample in samples for value in sample.values()
            ),
        ),
        _contract_gate(
            "solver-evidence-not-claimed",
            spec["evidence_status"] == "adapter-ready-no-production-solve"
            and spec["execution"]["production_solver_status"]
            == "adapter-ready-not-run",
        ),
    ]
    return {
        "schema_version": "manufactured-verification-preflight/v0",
        "benchmark_id": spec["id"],
        "benchmark_sha256": sha256_json(spec),
        "status": "preflight-passed-no-solver-evidence",
        "solve_performed": False,
        "gates": gates,
        "warnings": [
            "The production adapter is assembled and audited, but no manufactured "
            "Poisson/continuity solve or mesh-refinement study was run."
        ],
    }


def _safe_evidence_hash(evidence: dict[str, Any]) -> str | None:
    try:
        return sha256_json(evidence)
    except (TypeError, ValueError):
        return None


def assess_solver_evidence(
    spec: dict[str, Any], evidence: dict[str, Any]
) -> dict[str, Any]:
    """Recompute all declared solver-evidence gates and retain rejections."""
    validate_specification(spec)
    structure_errors = _schema_messages(evidence, EVIDENCE_SCHEMA)
    structure_errors.extend(_nonfinite_paths(evidence))
    benchmark_hash = sha256_json(spec)
    evidence_hash = _safe_evidence_hash(evidence)
    if structure_errors:
        report = {
            "$schema": "../../schemas/manufactured-verification-report.schema.json",
            "schema_version": "manufactured-verification-report/v0",
            "benchmark_id": spec["id"],
            "benchmark_sha256": benchmark_hash,
            "input_evidence_sha256": evidence_hash,
            "status": "rejected",
            "gates": [
                _gate_le(
                    "evidence-structure",
                    float(len(structure_errors)),
                    0.0,
                    "failure-count",
                )
            ],
            "warnings": structure_errors,
        }
        Draft202012Validator(load_json(REPORT_SCHEMA)).validate(report)
        return report

    gates = [
        _contract_gate(
            "benchmark-identity",
            evidence["benchmark"] == {"id": spec["id"], "sha256": benchmark_hash},
        ),
        _contract_gate(
            "solver-version",
            evidence["solver"]["version"]
            == spec["dependencies"]["devsim"]["required_version"],
        ),
        _contract_gate("solver-converged", evidence["solver"]["converged"]),
        _contract_gate("all-levels-fresh", evidence["solver"]["all_levels_fresh"]),
        _contract_gate(
            "field-unit-sign-association-contract",
            evidence["field_contracts"] == spec["field_contracts"],
        ),
    ]

    expected_levels = spec["mesh_refinement"]["levels"]
    observed_levels = evidence["levels"]
    levels_match = len(expected_levels) == len(observed_levels) and all(
        observed["id"] == expected["id"]
        and observed["maximum_spacing_m"] == expected["maximum_spacing_m"]
        for observed, expected in zip(observed_levels, expected_levels, strict=True)
    )
    gates.append(_contract_gate("mesh-level-identity", levels_match))

    finest = observed_levels[-1]
    for field in ERROR_FIELDS:
        gates.append(
            _gate_le(
                f"fine-relative-l2:{field}",
                float(finest["relative_l2_errors"][field]),
                float(spec["acceptance"]["finest_relative_l2"][field]),
                "relative",
            )
        )
        order_threshold = float(spec["acceptance"]["minimum_pairwise_order"][field])
        for coarse, fine in zip(observed_levels, observed_levels[1:], strict=False):
            mesh_ratio = float(coarse["maximum_spacing_m"]) / float(
                fine["maximum_spacing_m"]
            )
            error_ratio = float(coarse["relative_l2_errors"][field]) / float(
                fine["relative_l2_errors"][field]
            )
            order = (
                math.log(error_ratio) / math.log(mesh_ratio)
                if mesh_ratio > 1.0 and error_ratio > 0.0
                else float("nan")
            )
            gates.append(
                _gate_ge(
                    f"pairwise-order:{coarse['id']}:{fine['id']}:{field}",
                    order,
                    order_threshold,
                    "observed-order",
                )
            )

    residual_acceptance = spec["acceptance"]["continuity_residual"]
    for level in observed_levels:
        gates.append(
            _gate_le(
                f"solver-final-relative:{level['id']}",
                float(level["solver_final_relative_error"]),
                float(spec["acceptance"]["solver_final_relative_error"]),
                "relative",
            )
        )
        gates.append(
            _contract_gate(
                f"contact-row-semantics:{level['id']}",
                level["row_semantics"]
                == "dirichlet-constraint-rows-not-continuity-pde-rows",
            )
        )
        observed_adapter = level["adapter_contract"]
        adapter_acceptance = spec["acceptance"]["adapter_contract"]
        for metric, threshold in (
            (
                "assembly_rhs_maximum_relative",
                "assembly_rhs_maximum_relative",
            ),
            (
                "contact_potential_maximum_abs_v",
                "contact_potential_maximum_abs_v",
            ),
            (
                "contact_electron_maximum_relative",
                "contact_carrier_maximum_relative",
            ),
            (
                "contact_hole_maximum_relative",
                "contact_carrier_maximum_relative",
            ),
            (
                "terminal_current_mapping_maximum_relative",
                "terminal_current_mapping_maximum_relative",
            ),
        ):
            gates.append(
                _gate_le(
                    f"adapter-contract:{level['id']}:{metric}",
                    float(observed_adapter[metric]),
                    float(adapter_acceptance[threshold]),
                    "V" if metric == "contact_potential_maximum_abs_v" else "relative",
                )
            )
        residuals = level["continuity_residuals"]
        for carrier in ("electron", "hole"):
            gates.append(
                _gate_le(
                    f"local-continuity:{level['id']}:{carrier}",
                    float(residuals[f"{carrier}_maximum_local_relative"]),
                    float(residual_acceptance["maximum_local_relative"]),
                    "relative",
                )
            )
            gates.append(
                _gate_le(
                    f"global-continuity:{level['id']}:{carrier}",
                    float(residuals[f"{carrier}_global_relative"]),
                    float(residual_acceptance["global_relative"]),
                    "relative",
                )
            )

    report = {
        "$schema": "../../schemas/manufactured-verification-report.schema.json",
        "schema_version": "manufactured-verification-report/v0",
        "benchmark_id": spec["id"],
        "benchmark_sha256": benchmark_hash,
        "input_evidence_sha256": evidence_hash,
        "status": "accepted" if all(gate["passed"] for gate in gates) else "rejected",
        "gates": gates,
        "warnings": [],
    }
    Draft202012Validator(load_json(REPORT_SCHEMA)).validate(report)
    return report


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    for command in ("preflight", "bernoulli-probe"):
        child = subparsers.add_parser(command)
        child.add_argument("--spec", type=Path, default=DEFAULT_SPEC)
    validate = subparsers.add_parser("validate")
    validate.add_argument("--spec", type=Path, default=DEFAULT_SPEC)
    validate.add_argument("--evidence", type=Path, required=True)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    spec = load_json(args.spec)
    if args.command == "preflight":
        result = preflight(spec)
    elif args.command == "bernoulli-probe":
        result = probe_devsim_bernoulli(spec)
    else:
        result = assess_solver_evidence(spec, load_json(args.evidence))
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
    return 1 if result["status"] == "rejected" else 0


if __name__ == "__main__":
    raise SystemExit(main())
