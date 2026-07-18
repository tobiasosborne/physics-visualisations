"""Seal v6 through a complete no-solve audit and raw-export recomputation."""

from __future__ import annotations

import argparse
import copy
import math
import re
import tempfile
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator

from . import charge_transport_3d_tracer_v5_evidence as v5
from . import charge_transport_3d_tracer_v5_evidence_v1 as v5e1
from . import charge_transport_3d_tracer_v6_evidence as v6
from .io import json_bytes, load_json, sha256_bytes

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CORRECTION = (
    ROOT / "benchmarks" / "pn-junction-charge-transport-3d-tracer-v6-evidence-v1.json"
)
DEFAULT_AUDIT_DIR = (
    ROOT / "runs" / "2026-07-18-charge-transport-3d-tracer-v6-evidence-v1-preflight"
)
DEFAULT_RUN_DIR = v6.DEFAULT_RUN_DIR
DEFAULT_REPORT = v6.DEFAULT_REPORT
CORRECTION_SCHEMA = (
    ROOT / "schemas" / "benchmark-charge-transport-3d-tracer-v6-evidence-v1.schema.json"
)

_ORIGINAL_VALIDATE_RESULT = v6._validate_result
_ORIGINAL_COPY_FRESH = v5._copy_fresh


class ChargeTransport3DV6EvidenceV1Error(RuntimeError):
    """Raised when the v6 evidence successor exceeds its frozen scope."""


def _sha256(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def _root_path(relative: str) -> Path:
    path = (ROOT / relative).resolve()
    if not path.is_relative_to(ROOT):
        raise ChargeTransport3DV6EvidenceV1Error(f"path escapes root: {relative}")
    return path


def _verify_hash(evidence: dict[str, Any]) -> Path:
    path = _root_path(evidence["path"])
    if not path.is_file() or _sha256(path) != evidence["sha256"]:
        raise ChargeTransport3DV6EvidenceV1Error(f"hash mismatch: {evidence['path']}")
    if "byte_length" in evidence and path.stat().st_size != evidence["byte_length"]:
        raise ChargeTransport3DV6EvidenceV1Error(
            f"byte length mismatch: {evidence['path']}"
        )
    return path


def _validate_schema(value: dict[str, Any]) -> None:
    schema = load_json(CORRECTION_SCHEMA)
    Draft202012Validator.check_schema(schema)
    errors = sorted(
        Draft202012Validator(schema).iter_errors(value),
        key=lambda error: list(error.absolute_path),
    )
    if errors:
        error = errors[0]
        location = ".".join(str(item) for item in error.absolute_path) or "<root>"
        raise ChargeTransport3DV6EvidenceV1Error(
            f"schema violation at {location}: {error.message}"
        )


def _export_recomputed_result(
    contract: dict[str, Any], result: dict[str, Any]
) -> tuple[dict[str, Any], dict[str, dict[str, float]]]:
    """Recompute derived diagnostics from immutable Float64 JSON evidence."""
    coordinate_normalized, _ = v5e1._match_coordinates(contract, result)
    recomputed = copy.deepcopy(result)
    benchmark = load_json(v5._verify_repo_hash(contract["base_benchmark"]))
    intrinsic = benchmark["material"]["intrinsic_carrier_density_per_m3"]
    discrepancies: dict[str, dict[str, float]] = {}
    for output_state, normalized_state in zip(
        recomputed["states"], coordinate_normalized["states"], strict=True
    ):
        raw = normalized_state["raw_nodes"]
        fields = normalized_state["fields"]
        sections = normalized_state["sections"]
        terminal = normalized_state["terminal"]
        by_x: dict[float, list[int]] = {}
        for index, coordinate in enumerate(raw["coordinates_m"]):
            by_x.setdefault(coordinate[0], []).append(index)
        expected_x = sorted(by_x)
        scale = max(
            max(abs(value) for value in sections["total_current_a"]),
            abs(terminal["current_a"]),
            v5.FLOAT64_MIN_NORMAL,
        )
        imbalance = normalized_state["diagnostics"]["assembled_total_carrier_residual"][
            "interior_total_carrier_imbalance_a"
        ]
        maximum_imbalance = max(abs(value) for value in imbalance)
        derived = {
            "minimum_electron_density_per_m3": min(raw["electron_density_per_m3"]),
            "minimum_hole_density_per_m3": min(raw["hole_density_per_m3"]),
            "mass_action_max_abs_log_error": max(
                abs(math.log(electron * hole / intrinsic**2))
                for electron, hole in zip(
                    raw["electron_density_per_m3"],
                    raw["hole_density_per_m3"],
                    strict=True,
                )
            ),
            "transverse_potential_spread_v": max(
                max(raw["potential_v"][index] for index in by_x[x])
                - min(raw["potential_v"][index] for index in by_x[x])
                for x in expected_x
            ),
            "transverse_electron_spread_decades": max(
                max(
                    math.log10(raw["electron_density_per_m3"][index])
                    for index in by_x[x]
                )
                - min(
                    math.log10(raw["electron_density_per_m3"][index])
                    for index in by_x[x]
                )
                for x in expected_x
            ),
            "transverse_hole_spread_decades": max(
                max(math.log10(raw["hole_density_per_m3"][index]) for index in by_x[x])
                - min(
                    math.log10(raw["hole_density_per_m3"][index]) for index in by_x[x]
                )
                for x in expected_x
            ),
            "section_current_uniformity_relative": (
                max(sections["total_current_a"]) - min(sections["total_current_a"])
            )
            / scale,
            "terminal_to_worst_section_relative": max(
                abs(terminal["current_a"] - value)
                for value in sections["total_current_a"]
            )
            / scale,
            "potential_drop_left_minus_right_v": fields["potential_v"][0]
            - fields["potential_v"][-1],
        }
        output_diagnostics = output_state["diagnostics"]
        for name, value in derived.items():
            producer = output_diagnostics[name]
            if producer != value:
                discrepancies[f"{output_state['id']}.{name}"] = {
                    "producer_double64_pre_export": producer,
                    "recomputed_float64_export": value,
                }
            output_diagnostics[name] = value
        output_residual = output_diagnostics["assembled_total_carrier_residual"]
        residual_derived = {
            "maximum_interior_total_carrier_imbalance_a": maximum_imbalance,
            "integrated_current_scale_a": scale,
            "maximum_relative_to_integrated_current": maximum_imbalance / scale,
        }
        for name, value in residual_derived.items():
            producer = output_residual[name]
            if producer != value:
                discrepancies[f"{output_state['id']}.residual.{name}"] = {
                    "producer_double64_pre_export": producer,
                    "recomputed_float64_export": value,
                }
            output_residual[name] = value
    return recomputed, discrepancies


def _corrected_validate_result(
    contract: dict[str, Any], result_path: Path, benchmark_sha256: str
) -> dict[str, Any]:
    original = load_json(result_path)
    for state in original["states"]:
        scientific_arrays = [
            state["raw_nodes"][name]
            for name in (
                "potential_v",
                "electron_density_per_m3",
                "hole_density_per_m3",
            )
        ] + [
            state["sections"][name]
            for name in (
                "electron_current_a",
                "hole_current_a",
                "total_current_a",
                "electron_current_density_a_per_m2",
                "hole_current_density_a_per_m2",
                "total_current_density_a_per_m2",
            )
        ]
        scientific_arrays.append(
            state["diagnostics"]["assembled_total_carrier_residual"][
                "interior_total_carrier_imbalance_a"
            ]
        )
        if (
            state["finite_active_unknown_count"] != 204
            or state["total_active_unknown_count"] != 204
            or not all(
                math.isfinite(value) for values in scientific_arrays for value in values
            )
            or not math.isfinite(state["terminal"]["current_a"])
        ):
            raise ChargeTransport3DV6EvidenceV1Error(
                "Float64 scientific export is not finite and complete"
            )
    recomputed, discrepancies = _export_recomputed_result(contract, original)
    required = "equilibrium.mass_action_max_abs_log_error"
    if required not in discrepancies:
        raise ChargeTransport3DV6EvidenceV1Error(
            "Double64-to-Float64 diagnostic blocker is no longer present"
        )
    with tempfile.TemporaryDirectory(
        prefix="physics-visualisations-v6-evidence-v1-"
    ) as tmp:
        path = Path(tmp) / "export-recomputed.json"
        path.write_bytes(json_bytes(recomputed))
        _ORIGINAL_VALIDATE_RESULT(contract, path, benchmark_sha256)
    return original


def _corrected_measure(
    contract: dict[str, Any], result: dict[str, Any]
) -> dict[str, float]:
    recomputed, _ = _export_recomputed_result(contract, result)
    normalized, _ = v5e1._match_coordinates(contract, recomputed)
    equilibrium, forward = normalized["states"]
    benchmark = load_json(v5._verify_repo_hash(contract["base_benchmark"]))
    material = benchmark["material"]
    doping = benchmark["doping"]
    thermal_voltage = (
        material["boltzmann_constant_j_per_k"]
        * material["temperature_k"]
        / material["elementary_charge_c"]
    )
    expected_built_in = thermal_voltage * math.log(
        doping["acceptor_density_per_m3"]
        * doping["donor_density_per_m3"]
        / material["intrinsic_carrier_density_per_m3"] ** 2
    )

    def endpoint_drop(state: dict[str, Any]) -> float:
        raw = state["raw_nodes"]
        by_x: dict[float, list[float]] = {}
        for coordinate, potential in zip(
            raw["coordinates_m"], raw["potential_v"], strict=True
        ):
            by_x.setdefault(coordinate[0], []).append(potential)
        x = sorted(by_x)
        left = sum(by_x[x[0]]) / len(by_x[x[0]])
        right = sum(by_x[x[-1]]) / len(by_x[x[-1]])
        return left - right

    def current_scale(state: dict[str, Any]) -> float:
        return max(
            max(abs(value) for value in state["sections"]["total_current_a"]),
            abs(state["terminal"]["current_a"]),
            v5.FLOAT64_MIN_NORMAL,
        )

    equilibrium_area = equilibrium["cross_section_area_m2"]
    forward_scale = current_scale(forward)
    equilibrium_imbalance = equilibrium["diagnostics"][
        "assembled_total_carrier_residual"
    ]["interior_total_carrier_imbalance_a"]
    forward_imbalance = forward["diagnostics"]["assembled_total_carrier_residual"][
        "interior_total_carrier_imbalance_a"
    ]
    oracle_result = copy.deepcopy(normalized)
    for state in oracle_result["states"]:
        state["terminal"]["current_density_a_per_m2"] = (
            state["terminal"]["current_a"] / state["cross_section_area_m2"]
        )
    values = {
        "boundary_audit": float(result["boundary_audit"]["passed"]),
        "finite_active_unknown_count": float(
            sum(state["finite_active_unknown_count"] for state in result["states"])
        ),
        "current_unit_roundtrip_relative": v5._unit_roundtrip_error(result),
        "minimum_carrier_density_per_m3": min(
            value
            for state in recomputed["states"]
            for value in (
                state["diagnostics"]["minimum_electron_density_per_m3"],
                state["diagnostics"]["minimum_hole_density_per_m3"],
            )
        ),
        "equilibrium_mass_action_max_abs_log_error": equilibrium["diagnostics"][
            "mass_action_max_abs_log_error"
        ],
        "equilibrium_built_in_potential_abs_error_v": abs(
            abs(endpoint_drop(equilibrium)) - expected_built_in
        ),
        "equilibrium_current_density_abs_a_per_m2": max(
            abs(equilibrium["terminal"]["current_a"]),
            max(abs(value) for value in equilibrium["sections"]["total_current_a"]),
        )
        / equilibrium_area,
        "equilibrium_carrier_imbalance_density_abs_a_per_m2": max(
            abs(value) for value in equilibrium_imbalance
        )
        / equilibrium_area,
        "maximum_transverse_potential_spread_v": max(
            state["diagnostics"]["transverse_potential_spread_v"]
            for state in recomputed["states"]
        ),
        "maximum_transverse_carrier_spread_decades": max(
            state["diagnostics"][name]
            for state in recomputed["states"]
            for name in (
                "transverse_electron_spread_decades",
                "transverse_hole_spread_decades",
            )
        ),
        "maximum_assembled_total_carrier_residual_relative": max(
            abs(value) for value in forward_imbalance
        )
        / forward_scale,
        "maximum_section_current_uniformity_relative": (
            max(forward["sections"]["total_current_a"])
            - min(forward["sections"]["total_current_a"])
        )
        / forward_scale,
        "maximum_terminal_to_worst_section_relative": max(
            abs(forward["terminal"]["current_a"] - value)
            for value in forward["sections"]["total_current_a"]
        )
        / forward_scale,
    }
    values.update(v5._devsim_1d_metrics(contract, oracle_result))
    values.update(v5e1._ORIGINAL_DEVSIM_2D_METRICS(contract, oracle_result))
    return values


def _corrected_gates(
    contract: dict[str, Any], result: dict[str, Any]
) -> list[dict[str, Any]]:
    measured = _corrected_measure(contract, result)
    gates = []
    for name, policy in contract["gates"].items():
        value = measured[name]
        comparison = policy["comparison"]
        threshold = policy["threshold"]
        passed = (
            value <= threshold
            if comparison == "<="
            else value > threshold
            if comparison == ">"
            else value == threshold
        )
        gates.append(
            {
                "name": name,
                "status": "passed" if passed else "failed",
                "measured": value,
                "threshold": threshold,
                "comparison": comparison,
            }
        )
    return gates


def _reuse_identical_copy(source: Path, destination: Path) -> None:
    if destination.exists():
        if destination.is_file() and destination.read_bytes() == source.read_bytes():
            return
        raise ChargeTransport3DV6EvidenceV1Error(
            f"existing seal copy differs: {destination}"
        )
    _ORIGINAL_COPY_FRESH(source, destination)


def _install_correction() -> None:
    v6._validate_result = _corrected_validate_result
    v6._measure = _corrected_measure
    v5._copy_fresh = _reuse_identical_copy


def _validate_audit_output(
    correction: dict[str, Any], output: dict[str, Any], benchmark_sha256: str
) -> None:
    audit = output["audit"]
    digests = [
        audit["data_digest_before"],
        audit["data_digest_after_construct"],
        audit["data_digest_after_unknowns"],
    ]
    equation_digests = [
        audit["scaffold_equation_digest_before"],
        audit["scaffold_equation_digest_after_construct"],
        audit["scaffold_equation_digest_after_unknowns"],
        audit["target_equation_digest_after_construct"],
        audit["target_equation_digest_after_unknowns"],
    ]
    if (
        output["schema_version"]
        != "charge-transport-direct3d-double64-evidence-preflight/v1"
        or output["status"] != "passed-complete-no-solve-preflight"
        or output["benchmark_sha256"] != benchmark_sha256
        or output["base_benchmark_sha256"]
        != load_json(_verify_hash(correction["original_benchmark"]))["base_benchmark"][
            "sha256"
        ]
        or output["pde_solve_performed"]
        or audit["data_field_inventory"]
        != correction["audit_policy"]["data_field_inventory"]
        or audit["physics_callback_inventory"]
        != correction["audit_policy"]["physics_callback_inventory"]
        or audit["fvm_system_field_inventory"]
        != correction["audit_policy"]["fvm_system_field_inventory"]
        or audit["sparse_solution_field_inventory"]
        != correction["audit_policy"]["sparse_solution_field_inventory"]
        or len(set(digests)) != 1
        or len(set(equation_digests)) != 1
        or audit["scaffold_unknown_digest"] != audit["target_unknown_digest"]
        or not all(re.fullmatch(r"[0-9a-f]{64}", value) for value in digests)
        or not all(re.fullmatch(r"[0-9a-f]{64}", value) for value in equation_digests)
        or not all(
            audit[name]
            for name in (
                "data_rewrap_equal",
                "equation_contract_equal",
                "grid_identity_equal",
                "data_identity_equal",
                "systems_distinct",
            )
        )
        or audit["scaffold_value_type"] != "Float64"
        or audit["target_value_type"] != "Double64"
        or "SparseSolutionArray{Float64" not in audit["scaffold_unknown_storage_type"]
        or "SparseSolutionArray{Double64" not in audit["target_unknown_storage_type"]
        or audit["scaffold_active_unknown_count"] != 204
        or audit["target_active_unknown_count"] != 204
        or audit["boundary_type_inventory"]
        != ["OhmicContact", "OhmicContact", "InterfaceNone"]
    ):
        raise ChargeTransport3DV6EvidenceV1Error("complete no-solve audit changed")
    contract = load_json(_verify_hash(correction["original_benchmark"]))
    v6._validate_boundary(contract, audit["boundary_audit"])


def validate_audit(
    correction_path: Path, run_dir: Path = DEFAULT_AUDIT_DIR
) -> dict[str, Any]:
    correction = validate_correction(correction_path, reproduce_blocker=False)
    benchmark = _verify_hash(correction["original_benchmark"])
    output = load_json(run_dir / "preflight.json")
    _validate_audit_output(correction, output, _sha256(benchmark))
    stdout = run_dir / "logs" / "preflight.stdout.log"
    stderr = run_dir / "logs" / "preflight.stderr.log"
    if stdout.read_bytes():
        raise ChargeTransport3DV6EvidenceV1Error("audit stdout changed")
    stderr_text = stderr.read_text(encoding="utf-8")
    exit_code, elapsed, _ = v5._parse_time_log(stderr_text)
    if (
        exit_code != 0
        or elapsed > correction["execution"]["preflight_timeout_s"]
        or "stage=complete-double64-evidence-preflight complete" not in stderr_text
        or "stage=equilibrium-3d start" in stderr_text
    ):
        raise ChargeTransport3DV6EvidenceV1Error("audit execution changed")
    return output


def validate_correction(
    correction_path: Path, *, reproduce_blocker: bool = True
) -> dict[str, Any]:
    correction = load_json(correction_path)
    _validate_schema(correction)
    benchmark_path = _verify_hash(correction["original_benchmark"])
    _verify_hash(correction["schema"])
    _verify_hash(correction["validator"])
    for evidence in correction["integration_sources"].values():
        _verify_hash(evidence)
    for evidence in correction["raw_evidence"].values():
        _verify_hash(evidence)
    contract = load_json(benchmark_path)
    v6._validate_contract(contract)
    result_path = _verify_hash(correction["raw_evidence"]["result"])
    benchmark_sha256 = _sha256(benchmark_path)
    if reproduce_blocker:
        try:
            _ORIGINAL_VALIDATE_RESULT(contract, result_path, benchmark_sha256)
        except v6.ChargeTransport3DV6EvidenceError as error:
            if "mass_action_max_abs_log_error" not in str(error):
                raise ChargeTransport3DV6EvidenceV1Error(
                    "original validator failed for an unexpected reason"
                ) from error
        else:
            raise ChargeTransport3DV6EvidenceV1Error(
                "original diagnostic blocker is no longer present"
            )
        result = _corrected_validate_result(contract, result_path, benchmark_sha256)
        producer_gates = v6._gates(contract, result)
        if any(gate["status"] != "passed" for gate in producer_gates):
            raise ChargeTransport3DV6EvidenceV1Error(
                "producer Double64 summary contradicts a frozen gate"
            )
        gates = _corrected_gates(contract, result)
        if any(gate["status"] != "passed" for gate in gates):
            raise ChargeTransport3DV6EvidenceV1Error(
                "raw-export gate recomputation is not accepted"
            )
    return correction


def _retain_bundle_evidence(
    correction_path: Path, correction: dict[str, Any], run_dir: Path, audit_dir: Path
) -> None:
    copies = {
        "evidence-v1/contract.json": correction_path,
        "evidence-v1/schema.json": _verify_hash(correction["schema"]),
        "evidence-v1/validator.py": _verify_hash(correction["validator"]),
        "evidence-v1/audit/preflight.json": audit_dir / "preflight.json",
        "evidence-v1/audit/preflight.stdout.log": audit_dir
        / "logs"
        / "preflight.stdout.log",
        "evidence-v1/audit/preflight.stderr.log": audit_dir
        / "logs"
        / "preflight.stderr.log",
    }
    for name, evidence in correction["integration_sources"].items():
        copies[f"evidence-v1/source/{name}-{Path(evidence['path']).name}"] = (
            _verify_hash(evidence)
        )
    for relative, source in copies.items():
        _reuse_identical_copy(source, run_dir / relative)


def seal_screen(
    correction_path: Path, run_dir: Path, audit_dir: Path = DEFAULT_AUDIT_DIR
) -> dict[str, Any]:
    correction = validate_correction(correction_path)
    validate_audit(correction_path, audit_dir)
    _retain_bundle_evidence(correction_path, correction, run_dir, audit_dir)
    _install_correction()
    report = v6.seal_screen(
        _verify_hash(correction["original_benchmark"]),
        run_dir,
        v6.DEFAULT_PREFLIGHT_DIR,
    )
    if report["status"] != "accepted-bounded-biased-tracer":
        raise ChargeTransport3DV6EvidenceV1Error("corrected v6 was not accepted")
    return report


def validate_screen(correction_path: Path, report_path: Path) -> dict[str, Any]:
    correction = validate_correction(correction_path)
    run_dir = report_path.parent.resolve()
    contract_copy = run_dir / "evidence-v1" / "contract.json"
    if (
        not contract_copy.is_file()
        or contract_copy.read_bytes() != correction_path.read_bytes()
    ):
        raise ChargeTransport3DV6EvidenceV1Error("sealed correction changed")
    copied_audit = run_dir / "evidence-v1" / "audit"
    output = load_json(copied_audit / "preflight.json")
    benchmark = _verify_hash(correction["original_benchmark"])
    _validate_audit_output(correction, output, _sha256(benchmark))
    stderr_text = (copied_audit / "preflight.stderr.log").read_text(encoding="utf-8")
    exit_code, elapsed, _ = v5._parse_time_log(stderr_text)
    if (
        (copied_audit / "preflight.stdout.log").read_bytes()
        or exit_code != 0
        or elapsed > correction["execution"]["preflight_timeout_s"]
    ):
        raise ChargeTransport3DV6EvidenceV1Error("sealed audit logs changed")
    _install_correction()
    report = v6.validate_screen(benchmark, report_path)
    if report["status"] != "accepted-bounded-biased-tracer" or any(
        gate["status"] != "passed" for gate in report["gates"]
    ):
        raise ChargeTransport3DV6EvidenceV1Error("sealed v6 disposition changed")
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    contract = commands.add_parser("contract")
    contract.add_argument("--correction", type=Path, default=DEFAULT_CORRECTION)
    audit = commands.add_parser("preflight")
    audit.add_argument("--correction", type=Path, default=DEFAULT_CORRECTION)
    audit.add_argument("--run-dir", type=Path, default=DEFAULT_AUDIT_DIR)
    seal = commands.add_parser("seal-screen")
    seal.add_argument("--correction", type=Path, default=DEFAULT_CORRECTION)
    seal.add_argument("--run-dir", type=Path, default=DEFAULT_RUN_DIR)
    seal.add_argument("--audit-dir", type=Path, default=DEFAULT_AUDIT_DIR)
    screen = commands.add_parser("screen")
    screen.add_argument("--correction", type=Path, default=DEFAULT_CORRECTION)
    screen.add_argument("--report", type=Path, default=DEFAULT_REPORT)
    args = parser.parse_args()
    try:
        if args.command == "contract":
            value = validate_correction(args.correction)
            print(f"validated {value['id']} correction")
        elif args.command == "preflight":
            value = validate_audit(args.correction, args.run_dir)
            print(f"validated {value['status']}")
        elif args.command == "seal-screen":
            value = seal_screen(args.correction, args.run_dir, args.audit_dir)
            print(f"sealed {value['status']}: {value['decision']}")
        else:
            value = validate_screen(args.correction, args.report)
            print(f"validated {value['status']}: {value['decision']}")
    except (
        ChargeTransport3DV6EvidenceV1Error,
        v6.ChargeTransport3DV6EvidenceError,
        v5.ChargeTransport3DV5EvidenceError,
        v5e1.ChargeTransport3DV5EvidenceV1Error,
    ) as error:
        parser.exit(1, f"ChargeTransport v6 evidence-v1 invalid: {error}\n")


if __name__ == "__main__":
    main()
