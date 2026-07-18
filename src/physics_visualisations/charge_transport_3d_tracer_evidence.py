"""Read-only validation of the rejected ChargeTransport direct-3D v2 tracer."""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator

from .io import load_json, sha256_bytes

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_BENCHMARK = (
    ROOT / "benchmarks" / "pn-junction-charge-transport-3d-tracer-v2.json"
)
DEFAULT_REPORT = (
    ROOT
    / "runs"
    / "2026-07-16-charge-transport-3d-tracer-v2-rejected-timeout"
    / "report.json"
)
BENCHMARK_SCHEMA = (
    ROOT / "schemas" / "benchmark-charge-transport-3d-tracer-v2.schema.json"
)
REPORT_SCHEMA = ROOT / "schemas" / "report-charge-transport-3d-tracer-v2.schema.json"


class ChargeTransport3DEvidenceError(RuntimeError):
    """Raised when retained v2 timeout evidence no longer satisfies its contract."""


def _sha256(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def _root_path(relative: str) -> Path:
    path = (ROOT / relative).resolve()
    if not path.is_relative_to(ROOT):
        raise ChargeTransport3DEvidenceError(f"path escapes repository: {relative}")
    return path


def _validate_schema(value: dict[str, Any], schema_path: Path) -> None:
    schema = load_json(schema_path)
    Draft202012Validator.check_schema(schema)
    errors = sorted(
        Draft202012Validator(schema).iter_errors(value),
        key=lambda error: list(error.absolute_path),
    )
    if errors:
        error = errors[0]
        location = ".".join(str(item) for item in error.absolute_path) or "<root>"
        raise ChargeTransport3DEvidenceError(
            f"schema violation at {location}: {error.message}"
        )


def _verify_hash(relative: str, expected: str) -> Path:
    path = _root_path(relative)
    if not path.is_file() or _sha256(path) != expected:
        raise ChargeTransport3DEvidenceError(f"hash mismatch: {relative}")
    return path


def _verify_contract_references(contract: dict[str, Any]) -> None:
    _verify_hash(
        contract["base_benchmark"]["path"],
        contract["base_benchmark"]["sha256"],
    )
    _verify_hash(
        contract["predecessor_v4"]["path"],
        contract["predecessor_v4"]["sha256"],
    )
    for predecessor in ("predecessor_v0", "predecessor_v1"):
        evidence = contract[predecessor]
        report_path = _verify_hash(evidence["report_path"], evidence["report_sha256"])
        _verify_hash(evidence["checksums_path"], evidence["checksums_sha256"])
        retained = load_json(report_path)
        if retained["status"] != evidence["required_status"]:
            raise ChargeTransport3DEvidenceError(
                f"{predecessor} terminal status changed"
            )
    environment = contract["environment"]
    _verify_hash(environment["project_path"], environment["project_sha256"])
    _verify_hash(environment["manifest_path"], environment["manifest_sha256"])
    for oracle in ("devsim_1d_bundle", "devsim_2d_validation"):
        evidence = contract["oracles"][oracle]
        path = _verify_hash(evidence["path"], evidence["sha256"])
        if oracle == "devsim_2d_validation":
            retained = load_json(path)
            if retained["status"] != evidence["required_status"]:
                raise ChargeTransport3DEvidenceError("DEVSIM 2D oracle status changed")


def _validate_preflight(contract: dict[str, Any], preflight: dict[str, Any]) -> None:
    if (
        preflight["status"] != "passed-no-solve-preflight"
        or preflight["equation_created"]
        or preflight["pde_solve_performed"]
        or preflight["custom_connectivity"]
        or preflight["mesh_owner"] != contract["mesh"]["owner"]
    ):
        raise ChargeTransport3DEvidenceError("preflight claim changed")
    environment = preflight["environment"]
    if environment["julia"] != contract["environment"]["julia_version"]:
        raise ChargeTransport3DEvidenceError("Julia version changed")
    if environment["threads"] != contract["execution"]["julia_threads"]:
        raise ChargeTransport3DEvidenceError("Julia thread count changed")
    for package, version in environment["packages"].items():
        if contract["environment"]["packages"][package] != version:
            raise ChargeTransport3DEvidenceError(f"package version changed: {package}")
    source_map = {
        "charge_transport_official_3d_example": contract["upstream_sources"][
            "charge_transport_official_3d_example"
        ]["sha256"],
        "charge_transport_system": contract["upstream_sources"][
            "charge_transport_system"
        ]["sha256"],
        "extendable_grids_simplexgrid": contract["upstream_sources"][
            "extendable_grids_simplexgrid"
        ]["sha256"],
    }
    for name, expected in source_map.items():
        if environment["source_evidence"][name]["sha256"] != expected:
            raise ChargeTransport3DEvidenceError(
                f"upstream source hash changed: {name}"
            )
    expected_counts = contract["mesh"]["expected_boundary_face_counts"]
    expected_mesh = {1: (17, 16), 2: (34, 32), 3: (68, 96)}
    if [audit["dimension"] for audit in preflight["audits"]] != [1, 2, 3]:
        raise ChargeTransport3DEvidenceError("preflight dimension inventory changed")
    for audit in preflight["audits"]:
        dimension = audit["dimension"]
        key = f"{dimension}d"
        counts = expected_counts[key]
        if (
            not audit["passed"]
            or (audit["node_count"], audit["cell_count"]) != expected_mesh[dimension]
            or audit["sidewall_face_count"] != counts["sidewalls"]
            or audit["unexpected_positive_boundary_regions"]
        ):
            raise ChargeTransport3DEvidenceError(
                f"dimension-{dimension} mesh audit changed"
            )
        for name in ("anode", "cathode"):
            contact = audit["contacts"][name]
            if (
                not contact["passed"]
                or contact["face_count"] != counts[name]
                or contact["maximum_x_error_m"] != 0.0
                or contact["transverse_extents_m"]
                != contact["expected_transverse_extents_m"]
            ):
                raise ChargeTransport3DEvidenceError(
                    f"dimension-{dimension} {name} audit changed"
                )


def validate(benchmark_path: Path, report_path: Path) -> dict[str, Any]:
    contract = load_json(benchmark_path)
    _validate_schema(contract, BENCHMARK_SCHEMA)
    _verify_contract_references(contract)
    report = load_json(report_path)
    _validate_schema(report, REPORT_SCHEMA)
    run_root = report_path.parent.resolve()
    if report["benchmark"]["sha256"] != _sha256(benchmark_path):
        raise ChargeTransport3DEvidenceError("report benchmark hash changed")
    for section in ("benchmark", "source"):
        evidence = report[section]
        path = (run_root / evidence["path"]).resolve()
        if not path.is_relative_to(run_root):
            raise ChargeTransport3DEvidenceError(f"{section} escapes run")
        if not path.is_file() or _sha256(path) != evidence["sha256"]:
            raise ChargeTransport3DEvidenceError(f"run {section} hash changed")
    preflight_path = (run_root / report["preflight"]["path"]).resolve()
    if _sha256(preflight_path) != report["preflight"]["sha256"]:
        raise ChargeTransport3DEvidenceError("preflight hash changed")
    _validate_preflight(contract, load_json(preflight_path))
    if (
        report["execution"]["process_cap_s"]
        != contract["execution"]["process_timeout_s"]
        or report["execution"]["compile_policy"]
        != contract["execution"]["julia_compile_policy"]
        or report["execution"]["exit_code"] != 124
        or report["progress"]["completed_state_count"] != 0
        or report["progress"]["pde_result_available"]
        or report["partial_output"]["byte_count"] != 0
        or report["partial_output"]["sha256"] != sha256_bytes(b"")
    ):
        raise ChargeTransport3DEvidenceError("timeout terminal evidence changed")
    gate_status = {gate["name"]: gate["status"] for gate in report["gates"]}
    if set(contract["gates"]) - gate_status.keys():
        raise ChargeTransport3DEvidenceError("scientific gate inventory incomplete")
    if any(gate_status[name] != "not-evaluated-timeout" for name in contract["gates"]):
        raise ChargeTransport3DEvidenceError("timeout gate was relabelled")
    checksum_path = run_root / "SHA256SUMS"
    for line in checksum_path.read_text(encoding="utf-8").splitlines():
        expected, relative = line.split("  ", 1)
        path = run_root / relative
        if not path.is_file() or _sha256(path) != expected:
            raise ChargeTransport3DEvidenceError(f"checksum mismatch: {relative}")
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--benchmark", type=Path, default=DEFAULT_BENCHMARK)
    parser.add_argument("--report", type=Path, default=DEFAULT_REPORT)
    args = parser.parse_args()
    try:
        report = validate(args.benchmark, args.report)
    except ChargeTransport3DEvidenceError as error:
        parser.exit(1, f"ChargeTransport v2 evidence invalid: {error}\n")
    print(f"validated {report['status']}: {report['decision']}")


if __name__ == "__main__":
    main()
