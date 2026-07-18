"""Validate ChargeTransport direct-3D v4 preflight and bounded screen evidence."""

from __future__ import annotations

import argparse
import re
import shutil
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator

from .io import json_bytes, load_json, sha256_bytes

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_BENCHMARK = (
    ROOT / "benchmarks" / "pn-junction-charge-transport-3d-equilibrium-v4.json"
)
DEFAULT_PREFLIGHT_DIR = (
    ROOT / "runs" / "2026-07-16-charge-transport-3d-equilibrium-v4-preflight"
)
DEFAULT_REPORT = (
    ROOT
    / "runs"
    / "2026-07-16-charge-transport-3d-equilibrium-v4-screen"
    / "report.json"
)
BENCHMARK_SCHEMA = (
    ROOT / "schemas" / "benchmark-charge-transport-3d-equilibrium-v4.schema.json"
)
PREFLIGHT_SCHEMA = (
    ROOT / "schemas" / "report-charge-transport-3d-preflight-v4.schema.json"
)
RESULT_SCHEMA = (
    ROOT / "schemas" / "result-charge-transport-3d-equilibrium-v4.schema.json"
)
REPORT_SCHEMA = (
    ROOT / "schemas" / "report-charge-transport-3d-equilibrium-v4.schema.json"
)


class ChargeTransport3DV4EvidenceError(RuntimeError):
    """Raised when retained v4 evidence violates its frozen contract."""


def _path_hash(
    path: Path, root: Path, *, include_length: bool = False
) -> dict[str, Any]:
    evidence: dict[str, Any] = {
        "path": str(path.relative_to(root)),
        "sha256": _sha256(path),
    }
    if include_length:
        evidence["byte_length"] = path.stat().st_size
    return evidence


def _copy_fresh(source: Path, destination: Path) -> None:
    if destination.exists():
        raise ChargeTransport3DV4EvidenceError(
            f"refusing to overwrite sealed input: {destination}"
        )
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(f".{destination.name}.seal-tmp")
    if temporary.exists():
        raise ChargeTransport3DV4EvidenceError(
            f"stale seal temporary exists: {temporary}"
        )
    shutil.copyfile(source, temporary)
    temporary.replace(destination)


def _write_fresh(path: Path, value: Any) -> None:
    if path.exists():
        raise ChargeTransport3DV4EvidenceError(
            f"refusing to overwrite sealed output: {path}"
        )
    temporary = path.with_name(f".{path.name}.seal-tmp")
    if temporary.exists():
        raise ChargeTransport3DV4EvidenceError(
            f"stale seal temporary exists: {temporary}"
        )
    temporary.write_bytes(json_bytes(value))
    temporary.replace(path)


def _parse_time_log(stderr_text: str) -> tuple[int, float]:
    exit_matches = re.findall(r"^\s*Exit status:\s*(\d+)\s*$", stderr_text, re.M)
    elapsed_matches = re.findall(
        r"^\s*Elapsed \(wall clock\) time \(h:mm:ss or m:ss\):\s*([^\s]+)\s*$",
        stderr_text,
        re.M,
    )
    if len(exit_matches) != 1 or len(elapsed_matches) != 1:
        raise ChargeTransport3DV4EvidenceError(
            "solver stderr must contain exactly one GNU time exit and elapsed record"
        )
    fields = elapsed_matches[0].split(":")
    if len(fields) == 2:
        elapsed = 60.0 * int(fields[0]) + float(fields[1])
    elif len(fields) == 3:
        elapsed = 3600.0 * int(fields[0]) + 60.0 * int(fields[1]) + float(fields[2])
    else:
        raise ChargeTransport3DV4EvidenceError("unrecognised GNU time elapsed value")
    if elapsed <= 0.0:
        raise ChargeTransport3DV4EvidenceError("non-positive solver elapsed time")
    return int(exit_matches[0]), elapsed


def _sha256(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def _safe_path(root: Path, relative: str) -> Path:
    path = (root / relative).resolve()
    if not path.is_relative_to(root.resolve()):
        raise ChargeTransport3DV4EvidenceError(f"path escapes root: {relative}")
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
        raise ChargeTransport3DV4EvidenceError(
            f"schema violation at {location}: {error.message}"
        )


def _verify_hash(root: Path, evidence: dict[str, Any]) -> Path:
    path = _safe_path(root, evidence["path"])
    if not path.is_file() or _sha256(path) != evidence["sha256"]:
        raise ChargeTransport3DV4EvidenceError(f"hash mismatch: {evidence['path']}")
    if "byte_length" in evidence and path.stat().st_size != evidence["byte_length"]:
        raise ChargeTransport3DV4EvidenceError(
            f"byte length mismatch: {evidence['path']}"
        )
    return path


def _validate_contract(contract: dict[str, Any]) -> None:
    _validate_schema(contract, BENCHMARK_SCHEMA)
    _verify_hash(ROOT, contract["base_benchmark"])
    predecessor = contract["predecessor_v3"]
    predecessor_benchmark = {
        "path": predecessor["benchmark_path"],
        "sha256": predecessor["benchmark_sha256"],
    }
    predecessor_report = {
        "path": predecessor["report_path"],
        "sha256": predecessor["report_sha256"],
    }
    predecessor_checksums = {
        "path": predecessor["checksums_path"],
        "sha256": predecessor["checksums_sha256"],
    }
    _verify_hash(ROOT, predecessor_benchmark)
    report_path = _verify_hash(ROOT, predecessor_report)
    _verify_hash(ROOT, predecessor_checksums)
    if load_json(report_path)["status"] != predecessor["required_status"]:
        raise ChargeTransport3DV4EvidenceError("v3 predecessor status changed")
    environment = contract["environment"]
    _verify_hash(
        ROOT,
        {"path": environment["project_path"], "sha256": environment["project_sha256"]},
    )
    _verify_hash(
        ROOT,
        {
            "path": environment["manifest_path"],
            "sha256": environment["manifest_sha256"],
        },
    )
    source_path = _verify_hash(ROOT, contract["source_evidence"])
    source_text = source_path.read_text(encoding="utf-8")
    for name in (
        "charge_transport_module_sha256",
        "charge_transport_system_sha256",
        "charge_transport_physics_sha256",
        "official_unstructured_3d_example_sha256",
        "official_unstructured_2d_example_sha256",
        "official_tensor_3d_example_sha256",
    ):
        if contract["source_evidence"][name] not in source_text:
            raise ChargeTransport3DV4EvidenceError(
                f"source hash absent from excerpt: {name}"
            )
    for name in ("support", "preflight", "runner"):
        _verify_hash(ROOT, contract["integration_mechanics"][name])
    for name in ("benchmark", "preflight", "result", "report"):
        _verify_hash(ROOT, contract["schemas"][name])
    v3 = load_json(_safe_path(ROOT, predecessor["benchmark_path"]))
    if (
        contract["geometry"] != v3["geometry"]
        or contract["state"] != v3["state"]
        or contract["solver_control"] != v3["solver_control"]
        or contract["environment"] != v3["environment"]
    ):
        raise ChargeTransport3DV4EvidenceError("v3 physical policy changed")
    for name, value in v3["mesh"].items():
        if contract["mesh"][name] != value:
            raise ChargeTransport3DV4EvidenceError(f"v3 mesh policy changed: {name}")
    for name in (
        "julia_threads",
        "process_timeout_s",
        "julia_compile_policy",
        "network_permitted",
    ):
        if contract["execution"][name] != v3["execution"][name]:
            raise ChargeTransport3DV4EvidenceError(
                f"v3 execution policy changed: {name}"
            )


def _validate_boundary_audit(contract: dict[str, Any], audit: dict[str, Any]) -> None:
    mesh = contract["mesh"]
    if (
        not audit["passed"]
        or audit["node_count"] != mesh["expected_node_count"]
        or audit["cell_count"] != mesh["expected_cell_count"]
        or audit["boundary_region_inventory"]
        != mesh["expected_boundary_region_inventory"]
        or audit["zero_region_face_count"] != 0
        or audit["sidewall_region"] != mesh["sidewall_region"]
        or audit["sidewall_face_count"] != mesh["expected_sidewall_face_count"]
    ):
        raise ChargeTransport3DV4EvidenceError("boundary audit changed")
    for name, region in (("anode", 1), ("cathode", 2)):
        contact = audit["contacts"][name]
        if (
            not contact["passed"]
            or contact["region"] != region
            or contact["face_count"] != mesh["expected_contact_face_count_each"]
            or contact["node_count"] != mesh["expected_contact_node_count_each"]
            or contact["maximum_x_error_m"] != 0.0
            or contact["transverse_extents_m"]
            != [
                [0, contract["geometry"]["width_m"]],
                [0, contract["geometry"]["depth_m"]],
            ]
        ):
            raise ChargeTransport3DV4EvidenceError(f"{name} contact audit changed")


def _validate_system_checkpoint(
    contract: dict[str, Any], checkpoint: dict[str, Any], benchmark_sha256: str
) -> None:
    if (
        checkpoint.get("schema_version") != "charge-transport-direct3d-checkpoint/v4"
        or checkpoint.get("stage") != "system-built"
        or checkpoint.get("benchmark_sha256") != benchmark_sha256
        or checkpoint.get("base_benchmark_sha256")
        != contract["base_benchmark"]["sha256"]
        or checkpoint.get("mesh_owner") != contract["mesh"]["owner"]
        or checkpoint.get("custom_connectivity")
        or not checkpoint.get("equation_system_created")
        or checkpoint.get("pde_solve_started")
        or checkpoint.get("boundary_type_inventory")
        != contract["preflight_gates"]["boundary_type_inventory"]
    ):
        raise ChargeTransport3DV4EvidenceError("system checkpoint changed")
    _validate_boundary_audit(contract, checkpoint["boundary_audit"])


def _write_checksum_manifest(run_root: Path) -> None:
    manifest = run_root / "SHA256SUMS"
    if manifest.exists():
        raise ChargeTransport3DV4EvidenceError("refusing to overwrite SHA256SUMS")
    paths = sorted(
        path
        for path in run_root.rglob("*")
        if path.is_file() and path.name != "SHA256SUMS"
    )
    lines = [f"{_sha256(path)}  {path.relative_to(run_root)}\n" for path in paths]
    temporary = run_root / ".SHA256SUMS.seal-tmp"
    if temporary.exists():
        raise ChargeTransport3DV4EvidenceError("stale checksum temporary exists")
    temporary.write_text("".join(lines), encoding="utf-8")
    temporary.replace(manifest)


def seal_screen(
    benchmark_path: Path,
    run_root: Path,
    preflight_root: Path = DEFAULT_PREFLIGHT_DIR,
) -> dict[str, Any]:
    """Seal exactly one already-executed raw screen, including failed outcomes."""
    contract = load_json(benchmark_path)
    _validate_contract(contract)
    validate_preflight(benchmark_path, preflight_root)
    run_root = run_root.resolve()
    if not run_root.is_dir():
        raise ChargeTransport3DV4EvidenceError("screen run directory is missing")
    if (run_root / "report.json").exists() or (run_root / "SHA256SUMS").exists():
        raise ChargeTransport3DV4EvidenceError("screen run is already sealed")
    stdout = run_root / "logs" / "solver.stdout.log"
    stderr = run_root / "logs" / "solver.stderr.log"
    if not stdout.is_file() or not stderr.is_file():
        raise ChargeTransport3DV4EvidenceError("screen logs are incomplete")
    stderr_text = stderr.read_text(encoding="utf-8")
    exit_code, elapsed = _parse_time_log(stderr_text)

    canonical_inputs = {
        "benchmark.json": benchmark_path,
        "source/v4_support.jl": _safe_path(
            ROOT, contract["integration_mechanics"]["support"]["path"]
        ),
        "source/run_equilibrium_v4.jl": _safe_path(
            ROOT, contract["integration_mechanics"]["runner"]["path"]
        ),
        "preflight.json": preflight_root / "preflight.json",
        "environment/Project.toml": _safe_path(
            ROOT, contract["environment"]["project_path"]
        ),
        "environment/Manifest.toml": _safe_path(
            ROOT, contract["environment"]["manifest_path"]
        ),
    }
    for relative, source in canonical_inputs.items():
        _copy_fresh(source, run_root / relative)

    benchmark_sha256 = _sha256(benchmark_path)
    system_checkpoint_path = run_root / "raw" / "checkpoint-system-built.json"
    equilibrium_checkpoint_path = run_root / "raw" / "checkpoint-equilibrium.json"
    result_path = run_root / "raw" / "result.json"
    system_checkpoint_valid = False
    if system_checkpoint_path.is_file():
        try:
            _validate_system_checkpoint(
                contract, load_json(system_checkpoint_path), benchmark_sha256
            )
            system_checkpoint_valid = True
        except (ChargeTransport3DV4EvidenceError, KeyError, ValueError):
            system_checkpoint_valid = False

    result_valid = False
    if result_path.is_file() and equilibrium_checkpoint_path.is_file():
        try:
            _validate_result(contract, result_path, benchmark_sha256)
            result_valid = (
                equilibrium_checkpoint_path.read_bytes() == result_path.read_bytes()
            )
        except (ChargeTransport3DV4EvidenceError, KeyError, ValueError):
            result_valid = False

    completed_markers = re.findall(r"^stage=([^\s]+) complete$", stderr_text, re.M)
    started_markers = re.findall(r"^stage=([^\s]+) start$", stderr_text, re.M)
    success = (
        exit_code == 0
        and elapsed <= contract["execution"]["process_timeout_s"]
        and system_checkpoint_valid
        and result_valid
        and "equilibrium-3d" in completed_markers
    )
    if success:
        status = "backend-finite-equilibrium"
        decision = "eligible-for-scientific-gate-successor-not-physics-accepted"
        gate_status = "passed"
        result_evidence: dict[str, Any] | None = _path_hash(result_path, run_root)
        classification_reason = "zero-exit-valid-checkpoints-and-finite-result"
    elif exit_code == 124:
        status = "rejected-timeout"
        decision = "not-eligible-timeout"
        gate_status = "not-evaluated-timeout"
        result_evidence = None
        classification_reason = "timeout-exit-124"
    else:
        status = "rejected-process-error"
        decision = "not-eligible-process-error"
        gate_status = "not-evaluated-process-error"
        result_evidence = None
        classification_reason = f"exit-{exit_code}-or-invalid-terminal-checkpoint"

    report = {
        "$schema": "https://physics-visualisations.local/schemas/report-charge-transport-3d-equilibrium-v4.schema.json",
        "schema_version": "charge-transport-direct3d-equilibrium-report/v4",
        "status": status,
        "decision": decision,
        "claim_level": (
            "bounded-backend-equilibrium-discriminator-not-physics-acceptance"
        ),
        "benchmark": _path_hash(run_root / "benchmark.json", run_root),
        "support": _path_hash(
            run_root / "source" / "v4_support.jl", run_root, include_length=True
        ),
        "runner": _path_hash(
            run_root / "source" / "run_equilibrium_v4.jl",
            run_root,
            include_length=True,
        ),
        "preflight": _path_hash(run_root / "preflight.json", run_root),
        "environment": {
            "project": _path_hash(run_root / "environment" / "Project.toml", run_root),
            "manifest": _path_hash(
                run_root / "environment" / "Manifest.toml", run_root
            ),
            "julia": contract["environment"]["julia_version"],
            "packages": contract["environment"]["packages"],
        },
        "execution": {
            "exit_code": exit_code,
            "elapsed_wall_s": elapsed,
            "process_cap_s": contract["execution"]["process_timeout_s"],
            "julia_threads": contract["execution"]["julia_threads"],
            "compilation_policy": contract["execution"]["julia_compile_policy"],
            "network_used": False,
            "stdout_path": "logs/solver.stdout.log",
            "stdout_sha256": _sha256(stdout),
            "stderr_path": "logs/solver.stderr.log",
            "stderr_sha256": _sha256(stderr),
        },
        "progress": {
            "started_markers": started_markers,
            "completed_markers": completed_markers,
            "system_checkpoint_present": system_checkpoint_path.is_file(),
            "system_checkpoint_valid": system_checkpoint_valid,
            "equilibrium_checkpoint_present": equilibrium_checkpoint_path.is_file(),
            "result_present": result_path.is_file(),
            "result_valid": result_valid,
            "classification_reason": classification_reason,
        },
        "result": result_evidence,
        "gates": [
            {"name": name, "status": gate_status} for name in contract["screen_gates"]
        ],
        "limitations": contract["limitations"],
    }
    _validate_schema(report, REPORT_SCHEMA)
    _write_fresh(run_root / "report.json", report)
    _write_checksum_manifest(run_root)
    validate_screen(benchmark_path, run_root / "report.json")
    return report


def _validate_checksums(run_root: Path) -> None:
    checksum_path = run_root / "SHA256SUMS"
    if not checksum_path.is_file():
        raise ChargeTransport3DV4EvidenceError("SHA256SUMS missing")
    recorded: set[str] = set()
    for line in checksum_path.read_text(encoding="utf-8").splitlines():
        expected, relative = line.split("  ", 1)
        if relative in recorded:
            raise ChargeTransport3DV4EvidenceError(
                f"duplicate checksum path: {relative}"
            )
        recorded.add(relative)
        path = _safe_path(run_root, relative)
        if not path.is_file() or _sha256(path) != expected:
            raise ChargeTransport3DV4EvidenceError(f"checksum mismatch: {relative}")
    actual = {
        str(path.relative_to(run_root))
        for path in run_root.rglob("*")
        if path.is_file() and path.name != "SHA256SUMS"
    }
    if recorded != actual:
        raise ChargeTransport3DV4EvidenceError(
            "SHA256SUMS inventory does not match run bundle"
        )


def validate_preflight(benchmark_path: Path, run_root: Path) -> dict[str, Any]:
    contract = load_json(benchmark_path)
    _validate_contract(contract)
    preflight_path = run_root / "preflight.json"
    preflight = load_json(preflight_path)
    _validate_schema(preflight, PREFLIGHT_SCHEMA)
    if (
        preflight["benchmark_sha256"] != _sha256(benchmark_path)
        or preflight["base_benchmark_sha256"] != contract["base_benchmark"]["sha256"]
        or not preflight["equation_system_created"]
        or preflight["pde_solve_performed"]
        or not preflight["interface_none_set_contact_noop"]
        or preflight["boundary_type_inventory"]
        != contract["preflight_gates"]["boundary_type_inventory"]
    ):
        raise ChargeTransport3DV4EvidenceError("preflight claim changed")
    _validate_boundary_audit(contract, preflight["boundary_audit"])
    stdout = run_root / "logs" / "preflight.stdout.log"
    stderr = run_root / "logs" / "preflight.stderr.log"
    if not stdout.is_file() or stdout.read_bytes():
        raise ChargeTransport3DV4EvidenceError("preflight stdout changed")
    stderr_text = stderr.read_text(encoding="utf-8")
    required = (
        "stage=build-system-3d complete",
        "stage=interface-none-api-probe complete",
        "stage=preflight-output complete",
        "Exit status: 0",
    )
    if any(marker not in stderr_text for marker in required):
        raise ChargeTransport3DV4EvidenceError("preflight log incomplete")
    if "stage=equilibrium-3d start" in stderr_text:
        raise ChargeTransport3DV4EvidenceError("preflight entered equilibrium")
    _validate_checksums(run_root)
    return preflight


def _validate_result(
    contract: dict[str, Any], result_path: Path, benchmark_sha256: str
) -> dict[str, Any]:
    result = load_json(result_path)
    _validate_schema(result, RESULT_SCHEMA)
    if (
        result["benchmark_sha256"] != benchmark_sha256
        or result["base_benchmark_sha256"] != contract["base_benchmark"]["sha256"]
        or result["finite_active_unknown_count"]
        != contract["screen_gates"]["finite_active_unknown_count"]
        or result["total_active_unknown_count"]
        != contract["screen_gates"]["total_active_unknown_count"]
        or result["potential_min_v"] > result["potential_max_v"]
    ):
        raise ChargeTransport3DV4EvidenceError("equilibrium result changed")
    _validate_boundary_audit(contract, result["boundary_audit"])
    return result


def validate_screen(benchmark_path: Path, report_path: Path) -> dict[str, Any]:
    contract = load_json(benchmark_path)
    _validate_contract(contract)
    report = load_json(report_path)
    _validate_schema(report, REPORT_SCHEMA)
    run_root = report_path.parent.resolve()
    if report["benchmark"]["sha256"] != _sha256(benchmark_path):
        raise ChargeTransport3DV4EvidenceError("screen benchmark hash changed")
    benchmark_copy = _verify_hash(run_root, report["benchmark"])
    if benchmark_copy.read_bytes() != benchmark_path.read_bytes():
        raise ChargeTransport3DV4EvidenceError("screen benchmark copy changed")
    for name in ("support", "runner"):
        path = _verify_hash(run_root, report[name])
        expected = contract["integration_mechanics"][name]
        if (
            report[name]["sha256"] != expected["sha256"]
            or report[name]["byte_length"] != expected["byte_length"]
            or path.stat().st_size != expected["byte_length"]
        ):
            raise ChargeTransport3DV4EvidenceError(f"screen {name} contract changed")
    preflight_copy = _verify_hash(run_root, report["preflight"])
    canonical_preflight = DEFAULT_PREFLIGHT_DIR / "preflight.json"
    if preflight_copy.read_bytes() != canonical_preflight.read_bytes():
        raise ChargeTransport3DV4EvidenceError("screen preflight copy changed")
    for name in ("project", "manifest"):
        path = _verify_hash(run_root, report["environment"][name])
        expected_sha256 = contract["environment"][f"{name}_sha256"]
        if report["environment"][name]["sha256"] != expected_sha256:
            raise ChargeTransport3DV4EvidenceError(f"screen environment {name} changed")
        if _sha256(path) != expected_sha256:
            raise ChargeTransport3DV4EvidenceError(
                f"screen environment {name} hash changed"
            )
    if (
        report["environment"]["julia"] != contract["environment"]["julia_version"]
        or report["environment"]["packages"] != contract["environment"]["packages"]
    ):
        raise ChargeTransport3DV4EvidenceError("screen environment claim changed")
    execution = report["execution"]
    stdout = _safe_path(run_root, execution["stdout_path"])
    stderr = _safe_path(run_root, execution["stderr_path"])
    if _sha256(stdout) != execution["stdout_sha256"]:
        raise ChargeTransport3DV4EvidenceError("screen stdout hash changed")
    if _sha256(stderr) != execution["stderr_sha256"]:
        raise ChargeTransport3DV4EvidenceError("screen stderr hash changed")
    if execution["process_cap_s"] != contract["execution"]["process_timeout_s"]:
        raise ChargeTransport3DV4EvidenceError("screen execution policy changed")
    if execution["elapsed_wall_s"] > execution["process_cap_s"] + 5.0:
        raise ChargeTransport3DV4EvidenceError("screen exceeded timeout kill window")
    stderr_text = stderr.read_text(encoding="utf-8")
    parsed_exit, parsed_elapsed = _parse_time_log(stderr_text)
    if (
        execution["exit_code"] != parsed_exit
        or execution["elapsed_wall_s"] != parsed_elapsed
    ):
        raise ChargeTransport3DV4EvidenceError("screen time log claim changed")
    gate_status = {gate["name"]: gate["status"] for gate in report["gates"]}
    if len(gate_status) != len(report["gates"]) or set(gate_status) != set(
        contract["screen_gates"]
    ):
        raise ChargeTransport3DV4EvidenceError("screen gate inventory changed")
    if report["status"] == "backend-finite-equilibrium":
        if (
            report["decision"]
            != "eligible-for-scientific-gate-successor-not-physics-accepted"
            or execution["exit_code"] != 0
            or execution["elapsed_wall_s"] > execution["process_cap_s"]
            or report["result"] is None
            or set(gate_status.values()) != {"passed"}
            or "stage=equilibrium-3d complete" not in stderr_text
        ):
            raise ChargeTransport3DV4EvidenceError("success claim changed")
        system_checkpoint = run_root / "raw" / "checkpoint-system-built.json"
        if not system_checkpoint.is_file():
            raise ChargeTransport3DV4EvidenceError("system checkpoint missing")
        _validate_system_checkpoint(
            contract,
            load_json(system_checkpoint),
            report["benchmark"]["sha256"],
        )
        result_path = _verify_hash(run_root, report["result"])
        _validate_result(contract, result_path, report["benchmark"]["sha256"])
        checkpoint = run_root / "raw" / "checkpoint-equilibrium.json"
        if (
            not checkpoint.is_file()
            or checkpoint.read_bytes() != result_path.read_bytes()
        ):
            raise ChargeTransport3DV4EvidenceError(
                "equilibrium checkpoint differs from result"
            )
    else:
        expected = (
            "not-evaluated-timeout"
            if report["status"] == "rejected-timeout"
            else "not-evaluated-process-error"
        )
        expected_decision = (
            "not-eligible-timeout"
            if report["status"] == "rejected-timeout"
            else "not-eligible-process-error"
        )
        expected_exit = execution["exit_code"] == 124
        if report["status"] == "rejected-process-error":
            expected_exit = execution["exit_code"] != 124
        if (
            report["decision"] != expected_decision
            or not expected_exit
            or report["result"] is not None
            or set(gate_status.values()) != {expected}
        ):
            raise ChargeTransport3DV4EvidenceError("failed-run gates changed")
    _validate_checksums(run_root)
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    preflight = subparsers.add_parser("preflight")
    preflight.add_argument("--benchmark", type=Path, default=DEFAULT_BENCHMARK)
    preflight.add_argument("--run-dir", type=Path, default=DEFAULT_PREFLIGHT_DIR)
    seal = subparsers.add_parser("seal-screen")
    seal.add_argument("--benchmark", type=Path, default=DEFAULT_BENCHMARK)
    seal.add_argument("--run-dir", type=Path, default=DEFAULT_REPORT.parent)
    seal.add_argument("--preflight-dir", type=Path, default=DEFAULT_PREFLIGHT_DIR)
    screen = subparsers.add_parser("screen")
    screen.add_argument("--benchmark", type=Path, default=DEFAULT_BENCHMARK)
    screen.add_argument("--report", type=Path, default=DEFAULT_REPORT)
    args = parser.parse_args()
    try:
        if args.command == "preflight":
            result = validate_preflight(args.benchmark, args.run_dir)
            print(f"validated {result['status']}")
        elif args.command == "seal-screen":
            result = seal_screen(args.benchmark, args.run_dir, args.preflight_dir)
            print(f"sealed {result['status']}: {result['decision']}")
        else:
            result = validate_screen(args.benchmark, args.report)
            print(f"validated {result['status']}: {result['decision']}")
    except ChargeTransport3DV4EvidenceError as error:
        parser.exit(1, f"ChargeTransport v4 evidence invalid: {error}\n")


if __name__ == "__main__":
    main()
