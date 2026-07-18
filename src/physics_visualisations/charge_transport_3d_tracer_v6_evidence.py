"""Seal and independently validate the Double64 direct-3D v6 tracer."""

from __future__ import annotations

import argparse
import copy
import re
import tempfile
from pathlib import Path
from typing import Any

from . import charge_transport_3d_tracer_v5_evidence as v5
from . import charge_transport_3d_tracer_v5_evidence_v1 as v5e1
from .io import json_bytes, load_json

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_BENCHMARK = (
    ROOT / "benchmarks" / "pn-junction-charge-transport-3d-tracer-v6.json"
)
DEFAULT_PREFLIGHT_DIR = (
    ROOT / "runs" / "2026-07-18-charge-transport-3d-tracer-v6-preflight"
)
DEFAULT_RUN_DIR = ROOT / "runs" / "2026-07-18-charge-transport-3d-tracer-v6-screen"
DEFAULT_REPORT = DEFAULT_RUN_DIR / "report.json"
BENCHMARK_SCHEMA = (
    ROOT / "schemas" / "benchmark-charge-transport-3d-tracer-v6.schema.json"
)
RESULT_SCHEMA = ROOT / "schemas" / "result-charge-transport-3d-tracer-v6.schema.json"
REPORT_SCHEMA = ROOT / "schemas" / "report-charge-transport-3d-tracer-v6.schema.json"


class ChargeTransport3DV6EvidenceError(RuntimeError):
    """Raised when v6 evidence violates its frozen precision discriminator."""


def _verify(evidence: dict[str, Any]) -> Path:
    try:
        return v5._verify_repo_hash(evidence)
    except v5.ChargeTransport3DV5EvidenceError as error:
        raise ChargeTransport3DV6EvidenceError(str(error)) from error


def _validate_contract(contract: dict[str, Any]) -> None:
    v5._validate_schema(contract, BENCHMARK_SCHEMA)
    _verify(contract["base_benchmark"])
    predecessor = contract["predecessor_v5"]
    predecessor_benchmark = _verify(predecessor["benchmark"])
    predecessor_report = _verify(predecessor["report"])
    _verify(predecessor["checksums"])
    correction = _verify(predecessor["evidence_correction"])
    retained = v5e1.validate_screen(correction, predecessor_report)
    failed = [gate for gate in retained["gates"] if gate["status"] == "failed"]
    if (
        retained["status"] != predecessor["required_status"]
        or len(failed) != 1
        or failed[0]["name"] != predecessor["required_failed_gate"]
        or failed[0]["measured"] != predecessor["required_failed_value"]
    ):
        raise ChargeTransport3DV6EvidenceError("v5 predecessor disposition changed")

    environment = contract["environment"]
    _verify(
        {"path": environment["project_path"], "sha256": environment["project_sha256"]}
    )
    _verify(
        {
            "path": environment["manifest_path"],
            "sha256": environment["manifest_sha256"],
        }
    )
    for evidence in contract["schemas"].values():
        _verify(evidence)
    for name in (
        "v4_support",
        "v5_support",
        "v6_support",
        "preflight",
        "runner",
        "validator",
    ):
        _verify(contract["integration_mechanics"][name])

    v5_contract = load_json(predecessor_benchmark)
    for name in ("base_benchmark", "geometry", "mesh", "states", "oracles", "gates"):
        if contract[name] != v5_contract[name]:
            raise ChargeTransport3DV6EvidenceError(f"v5 policy changed: {name}")
    v6_control = dict(contract["solver_control"])
    if v6_control.pop("value_type") != "Double64":
        raise ChargeTransport3DV6EvidenceError("v6 value type changed")
    v5_control = dict(v5_contract["solver_control"])
    v5_control.pop("value_type")
    if v6_control != v5_control:
        raise ChargeTransport3DV6EvidenceError("v5 nonlinear policy changed")
    v6_environment = copy.deepcopy(environment)
    if v6_environment["packages"].pop("DoubleFloats") != "1.9.4":
        raise ChargeTransport3DV6EvidenceError("DoubleFloats version changed")
    if v6_environment != v5_contract["environment"]:
        raise ChargeTransport3DV6EvidenceError("v5 environment changed")
    if contract["integration_mechanics"]["precision_change"] != {
        "unknown_assembly_algebra_from": "Float64",
        "unknown_assembly_algebra_to": "Double64",
        "physical_parameter_source": "Float64 unchanged",
        "json_scientific_export": "Float64 rounded once after diagnostics",
        "equilibrium_correction_passes": 0,
        "scaffold_system_solved": False,
        "target_system_solved": "Double64 only",
    }:
        raise ChargeTransport3DV6EvidenceError("precision-only change widened")


def _validate_boundary(contract: dict[str, Any], audit: dict[str, Any]) -> None:
    try:
        v5._validate_boundary(contract, audit)
    except v5.ChargeTransport3DV5EvidenceError as error:
        raise ChargeTransport3DV6EvidenceError(str(error)) from error


def _validate_preflight_output(
    contract: dict[str, Any], output: dict[str, Any], benchmark_sha256: str
) -> None:
    """Validate the no-solve discriminator independently of its execution logs."""
    if (
        output["schema_version"] != "charge-transport-direct3d-double64-preflight/v6"
        or output["status"] != "passed-no-solve-preflight"
        or output["benchmark_sha256"] != benchmark_sha256
        or output["base_benchmark_sha256"] != contract["base_benchmark"]["sha256"]
        or output["value_type"] != "Double64"
        or output["unknown_value_type"] != "Double64"
        or output["active_unknown_count"] != 204
        or "Sparse" not in output["unknown_storage_type"]
        or not output["physical_data_rewrap_idempotent"]
        or output["systems_constructed"]
        != ["Float64 unsolved scaffold", "Double64 target"]
        or output["solved_system"] is not None
        or not output["equation_system_created"]
        or output["pde_solve_performed"]
    ):
        raise ChargeTransport3DV6EvidenceError("Double64 preflight changed")
    if not re.fullmatch(r"[0-9a-f]{64}", output["physical_snapshot_sha256"]):
        raise ChargeTransport3DV6EvidenceError("physical snapshot digest changed")
    _validate_boundary(contract, output["boundary_audit"])
    if output["boundary_type_inventory"] != [
        "OhmicContact",
        "OhmicContact",
        "InterfaceNone",
    ]:
        raise ChargeTransport3DV6EvidenceError("preflight boundary types changed")


def validate_preflight(benchmark_path: Path, run_dir: Path) -> dict[str, Any]:
    contract = load_json(benchmark_path)
    _validate_contract(contract)
    output = load_json(run_dir / "preflight.json")
    _validate_preflight_output(contract, output, v5._sha256(benchmark_path))
    stdout = run_dir / "logs" / "preflight.stdout.log"
    stderr = run_dir / "logs" / "preflight.stderr.log"
    if stdout.read_bytes():
        raise ChargeTransport3DV6EvidenceError("preflight stdout changed")
    stderr_text = stderr.read_text(encoding="utf-8")
    exit_code, elapsed, _ = v5._parse_time_log(stderr_text)
    if (
        exit_code != 0
        or elapsed > contract["execution"]["preflight_timeout_s"]
        or "stage=double64-system-preflight complete" not in stderr_text
        or "stage=equilibrium-3d start" in stderr_text
    ):
        raise ChargeTransport3DV6EvidenceError("preflight execution changed")
    return output


def _validate_result(
    contract: dict[str, Any], result_path: Path, benchmark_sha256: str
) -> dict[str, Any]:
    original = load_json(result_path)
    v5._validate_schema(original, RESULT_SCHEMA)
    if original["benchmark_sha256"] != benchmark_sha256:
        raise ChargeTransport3DV6EvidenceError("v6 result benchmark changed")
    normalized = copy.deepcopy(original)
    normalized["schema_version"] = "charge-transport-direct3d-tracer-result/v5"
    normalized["value_type"] = "Float64"
    normalized.pop("precision_policy")
    with tempfile.TemporaryDirectory(
        prefix="physics-visualisations-v6-evidence-"
    ) as tmp:
        path = Path(tmp) / "v5-shape.json"
        path.write_bytes(json_bytes(normalized))
        try:
            v5e1._corrected_validate_result(contract, path, benchmark_sha256)
        except (
            v5.ChargeTransport3DV5EvidenceError,
            v5e1.ChargeTransport3DV5EvidenceV1Error,
        ) as error:
            raise ChargeTransport3DV6EvidenceError(str(error)) from error
    return original


def _measure(contract: dict[str, Any], result: dict[str, Any]) -> dict[str, float]:
    original = v5._devsim_2d_metrics
    v5._devsim_2d_metrics = v5e1._corrected_devsim_2d_metrics
    try:
        return v5._measure(contract, result)
    finally:
        v5._devsim_2d_metrics = original


def _gates(contract: dict[str, Any], result: dict[str, Any]) -> list[dict[str, Any]]:
    measured = _measure(contract, result)
    if set(measured) != set(contract["gates"]):
        raise ChargeTransport3DV6EvidenceError("gate inventory changed")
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


def _validate_system_checkpoint(
    contract: dict[str, Any], checkpoint: dict[str, Any], benchmark_sha256: str
) -> None:
    if (
        checkpoint.get("schema_version") != "charge-transport-direct3d-checkpoint/v6"
        or checkpoint.get("stage") != "system-built"
        or checkpoint.get("benchmark_sha256") != benchmark_sha256
        or checkpoint.get("base_benchmark_sha256")
        != contract["base_benchmark"]["sha256"]
        or checkpoint.get("value_type") != "Double64"
        or checkpoint.get("custom_connectivity")
        or not checkpoint.get("equation_system_created")
        or checkpoint.get("pde_solve_started")
    ):
        raise ChargeTransport3DV6EvidenceError("system checkpoint changed")
    _validate_boundary(contract, checkpoint["boundary_audit"])


def seal_screen(
    benchmark_path: Path, run_dir: Path, preflight_dir: Path
) -> dict[str, Any]:
    contract = load_json(benchmark_path)
    _validate_contract(contract)
    validate_preflight(benchmark_path, preflight_dir)
    run_dir = run_dir.resolve()
    if (run_dir / "report.json").exists() or (run_dir / "SHA256SUMS").exists():
        raise ChargeTransport3DV6EvidenceError("v6 screen already sealed")
    stdout = run_dir / "logs" / "solver.stdout.log"
    stderr = run_dir / "logs" / "solver.stderr.log"
    stderr_text = stderr.read_text(encoding="utf-8")
    exit_code, elapsed, rss_kib = v5._parse_time_log(stderr_text)
    copies = {
        "benchmark.json": benchmark_path,
        "source/v6_support.jl": _verify(
            contract["integration_mechanics"]["v6_support"]
        ),
        "source/run_tracer_v6.jl": _verify(contract["integration_mechanics"]["runner"]),
        "preflight.json": preflight_dir / "preflight.json",
        "environment/Project.toml": v5._safe_path(
            ROOT, contract["environment"]["project_path"]
        ),
        "environment/Manifest.toml": v5._safe_path(
            ROOT, contract["environment"]["manifest_path"]
        ),
    }
    for relative, source in copies.items():
        v5._copy_fresh(source, run_dir / relative)

    result_path = run_dir / "raw" / "result.json"
    result = None
    result_valid = False
    if exit_code == 0 and result_path.is_file():
        benchmark_sha256 = v5._sha256(benchmark_path)
        result = _validate_result(contract, result_path, benchmark_sha256)
        _validate_system_checkpoint(
            contract,
            load_json(run_dir / "raw" / "checkpoint-system-built.json"),
            benchmark_sha256,
        )
        equilibrium = load_json(run_dir / "raw" / "checkpoint-equilibrium.json")
        result_valid = bool(
            equilibrium.get("schema_version")
            == "charge-transport-direct3d-state-checkpoint/v6"
            and equilibrium.get("benchmark_sha256") == benchmark_sha256
            and equilibrium.get("state") == result["states"][0]
            and not equilibrium.get("biased_state_solved")
            and (run_dir / "raw" / "checkpoint-forward-0p1V.json").read_bytes()
            == result_path.read_bytes()
        )
    completed = re.findall(r"^stage=([^\s]+) complete$", stderr_text, re.M)
    started = re.findall(r"^stage=([^\s]+) start$", stderr_text, re.M)
    if (
        exit_code == 0
        and elapsed <= contract["execution"]["process_timeout_s"]
        and result is not None
        and result_valid
        and "forward-0p1V-3d" in completed
    ):
        gates = _gates(contract, result)
        accepted = all(gate["status"] == "passed" for gate in gates)
        status = (
            "accepted-bounded-biased-tracer"
            if accepted
            else "rejected-scientific-gates"
        )
        decision = (
            "eligible-for-refinement-successor-not-production-direct3d"
            if accepted
            else "not-eligible-scientific-gates"
        )
        result_evidence = v5._path_hash(result_path, run_dir)
    else:
        terminal = (
            "not-evaluated-timeout"
            if exit_code == 124
            else "not-evaluated-process-error"
        )
        status = "rejected-timeout" if exit_code == 124 else "rejected-process-error"
        decision = (
            "not-eligible-timeout" if exit_code == 124 else "not-eligible-process-error"
        )
        gates = [
            {
                "name": name,
                "status": terminal,
                "measured": None,
                "threshold": policy["threshold"],
                "comparison": "not-evaluated",
            }
            for name, policy in contract["gates"].items()
        ]
        result_evidence = None
    report = {
        "$schema": "https://physics-visualisations.local/schemas/report-charge-transport-3d-tracer-v6.schema.json",
        "schema_version": "charge-transport-direct3d-tracer-report/v6",
        "status": status,
        "decision": decision,
        "claim_level": contract["claim_level"],
        "benchmark": v5._path_hash(run_dir / "benchmark.json", run_dir),
        "predecessor": contract["predecessor_v5"],
        "support": v5._path_hash(
            run_dir / "source" / "v6_support.jl", run_dir, include_length=True
        ),
        "runner": v5._path_hash(
            run_dir / "source" / "run_tracer_v6.jl", run_dir, include_length=True
        ),
        "preflight": v5._path_hash(run_dir / "preflight.json", run_dir),
        "environment": {
            "project": v5._path_hash(run_dir / "environment" / "Project.toml", run_dir),
            "manifest": v5._path_hash(
                run_dir / "environment" / "Manifest.toml", run_dir
            ),
            "julia": contract["environment"]["julia_version"],
            "packages": contract["environment"]["packages"],
        },
        "oracles": contract["oracles"],
        "execution": {
            "exit_code": exit_code,
            "elapsed_wall_s": elapsed,
            "maximum_resident_set_kib": rss_kib,
            "process_cap_s": contract["execution"]["process_timeout_s"],
            "address_space_cap_bytes": contract["execution"]["address_space_cap_bytes"],
            "julia_threads": 1,
            "compilation_policy": "normal",
            "network_used": False,
            "stdout_path": "logs/solver.stdout.log",
            "stdout_sha256": v5._sha256(stdout),
            "stderr_path": "logs/solver.stderr.log",
            "stderr_sha256": v5._sha256(stderr),
        },
        "progress": {
            "started_markers": started,
            "completed_markers": completed,
            "result_valid": result_valid,
        },
        "result": result_evidence,
        "gates": gates,
        "limitations": contract["limitations"],
    }
    v5._validate_schema(report, REPORT_SCHEMA)
    v5._write_fresh(run_dir / "report.json", report)
    v5._write_checksum_manifest(run_dir)
    return validate_screen(benchmark_path, run_dir / "report.json")


def validate_screen(benchmark_path: Path, report_path: Path) -> dict[str, Any]:
    contract = load_json(benchmark_path)
    _validate_contract(contract)
    report = load_json(report_path)
    v5._validate_schema(report, REPORT_SCHEMA)
    run_dir = report_path.parent.resolve()
    benchmark_sha256 = v5._sha256(benchmark_path)
    if report["benchmark"]["sha256"] != benchmark_sha256:
        raise ChargeTransport3DV6EvidenceError("report benchmark changed")
    for name in ("benchmark", "support", "runner", "preflight"):
        evidence = report[name]
        path = v5._safe_path(run_dir, evidence["path"])
        if not path.is_file() or v5._sha256(path) != evidence["sha256"]:
            raise ChargeTransport3DV6EvidenceError(f"run {name} changed")
    expected_bound_files = {
        "support": contract["integration_mechanics"]["v6_support"],
        "runner": contract["integration_mechanics"]["runner"],
    }
    for name, expected in expected_bound_files.items():
        evidence = report[name]
        if (
            evidence["sha256"] != expected["sha256"]
            or evidence["byte_length"] != expected["byte_length"]
        ):
            raise ChargeTransport3DV6EvidenceError(f"bound {name} changed")
    _validate_preflight_output(
        contract,
        load_json(v5._safe_path(run_dir, report["preflight"]["path"])),
        benchmark_sha256,
    )
    if report["predecessor"] != contract["predecessor_v5"]:
        raise ChargeTransport3DV6EvidenceError("predecessor claim changed")
    if (
        report["claim_level"] != contract["claim_level"]
        or report["oracles"] != contract["oracles"]
        or report["limitations"] != contract["limitations"]
    ):
        raise ChargeTransport3DV6EvidenceError("bounded claim changed")
    expected_environment = {
        "project": report["environment"]["project"],
        "manifest": report["environment"]["manifest"],
        "julia": contract["environment"]["julia_version"],
        "packages": contract["environment"]["packages"],
    }
    if report["environment"] != expected_environment:
        raise ChargeTransport3DV6EvidenceError("environment claim changed")
    for name, contract_key in (
        ("project", "project_sha256"),
        ("manifest", "manifest_sha256"),
    ):
        evidence = report["environment"][name]
        path = v5._safe_path(run_dir, evidence["path"])
        if (
            not path.is_file()
            or v5._sha256(path) != contract["environment"][contract_key]
        ):
            raise ChargeTransport3DV6EvidenceError(f"environment {name} changed")
    execution = report["execution"]
    stderr = v5._safe_path(run_dir, execution["stderr_path"])
    stdout = v5._safe_path(run_dir, execution["stdout_path"])
    parsed_exit, parsed_elapsed, parsed_rss = v5._parse_time_log(
        stderr.read_text(encoding="utf-8")
    )
    if (
        v5._sha256(stderr) != execution["stderr_sha256"]
        or v5._sha256(stdout) != execution["stdout_sha256"]
        or (parsed_exit, parsed_elapsed, parsed_rss)
        != (
            execution["exit_code"],
            execution["elapsed_wall_s"],
            execution["maximum_resident_set_kib"],
        )
        or execution["process_cap_s"] != contract["execution"]["process_timeout_s"]
        or execution["address_space_cap_bytes"]
        != contract["execution"]["address_space_cap_bytes"]
        or execution["julia_threads"] != contract["execution"]["julia_threads"]
        or execution["compilation_policy"]
        != contract["execution"]["julia_compile_policy"]
        or execution["network_used"]
    ):
        raise ChargeTransport3DV6EvidenceError("execution claim changed")
    stderr_text = stderr.read_text(encoding="utf-8")
    started = re.findall(r"^stage=([^\s]+) start$", stderr_text, re.M)
    completed = re.findall(r"^stage=([^\s]+) complete$", stderr_text, re.M)
    if (
        report["progress"]["started_markers"] != started
        or report["progress"]["completed_markers"] != completed
    ):
        raise ChargeTransport3DV6EvidenceError("progress evidence changed")
    gate_map = {gate["name"]: gate for gate in report["gates"]}
    if len(gate_map) != len(report["gates"]) or set(gate_map) != set(contract["gates"]):
        raise ChargeTransport3DV6EvidenceError("gate inventory changed")
    if report["status"] in {
        "accepted-bounded-biased-tracer",
        "rejected-scientific-gates",
    }:
        result_path = v5._safe_path(run_dir, report["result"]["path"])
        if v5._sha256(result_path) != report["result"]["sha256"]:
            raise ChargeTransport3DV6EvidenceError("result hash changed")
        result = _validate_result(contract, result_path, report["benchmark"]["sha256"])
        _validate_system_checkpoint(
            contract,
            load_json(run_dir / "raw" / "checkpoint-system-built.json"),
            benchmark_sha256,
        )
        equilibrium = load_json(run_dir / "raw" / "checkpoint-equilibrium.json")
        result_valid = bool(
            equilibrium.get("schema_version")
            == "charge-transport-direct3d-state-checkpoint/v6"
            and equilibrium.get("benchmark_sha256") == benchmark_sha256
            and equilibrium.get("state") == result["states"][0]
            and not equilibrium.get("biased_state_solved")
            and (run_dir / "raw" / "checkpoint-forward-0p1V.json").read_bytes()
            == result_path.read_bytes()
        )
        if (
            execution["exit_code"] != 0
            or execution["elapsed_wall_s"] > execution["process_cap_s"]
            or not result_valid
            or not report["progress"]["result_valid"]
            or "forward-0p1V-3d" not in completed
        ):
            raise ChargeTransport3DV6EvidenceError("completed evidence changed")
        expected = _gates(contract, result)
        if report["gates"] != expected:
            raise ChargeTransport3DV6EvidenceError("scientific gates changed")
        accepted = all(gate["status"] == "passed" for gate in expected)
        if accepted != (report["status"] == "accepted-bounded-biased-tracer"):
            raise ChargeTransport3DV6EvidenceError("scientific disposition changed")
        expected_decision = (
            "eligible-for-refinement-successor-not-production-direct3d"
            if accepted
            else "not-eligible-scientific-gates"
        )
        if report["decision"] != expected_decision:
            raise ChargeTransport3DV6EvidenceError("scientific decision changed")
    else:
        expected = (
            "not-evaluated-timeout"
            if report["status"] == "rejected-timeout"
            else "not-evaluated-process-error"
        )
        if report["result"] is not None or {
            gate["status"] for gate in report["gates"]
        } != {expected}:
            raise ChargeTransport3DV6EvidenceError("terminal failure gates changed")
        expected_exit = 124 if report["status"] == "rejected-timeout" else None
        if (
            report["progress"]["result_valid"]
            or (expected_exit is not None and execution["exit_code"] != expected_exit)
            or (expected_exit is None and execution["exit_code"] in {0, 124})
        ):
            raise ChargeTransport3DV6EvidenceError("terminal execution changed")
    v5._validate_checksums(run_dir)
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    contract = commands.add_parser("contract")
    contract.add_argument("--benchmark", type=Path, default=DEFAULT_BENCHMARK)
    preflight = commands.add_parser("preflight")
    preflight.add_argument("--benchmark", type=Path, default=DEFAULT_BENCHMARK)
    preflight.add_argument("--run-dir", type=Path, default=DEFAULT_PREFLIGHT_DIR)
    seal = commands.add_parser("seal-screen")
    seal.add_argument("--benchmark", type=Path, default=DEFAULT_BENCHMARK)
    seal.add_argument("--run-dir", type=Path, default=DEFAULT_RUN_DIR)
    seal.add_argument("--preflight-dir", type=Path, default=DEFAULT_PREFLIGHT_DIR)
    screen = commands.add_parser("screen")
    screen.add_argument("--benchmark", type=Path, default=DEFAULT_BENCHMARK)
    screen.add_argument("--report", type=Path, default=DEFAULT_REPORT)
    args = parser.parse_args()
    try:
        if args.command == "contract":
            value = load_json(args.benchmark)
            _validate_contract(value)
            print(f"validated {value['id']} contract")
        elif args.command == "preflight":
            value = validate_preflight(args.benchmark, args.run_dir)
            print(f"validated {value['status']}")
        elif args.command == "seal-screen":
            value = seal_screen(args.benchmark, args.run_dir, args.preflight_dir)
            print(f"sealed {value['status']}: {value['decision']}")
        else:
            value = validate_screen(args.benchmark, args.report)
            print(f"validated {value['status']}: {value['decision']}")
    except (
        ChargeTransport3DV6EvidenceError,
        v5.ChargeTransport3DV5EvidenceError,
        v5e1.ChargeTransport3DV5EvidenceV1Error,
    ) as error:
        parser.exit(1, f"ChargeTransport v6 evidence invalid: {error}\n")


if __name__ == "__main__":
    main()
