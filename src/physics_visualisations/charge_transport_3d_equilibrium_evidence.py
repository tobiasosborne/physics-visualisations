"""Read-only validation of ChargeTransport direct-3D v3 adapter evidence."""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator

from .io import load_json, sha256_bytes

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_BENCHMARK = (
    ROOT / "benchmarks" / "pn-junction-charge-transport-3d-equilibrium-v3.json"
)
DEFAULT_REPORT = (
    ROOT
    / "runs"
    / "2026-07-16-charge-transport-3d-equilibrium-v3-screen"
    / "report.json"
)
BENCHMARK_SCHEMA = (
    ROOT / "schemas" / "benchmark-charge-transport-3d-equilibrium-v3.schema.json"
)
REPORT_SCHEMA = (
    ROOT / "schemas" / "report-charge-transport-3d-equilibrium-v3.schema.json"
)


class ChargeTransport3DEquilibriumEvidenceError(RuntimeError):
    """Raised when retained v3 adapter evidence violates its frozen contract."""


def _sha256(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def _root_path(relative: str) -> Path:
    path = (ROOT / relative).resolve()
    if not path.is_relative_to(ROOT):
        raise ChargeTransport3DEquilibriumEvidenceError(
            f"path escapes repository: {relative}"
        )
    return path


def _run_path(run_root: Path, relative: str) -> Path:
    path = (run_root / relative).resolve()
    if not path.is_relative_to(run_root):
        raise ChargeTransport3DEquilibriumEvidenceError(
            f"path escapes run bundle: {relative}"
        )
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
        raise ChargeTransport3DEquilibriumEvidenceError(
            f"schema violation at {location}: {error.message}"
        )


def _verify_root_hash(relative: str, expected: str) -> Path:
    path = _root_path(relative)
    if not path.is_file() or _sha256(path) != expected:
        raise ChargeTransport3DEquilibriumEvidenceError(
            f"repository hash mismatch: {relative}"
        )
    return path


def _verify_run_hash(run_root: Path, evidence: dict[str, Any]) -> Path:
    path = _run_path(run_root, evidence["path"])
    if not path.is_file() or _sha256(path) != evidence["sha256"]:
        raise ChargeTransport3DEquilibriumEvidenceError(
            f"run hash mismatch: {evidence['path']}"
        )
    return path


def _validate_contract(contract: dict[str, Any]) -> None:
    _verify_root_hash(
        contract["base_benchmark"]["path"],
        contract["base_benchmark"]["sha256"],
    )
    predecessor = contract["predecessor_v2"]
    predecessor_report = _verify_root_hash(
        predecessor["report_path"], predecessor["report_sha256"]
    )
    _verify_root_hash(predecessor["checksums_path"], predecessor["checksums_sha256"])
    if load_json(predecessor_report)["status"] != predecessor["required_status"]:
        raise ChargeTransport3DEquilibriumEvidenceError(
            "predecessor v2 terminal status changed"
        )
    environment = contract["environment"]
    _verify_root_hash(environment["project_path"], environment["project_sha256"])
    _verify_root_hash(environment["manifest_path"], environment["manifest_sha256"])
    runner = contract["integration_mechanics"]["runner"]
    path = _verify_root_hash(runner["path"], runner["sha256"])
    if path.stat().st_size != runner["byte_length"]:
        raise ChargeTransport3DEquilibriumEvidenceError("runner byte length changed")


def _validate_checkpoint(
    contract: dict[str, Any], checkpoint: dict[str, Any], benchmark_sha256: str
) -> None:
    if (
        checkpoint["schema_version"] != "charge-transport-direct3d-checkpoint/v3"
        or checkpoint["stage"] != "system-built"
        or checkpoint["benchmark_sha256"] != benchmark_sha256
        or checkpoint["base_benchmark_sha256"] != contract["base_benchmark"]["sha256"]
        or checkpoint["mesh_owner"] != contract["mesh"]["owner"]
        or checkpoint["custom_connectivity"]
        or not checkpoint["equation_system_created"]
        or checkpoint["pde_solve_started"]
    ):
        raise ChargeTransport3DEquilibriumEvidenceError(
            "system checkpoint claim changed"
        )
    audit = checkpoint["boundary_audit"]
    mesh = contract["mesh"]
    if (
        not audit["passed"]
        or audit["node_count"] != mesh["expected_node_count"]
        or audit["cell_count"] != mesh["expected_cell_count"]
        or audit["sidewall_region"] != 0
        or audit["sidewall_face_count"] != mesh["expected_sidewall_face_count"]
        or audit["unexpected_positive_boundary_regions"]
    ):
        raise ChargeTransport3DEquilibriumEvidenceError("boundary audit changed")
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
            raise ChargeTransport3DEquilibriumEvidenceError(
                f"{name} boundary audit changed"
            )


def _validate_terminal_evidence(
    contract: dict[str, Any],
    report: dict[str, Any],
    run_root: Path,
    benchmark_sha256: str,
) -> None:
    execution = report["execution"]
    if (
        execution["process_cap_s"] != contract["execution"]["process_timeout_s"]
        or execution["elapsed_wall_s"] > execution["process_cap_s"]
        or execution["exit_code"] != 1
        or execution["signal"] is not None
        or execution["julia_threads"] != contract["execution"]["julia_threads"]
        or execution["compilation_policy"]
        != contract["execution"]["julia_compile_policy"]
        or execution["network_used"]
    ):
        raise ChargeTransport3DEquilibriumEvidenceError("execution evidence changed")
    stdout = _run_path(run_root, execution["stdout_path"])
    stderr = _run_path(run_root, execution["stderr_path"])
    if _sha256(stdout) != execution["stdout_sha256"] or stdout.read_bytes():
        raise ChargeTransport3DEquilibriumEvidenceError("stdout evidence changed")
    if _sha256(stderr) != execution["stderr_sha256"]:
        raise ChargeTransport3DEquilibriumEvidenceError("stderr hash changed")
    stderr_text = stderr.read_text(encoding="utf-8")
    required_stderr = (
        "stage=build-system-3d complete",
        "stage=equilibrium-3d start",
        "BoundsError: attempt to access 2-element",
        "ct_system.jl:1698",
        "ct_system.jl:1828",
        "Exit status: 1",
    )
    if any(marker not in stderr_text for marker in required_stderr):
        raise ChargeTransport3DEquilibriumEvidenceError(
            "stderr failure evidence incomplete"
        )
    progress = report["progress"]
    checkpoint_path = _run_path(run_root, progress["system_checkpoint_path"])
    if _sha256(checkpoint_path) != progress["system_checkpoint_sha256"]:
        raise ChargeTransport3DEquilibriumEvidenceError("checkpoint hash changed")
    _validate_checkpoint(contract, load_json(checkpoint_path), benchmark_sha256)
    if (
        _run_path(run_root, "checkpoint-equilibrium.json").exists()
        or _run_path(run_root, "result.json").exists()
    ):
        raise ChargeTransport3DEquilibriumEvidenceError(
            "an unadmitted equilibrium result appeared"
        )


def _validate_gates(contract: dict[str, Any], report: dict[str, Any]) -> None:
    statuses = {gate["name"]: gate["status"] for gate in report["gates"]}
    if len(statuses) != len(report["gates"]) or set(statuses) != set(contract["gates"]):
        raise ChargeTransport3DEquilibriumEvidenceError("gate inventory changed")
    expected = {
        "system_checkpoint_written": "passed-pre-solve",
        "boundary_audit_passed": "passed-pre-solve",
        "process_elapsed_s_max": "passed-execution",
        "finite_active_unknown_count": "not-evaluated-adapter-contract",
        "total_active_unknown_count": "not-evaluated-adapter-contract",
        "finite_potential_extrema": "not-evaluated-adapter-contract",
        "vacancy_energy_calculation": "passed-static-policy",
        "biased_state_solved": "passed-scope-exclusion",
        "current_evaluated": "passed-scope-exclusion",
        "residual_recomputed": "passed-scope-exclusion",
    }
    if statuses != expected:
        raise ChargeTransport3DEquilibriumEvidenceError("gate status changed")


def _validate_adapter_review(report: dict[str, Any], run_root: Path) -> None:
    review = report["adapter_review"]
    proposed = review["proposed_hash_distinct_mapping"]
    if proposed["implemented"] or proposed["run"]:
        raise ChargeTransport3DEquilibriumEvidenceError(
            "proposal was relabelled as implemented"
        )
    source = review["source_evidence"]
    source_path = _run_path(run_root, source["path"])
    if not source_path.is_file() or _sha256(source_path) != source["sha256"]:
        raise ChargeTransport3DEquilibriumEvidenceError(
            "adapter-review source evidence changed"
        )
    text = source_path.read_text(encoding="utf-8")
    for name in (
        "charge_transport_system_sha256",
        "charge_transport_physics_sha256",
        "official_unstructured_3d_example_sha256",
        "official_unstructured_2d_example_sha256",
        "official_tensor_3d_example_sha256",
    ):
        if source[name] not in text:
            raise ChargeTransport3DEquilibriumEvidenceError(
                f"adapter-review hash absent from excerpt: {name}"
            )


def _validate_checksums(run_root: Path) -> None:
    checksum_path = run_root / "SHA256SUMS"
    if not checksum_path.is_file():
        raise ChargeTransport3DEquilibriumEvidenceError("SHA256SUMS missing")
    recorded: set[str] = set()
    for line in checksum_path.read_text(encoding="utf-8").splitlines():
        expected, relative = line.split("  ", 1)
        if relative in recorded:
            raise ChargeTransport3DEquilibriumEvidenceError(
                f"duplicate checksum path: {relative}"
            )
        recorded.add(relative)
        path = _run_path(run_root, relative)
        if not path.is_file() or _sha256(path) != expected:
            raise ChargeTransport3DEquilibriumEvidenceError(
                f"checksum mismatch: {relative}"
            )
    actual = {
        str(path.relative_to(run_root))
        for path in run_root.rglob("*")
        if path.is_file() and path.name != "SHA256SUMS"
    }
    if recorded != actual:
        raise ChargeTransport3DEquilibriumEvidenceError(
            "SHA256SUMS inventory does not match run bundle"
        )


def validate(benchmark_path: Path, report_path: Path) -> dict[str, Any]:
    contract = load_json(benchmark_path)
    _validate_schema(contract, BENCHMARK_SCHEMA)
    _validate_contract(contract)
    report = load_json(report_path)
    _validate_schema(report, REPORT_SCHEMA)
    run_root = report_path.parent.resolve()
    if report["benchmark"]["sha256"] != _sha256(benchmark_path):
        raise ChargeTransport3DEquilibriumEvidenceError("report benchmark hash changed")
    benchmark_copy = _verify_run_hash(run_root, report["benchmark"])
    if benchmark_copy.read_bytes() != benchmark_path.read_bytes():
        raise ChargeTransport3DEquilibriumEvidenceError(
            "run benchmark differs from canonical benchmark"
        )
    runner = contract["integration_mechanics"]["runner"]
    if (
        report["runner"]["sha256"] != runner["sha256"]
        or report["runner"]["byte_length"] != runner["byte_length"]
    ):
        raise ChargeTransport3DEquilibriumEvidenceError(
            "report runner contract changed"
        )
    runner_copy = _verify_run_hash(run_root, report["runner"])
    if runner_copy.stat().st_size != report["runner"]["byte_length"]:
        raise ChargeTransport3DEquilibriumEvidenceError(
            "run runner byte length changed"
        )
    for name in ("project", "manifest"):
        _verify_run_hash(run_root, report["environment"][name])
    environment = contract["environment"]
    if (
        report["environment"]["project"]["sha256"] != environment["project_sha256"]
        or report["environment"]["manifest"]["sha256"] != environment["manifest_sha256"]
        or report["environment"]["julia"] != environment["julia_version"]
        or report["environment"]["packages"] != environment["packages"]
    ):
        raise ChargeTransport3DEquilibriumEvidenceError(
            "report environment contract changed"
        )
    failure_excerpt = _verify_run_hash(run_root, report["failure"]["source_excerpt"])
    if report["failure"]["upstream_source_sha256"] not in failure_excerpt.read_text(
        encoding="utf-8"
    ):
        raise ChargeTransport3DEquilibriumEvidenceError(
            "failure upstream hash absent from excerpt"
        )
    _validate_terminal_evidence(
        contract, report, run_root, report["benchmark"]["sha256"]
    )
    _validate_gates(contract, report)
    _validate_adapter_review(report, run_root)
    _validate_checksums(run_root)
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--benchmark", type=Path, default=DEFAULT_BENCHMARK)
    parser.add_argument("--report", type=Path, default=DEFAULT_REPORT)
    args = parser.parse_args()
    try:
        report = validate(args.benchmark, args.report)
    except ChargeTransport3DEquilibriumEvidenceError as error:
        parser.exit(1, f"ChargeTransport v3 evidence invalid: {error}\n")
    print(f"validated {report['status']}: {report['decision']}")


if __name__ == "__main__":
    main()
