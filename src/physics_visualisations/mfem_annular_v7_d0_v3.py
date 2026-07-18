"""Bounded producer-side MFEM annular-loop H-recovery audit."""

from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import subprocess
from pathlib import Path, PurePosixPath
from typing import Any

from jsonschema import Draft202012Validator
from jsonschema.exceptions import ValidationError

from .io import load_json, sha256_bytes, sha256_json, write_json

ROOT = Path(__file__).resolve().parents[2]
CONTRACT_PATH = ROOT / "benchmarks" / "mfem-annular-loop-v7-d0-v3-producer-audit.json"
CONTRACT_SCHEMA_PATH = (
    ROOT / "schemas" / "mfem-annular-v7-d0-v3-producer-audit.schema.json"
)
NATIVE_SCHEMA_PATH = (
    ROOT / "schemas" / "mfem-annular-v7-d0-v3-producer-native.schema.json"
)
REPORT_SCHEMA_PATH = (
    ROOT / "schemas" / "mfem-annular-v7-d0-v3-producer-report.schema.json"
)
VALIDATION_SCHEMA_PATH = (
    ROOT / "schemas" / "mfem-annular-v7-d0-v3-producer-validation.schema.json"
)
CONTAINER_REPOSITORY_ROOT = PurePosixPath("/repo")
CONTAINER_OUTPUT_ROOT = PurePosixPath("/work/output")


class ProducerAuditError(ValueError):
    """The producer-side audit contract, execution, or evidence is invalid."""


def _sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def _schema_validate(value: dict[str, Any], schema: Path, label: str) -> None:
    try:
        Draft202012Validator(load_json(schema)).validate(value)
    except ValidationError as error:
        location = "/".join(str(part) for part in error.absolute_path)
        raise ProducerAuditError(
            f"{label} schema violation at {location or '<root>'}: {error.message}"
        ) from error


def _resolve_reference(reference: dict[str, Any], label: str) -> Path:
    relative = Path(reference["path"])
    if relative.is_absolute() or ".." in relative.parts:
        raise ProducerAuditError(f"{label} path is not repository-relative")
    path = (ROOT / relative).resolve()
    try:
        path.relative_to(ROOT.resolve())
    except ValueError as error:
        raise ProducerAuditError(f"{label} path escapes the repository") from error
    if not path.is_file():
        raise ProducerAuditError(f"{label} is missing: {path}")
    if path.stat().st_size != reference["byte_length"]:
        raise ProducerAuditError(f"{label} byte length changed")
    if _sha256_file(path) != reference["sha256"]:
        raise ProducerAuditError(f"{label} SHA-256 changed")
    return path


def load_contract(path: Path = CONTRACT_PATH) -> dict[str, Any]:
    """Load and independently reopen every frozen producer-audit input."""
    contract = load_json(path)
    _schema_validate(contract, CONTRACT_SCHEMA_PATH, "producer-audit contract")
    for field, label in (
        ("v6_benchmark", "v6 benchmark"),
        ("serial_r1_report", "serial r1 report"),
        ("parallel_r2_manifest", "parallel r2 manifest"),
    ):
        _resolve_reference(contract["prior_evidence"][field], label)
    for artifact in contract["artifacts"]:
        _resolve_reference(artifact["input_msh"], f"{artifact['id']} input")
    execution = contract["execution"]
    for field, label in (
        ("frozen_adapter", "frozen adapter"),
        ("audit_source", "audit source"),
        ("audit_accessors_patch", "audit accessors patch"),
        ("dockerfile", "audit Dockerfile"),
        ("electromagnetics_header", "pinned MFEM header"),
        ("runner", "producer-audit runner"),
    ):
        _resolve_reference(execution[field], label)
    source = _resolve_reference(execution["audit_source"], "audit source").read_text(
        encoding="utf-8"
    )
    required_fragments = (
        "TeslaSolver::Solve();",
        "GetMagneticFieldMassForm()",
        "GetMagneticFluxToFieldForm()",
        "GetMagneticFieldDual()",
        "mixed.Mult(b, recomputed_bd)",
        "true_mass, h_true, rhs_true, 1",
        r"serialization_before_measurement\":false",
        r"additional_h_recovery_solve\":false",
    )
    if any(fragment not in source for fragment in required_fragments):
        raise ProducerAuditError("audit source no longer contains the frozen seam")
    if "HyprePCG" in source or r"coefficient_reordering\":true" in source:
        raise ProducerAuditError("audit source introduced an additional solve/reorder")
    artifacts = contract["artifacts"]
    if [artifact["id"] for artifact in artifacts] != ["fine", "air-large"]:
        raise ProducerAuditError("producer-audit artifact order changed")
    if artifacts[0]["input_msh"]["sha256"] != artifacts[1]["input_msh"]["sha256"]:
        raise ProducerAuditError("fine and air-large inputs are not byte-identical")
    if contract["acceptance"]["stored_h_relative_residual"] != 1e-10:
        raise ProducerAuditError("stored-H residual threshold changed")
    return contract


def preflight(path: Path = CONTRACT_PATH) -> dict[str, Any]:
    contract = load_contract(path)
    for schema in (
        CONTRACT_SCHEMA_PATH,
        NATIVE_SCHEMA_PATH,
        REPORT_SCHEMA_PATH,
        VALIDATION_SCHEMA_PATH,
    ):
        Draft202012Validator.check_schema(load_json(schema))
    return {
        "status": "ready-to-run-bounded-producer-audit",
        "benchmark_id": contract["id"],
        "benchmark_semantic_sha256": sha256_json(contract),
        "artifact_ids": ["fine", "air-large"],
        "inputs_byte_identical": True,
        "residual_threshold": 1e-10,
        "producer_solve_run": False,
        "d1_run": False,
    }


def _recomputed_relative(residual: dict[str, Any]) -> float:
    return residual["residual_norm"] / max(
        residual["rhs_norm"], float.fromhex("0x0.0000000000001p-1022")
    )


def validate_native(value: dict[str, Any]) -> None:
    _schema_validate(value, NATIVE_SCHEMA_PATH, "producer native output")
    for field in (
        "stored_tesla_dual_residual",
        "mixed_recomputed_dual_residual",
    ):
        residual = value[field]
        if not math.isclose(
            residual["relative_residual"],
            _recomputed_relative(residual),
            rel_tol=5e-15,
            abs_tol=0.0,
        ):
            raise ProducerAuditError(f"{field} relative residual is not recomputed")
    dual = value["stored_vs_recomputed_dual"]
    expected = dual["difference_local_l2"] / max(
        dual["stored_dual_local_l2"],
        float.fromhex("0x0.0000000000001p-1022"),
    )
    if not math.isclose(
        dual["relative_difference"], expected, rel_tol=5e-15, abs_tol=0.0
    ):
        raise ProducerAuditError("stored/recomputed dual delta is not recomputed")
    spaces = value["spaces"]
    for prefix in ("h", "b"):
        if (
            len(
                {
                    spaces[f"{prefix}_vsize"],
                    spaces[f"{prefix}_true_vsize"],
                    spaces[f"{prefix}_global_true_vsize"],
                }
            )
            != 1
        ):
            raise ProducerAuditError(f"one-rank {prefix.upper()} sizes differ")


def _container_repo_path(path: Path) -> str:
    relative = path.resolve().relative_to(ROOT.resolve())
    return str(CONTAINER_REPOSITORY_ROOT / relative.as_posix())


def _write_log(
    path: Path, command: list[str], result: subprocess.CompletedProcess[str]
) -> None:
    path.write_text(
        "command: "
        + json.dumps(command)
        + f"\nreturncode: {result.returncode}\nstdout:\n{result.stdout}\n"
        + f"stderr:\n{result.stderr}\n",
        encoding="utf-8",
    )


def _inspect_image(tag: str) -> tuple[str, dict[str, Any], list[str]]:
    command = ["docker", "image", "inspect", tag]
    completed = subprocess.run(
        command, check=False, capture_output=True, text=True, timeout=30
    )
    if completed.returncode != 0:
        raise ProducerAuditError(f"could not inspect producer image {tag}")
    try:
        inspected = json.loads(completed.stdout)[0]
    except (json.JSONDecodeError, IndexError, KeyError) as error:
        raise ProducerAuditError("producer image inspection is malformed") from error
    return inspected["Id"], inspected, command


def _executable_sha256(image_id: str, executable: str) -> str:
    completed = subprocess.run(
        [
            "docker",
            "run",
            "--rm",
            "--network",
            "none",
            "--read-only",
            "--entrypoint",
            "sha256sum",
            image_id,
            executable,
        ],
        check=False,
        capture_output=True,
        text=True,
        timeout=30,
    )
    if completed.returncode != 0:
        raise ProducerAuditError("could not hash producer executable")
    digest = completed.stdout.split(maxsplit=1)[0]
    if len(digest) != 64:
        raise ProducerAuditError("producer executable hash is malformed")
    return digest


def _producer_command(
    contract: dict[str, Any], artifact: dict[str, Any], output: Path
) -> list[str]:
    execution = contract["execution"]
    input_path = _resolve_reference(artifact["input_msh"], f"{artifact['id']} input")
    return [
        "docker",
        "run",
        "--rm",
        "--network",
        "none",
        "--read-only",
        "--user",
        f"{os.getuid()}:{os.getgid()}",
        "--env",
        "HOME=/tmp",
        "--env",
        "OMP_NUM_THREADS=1",
        "--env",
        f"MFEM_PRODUCER_AUDIT_ARTIFACT_ID={artifact['id']}",
        "--env",
        "MFEM_PRODUCER_AUDIT_OUTPUT=/work/output/producer-audit.json",
        "--tmpfs",
        "/tmp:rw,nosuid,nodev,noexec,size=64m,mode=1777",
        "--mount",
        f"type=bind,src={ROOT},dst=/repo,readonly",
        "--mount",
        f"type=bind,src={output.resolve()},dst=/work/output",
        "--workdir",
        "/work/output",
        "--entrypoint",
        "mpirun",
        execution["image_id"],
        "-np",
        "1",
        execution["container_executable"],
        "--mesh",
        _container_repo_path(input_path),
        "--output-directory",
        str(CONTAINER_OUTPUT_ROOT),
        *contract["model"]["common_arguments"],
    ]


def _output_hashes(directory: Path) -> dict[str, str]:
    return {
        path.name: _sha256_file(path)
        for path in sorted(directory.iterdir())
        if path.is_file() and path.name != "solver.log"
    }


def _manifest_entries(bundle: Path) -> dict[str, str]:
    return {
        path.relative_to(bundle).as_posix(): _sha256_file(path)
        for path in sorted(bundle.rglob("*"))
        if path.is_file() and path.name != "SHA256SUMS"
    }


def _write_manifest(bundle: Path) -> None:
    entries = _manifest_entries(bundle)
    (bundle / "SHA256SUMS").write_text(
        "".join(f"{digest}  {name}\n" for name, digest in entries.items()),
        encoding="utf-8",
    )


def _verify_manifest(bundle: Path) -> None:
    manifest = bundle / "SHA256SUMS"
    if not manifest.is_file():
        raise ProducerAuditError("producer bundle SHA256SUMS is missing")
    listed: dict[str, str] = {}
    for line in manifest.read_text(encoding="utf-8").splitlines():
        digest, separator, name = line.partition("  ")
        if not separator or name.startswith("/") or ".." in Path(name).parts:
            raise ProducerAuditError("producer bundle SHA256SUMS is malformed")
        listed[name] = digest
    if listed != _manifest_entries(bundle):
        raise ProducerAuditError("producer bundle SHA256SUMS does not match files")


def _gates(
    contract: dict[str, Any], audits: list[dict[str, Any]]
) -> tuple[list[dict[str, Any]], float, float]:
    threshold = contract["acceptance"]["stored_h_relative_residual"]
    values = [
        audit["stored_tesla_dual_residual"]["relative_residual"] for audit in audits
    ]
    absolute_delta = abs(values[0] - values[1])
    relative_delta = absolute_delta / max(
        abs(values[0]), float.fromhex("0x0.0000000000001p-1022")
    )
    gates = [
        {
            "id": f"{audit['artifact_id']}:producer-stored-H-residual",
            "observed": audit["stored_tesla_dual_residual"]["relative_residual"],
            "threshold": threshold,
            "passed": audit["stored_tesla_dual_residual"]["relative_residual"]
            <= threshold,
        }
        for audit in audits
    ]
    repeat_threshold = contract["acceptance"]["byte_identical_repeat_relative_delta"]
    gates.append(
        {
            "id": "byte-identical-input-repeat",
            "observed": relative_delta,
            "threshold": repeat_threshold,
            "passed": relative_delta <= repeat_threshold,
        }
    )
    return gates, absolute_delta, relative_delta


def validate_report(
    report: dict[str, Any], contract: dict[str, Any] | None = None
) -> None:
    contract = load_contract() if contract is None else contract
    _schema_validate(report, REPORT_SCHEMA_PATH, "producer report")
    if report["benchmark"] != {
        "id": contract["id"],
        "semantic_sha256": sha256_json(contract),
    }:
        raise ProducerAuditError("producer report benchmark identity changed")
    if [item["artifact_id"] for item in report["runs"]] != [
        "fine",
        "air-large",
    ]:
        raise ProducerAuditError("producer report artifact order changed")
    audits = [item["audit"] for item in report["runs"]]
    for audit in audits:
        validate_native(audit)
    gates, absolute_delta, relative_delta = _gates(contract, audits)
    if report["gates"] != gates or report["comparison"] != {
        "inputs_byte_identical": True,
        "stored_residual_absolute_delta": absolute_delta,
        "stored_residual_relative_delta": relative_delta,
    }:
        raise ProducerAuditError("producer report gates are not recomputed")
    passed = all(gate["passed"] for gate in gates)
    if report["d1_permitted"] != passed or report["status"] != (
        "producer-audit-accepted" if passed else "producer-audit-rejected"
    ):
        raise ProducerAuditError("producer report status is inconsistent")


def _readme(report: dict[str, Any]) -> str:
    verdict = "passed" if report["d1_permitted"] else "failed"
    values = {
        run["artifact_id"]: run["audit"]["stored_tesla_dual_residual"][
            "relative_residual"
        ]
        for run in report["runs"]
    }
    return f"""# MFEM annular-loop v7 producer-side D0 audit

This bundle measures TeslaSolver's exact parallel true-DOF H-recovery residual
inside the producing process, immediately after `Solve()` and before any mesh
or GridFunction serialization. Only the pre-registered byte-identical v6
`fine` and `air-large` inputs were rerun.

The unchanged `1e-10` gate **{verdict}**. Observed stored-dual relative
residuals were `{values["fine"]:.17g}` (fine) and
`{values["air-large"]:.17g}` (air-large). The repeat relative delta was
`{report["comparison"]["stored_residual_relative_delta"]:.17g}`.

The audit also recomputed the dual with Tesla's persistent mixed form and
records that comparison in each `producer-audit.json`. It performed no
additional H-recovery solve, mesh generation, projection, coefficient
reordering, or rescaling. D1 was not run.
"""


def run(contract_path: Path, output_dir: Path) -> Path:
    """Run only the two frozen producer-side D0 cases and seal their bundle."""
    contract = load_contract(contract_path)
    execution = contract["execution"]
    image_id, inspected, inspect_command = _inspect_image(execution["image_tag"])
    if image_id != execution["image_id"]:
        raise ProducerAuditError("producer image ID changed")
    executable_sha256 = _executable_sha256(image_id, execution["container_executable"])
    if executable_sha256 != execution["executable_sha256"]:
        raise ProducerAuditError("producer executable SHA-256 changed")
    if output_dir.exists():
        raise ProducerAuditError("producer output directory already exists")
    output_dir.mkdir(parents=True)
    shutil.copyfile(contract_path, output_dir / "benchmark.json")
    write_json(output_dir / "image-inspect.json", inspected)
    run_records: list[dict[str, Any]] = []
    invocations: list[list[str]] = [inspect_command]
    for artifact in contract["artifacts"]:
        artifact_dir = output_dir / artifact["id"]
        artifact_dir.mkdir()
        command = _producer_command(contract, artifact, artifact_dir)
        invocations.append(command)
        completed = subprocess.run(
            command,
            check=False,
            capture_output=True,
            text=True,
            timeout=execution["run_timeout_s"],
        )
        _write_log(artifact_dir / "solver.log", command, completed)
        audit_path = artifact_dir / "producer-audit.json"
        if completed.returncode != 0 or not audit_path.is_file():
            raise ProducerAuditError(
                f"{artifact['id']} producer audit failed before a usable native "
                "result; classify repeat persistent-form failures as an "
                "object-lifecycle discriminator, not a physics residual"
            )
        audit = load_json(audit_path)
        validate_native(audit)
        if audit["artifact_id"] != artifact["id"]:
            raise ProducerAuditError("producer native artifact identity changed")
        run_records.append(
            {
                "artifact_id": artifact["id"],
                "input_sha256": artifact["input_msh"]["sha256"],
                "command": command,
                "returncode": completed.returncode,
                "audit_path": f"{artifact['id']}/producer-audit.json",
                "audit_sha256": _sha256_file(audit_path),
                "audit": audit,
                "output_hashes": _output_hashes(artifact_dir),
            }
        )
    audits = [record["audit"] for record in run_records]
    gates, absolute_delta, relative_delta = _gates(contract, audits)
    passed = all(gate["passed"] for gate in gates)
    report = {
        "$schema": "../../schemas/mfem-annular-v7-d0-v3-producer-report.schema.json",
        "schema_version": "mfem-annular-v7-d0-v3-producer-report/v0",
        "status": "producer-audit-accepted" if passed else "producer-audit-rejected",
        "benchmark": {
            "id": contract["id"],
            "semantic_sha256": sha256_json(contract),
        },
        "producer": {
            "image_tag": execution["image_tag"],
            "image_id": image_id,
            "executable": execution["container_executable"],
            "executable_sha256": executable_sha256,
            "mfem_version": "4.9.0",
            "mpi_ranks": 1,
            "threads": 1,
        },
        "runs": run_records,
        "comparison": {
            "inputs_byte_identical": True,
            "stored_residual_absolute_delta": absolute_delta,
            "stored_residual_relative_delta": relative_delta,
        },
        "gates": gates,
        "d1_permitted": passed,
        "d1_run": False,
    }
    validate_report(report, contract)
    report_path = output_dir / "producer-report.json"
    write_json(report_path, report)
    write_json(
        output_dir / "commands.json",
        {
            "producing_command": execution["run_command"],
            "container_invocations": invocations,
        },
    )
    (output_dir / "README.md").write_text(_readme(report), encoding="utf-8")
    _write_manifest(output_dir)
    validate_bundle(output_dir)
    if not passed:
        raise ProducerAuditError("producer-side stored-H residual gate failed")
    return report_path


def validate_bundle(bundle: Path) -> Path:
    """Independently reopen native audits, report, frozen inputs, and hashes."""
    if not bundle.is_dir():
        raise ProducerAuditError("producer bundle directory is missing")
    if (bundle / "SHA256SUMS").is_file():
        _verify_manifest(bundle)
    snapshot = load_json(bundle / "benchmark.json")
    canonical = load_contract()
    _schema_validate(snapshot, CONTRACT_SCHEMA_PATH, "benchmark snapshot")
    if snapshot != canonical or (bundle / "benchmark.json").read_bytes() != (
        CONTRACT_PATH.read_bytes()
    ):
        raise ProducerAuditError("producer benchmark snapshot changed")
    report_path = bundle / "producer-report.json"
    report = load_json(report_path)
    validate_report(report, snapshot)
    for record in report["runs"]:
        audit_path = bundle / record["audit_path"]
        audit = load_json(audit_path)
        validate_native(audit)
        if (
            audit != record["audit"]
            or _sha256_file(audit_path) != record["audit_sha256"]
        ):
            raise ProducerAuditError("producer native/report evidence differs")
        if _output_hashes(audit_path.parent) != record["output_hashes"]:
            raise ProducerAuditError("producer output hashes changed")
    checks = [
        {"id": "canonical-benchmark-snapshot", "passed": True},
        {"id": "frozen-input-hashes", "passed": True},
        {"id": "native-schema-and-hashes", "passed": True},
        {"id": "pre-serialization-boundary", "passed": True},
        {"id": "no-additional-H-recovery-solve", "passed": True},
        *[
            {
                "id": gate["id"],
                "passed": gate["passed"],
                "observed": gate["observed"],
                "threshold": gate["threshold"],
            }
            for gate in report["gates"]
        ],
    ]
    validation = {
        "$schema": (
            "../../schemas/mfem-annular-v7-d0-v3-producer-validation.schema.json"
        ),
        "schema_version": "mfem-annular-v7-d0-v3-producer-validation/v0",
        "status": "independent-reopen-accepted"
        if report["d1_permitted"]
        else "independent-reopen-rejected",
        "report_sha256": _sha256_file(report_path),
        "manifest_verified": True,
        "checks": checks,
        "d1_permitted": report["d1_permitted"],
        "d1_run": False,
    }
    _schema_validate(validation, VALIDATION_SCHEMA_PATH, "producer validation")
    validation_path = bundle / "validation-report.json"
    write_json(validation_path, validation)
    _write_manifest(bundle)
    _verify_manifest(bundle)
    return validation_path


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    preflight_parser = commands.add_parser("preflight")
    preflight_parser.add_argument("--benchmark", type=Path, default=CONTRACT_PATH)
    run_parser = commands.add_parser("run")
    run_parser.add_argument("--benchmark", type=Path, default=CONTRACT_PATH)
    run_parser.add_argument("--output-dir", type=Path, required=True)
    validate_parser = commands.add_parser("validate-bundle")
    validate_parser.add_argument("--bundle", type=Path, required=True)
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = _parse_args(argv)
    if args.command == "preflight":
        print(json.dumps(preflight(args.benchmark), indent=2, sort_keys=True))
        return 0
    if args.command == "run":
        print(run(args.benchmark, args.output_dir))
        return 0
    print(validate_bundle(args.bundle))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
