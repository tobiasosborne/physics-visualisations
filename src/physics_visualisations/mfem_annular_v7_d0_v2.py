"""Exact, read-only MFEM Tesla H-recovery replay for annular-loop D0 v2."""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
from pathlib import Path, PurePosixPath
from typing import Any

from jsonschema import Draft202012Validator
from jsonschema.exceptions import ValidationError

from .io import load_json, sha256_bytes, sha256_json, write_json

ROOT = Path(__file__).resolve().parents[2]
CONTRACT_PATH = ROOT / "benchmarks" / "mfem-annular-loop-v7-d0-v2.json"
CONTRACT_SCHEMA_PATH = ROOT / "schemas" / "mfem-annular-v7-d0-v2.schema.json"
NATIVE_SCHEMA_PATH = ROOT / "schemas" / "mfem-annular-v7-d0-v2-native.schema.json"
REPORT_SCHEMA_PATH = ROOT / "schemas" / "mfem-annular-v7-d0-v2-report.schema.json"
VALIDATION_SCHEMA_PATH = (
    ROOT / "schemas" / "mfem-annular-v7-d0-v2-validation.schema.json"
)
CONTAINER_REPOSITORY_ROOT = PurePosixPath("/repo")
CONTAINER_OUTPUT_ROOT = PurePosixPath("/output")


class V2ReplayError(ValueError):
    """The exact replay contract, execution, or evidence is invalid."""


def _sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def _schema_validate(value: dict[str, Any], schema_path: Path, label: str) -> None:
    try:
        Draft202012Validator(load_json(schema_path)).validate(value)
    except ValidationError as error:
        location = "/".join(str(part) for part in error.absolute_path)
        raise V2ReplayError(
            f"{label} schema violation at {location or '<root>'}: {error.message}"
        ) from error


def _resolve_reference(reference: dict[str, Any], label: str) -> Path:
    relative = Path(reference["path"])
    if relative.is_absolute() or ".." in relative.parts:
        raise V2ReplayError(f"{label} path is not repository-relative")
    path = (ROOT / relative).resolve()
    try:
        path.relative_to(ROOT.resolve())
    except ValueError as error:
        raise V2ReplayError(f"{label} path escapes the repository") from error
    if not path.is_file():
        raise V2ReplayError(f"{label} is missing: {path}")
    if path.stat().st_size != reference["byte_length"]:
        raise V2ReplayError(f"{label} byte length changed")
    if _sha256_file(path) != reference["sha256"]:
        raise V2ReplayError(f"{label} SHA-256 changed")
    if (
        "semantic_sha256" in reference
        and sha256_json(load_json(path)) != reference["semantic_sha256"]
    ):
        raise V2ReplayError(f"{label} semantic SHA-256 changed")
    return path


def load_contract(path: Path = CONTRACT_PATH) -> dict[str, Any]:
    """Load v2 and reopen all immutable v1 and solver-input identities."""
    contract = load_json(path)
    _schema_validate(contract, CONTRACT_SCHEMA_PATH, "D0 v2 contract")
    immutable = contract["immutable_v1_evidence"]
    _resolve_reference(immutable["benchmark"], "immutable v1 benchmark")
    _resolve_reference(immutable["adapter_source"], "immutable v1 adapter")
    _resolve_reference(immutable["run_report"], "immutable v1 report")
    r0 = contract["immutable_v2_r0_evidence"]
    for field, label in (
        ("benchmark_snapshot", "immutable v2 r0 benchmark"),
        ("adapter_source", "immutable v2 r0 adapter"),
        ("run_report", "immutable v2 r0 report"),
        ("validation_report", "immutable v2 r0 validation"),
    ):
        _resolve_reference(r0[field], label)
    r1 = contract["immutable_v2_r1_evidence"]
    for field, label in (
        ("benchmark_snapshot", "immutable v2 r1 benchmark"),
        ("adapter_source", "immutable v2 r1 adapter"),
        ("run_report", "immutable v2 r1 report"),
        ("validation_report", "immutable v2 r1 validation"),
    ):
        _resolve_reference(r1[field], label)
    source_path = _resolve_reference(
        contract["execution"]["adapter_source"], "D0 v2 adapter source"
    )
    _resolve_reference(contract["execution"]["adapter_dockerfile"], "D0 v2 Dockerfile")
    source = source_path.read_text(encoding="utf-8")
    required_source_fragments = (
        "ParGridFunction parallel_h(&parallel_mesh, &serial_h)",
        "ParMixedBilinearForm mixed(b_space, h_space)",
        "ParBilinearForm mass(h_space)",
        "new VectorFEMassIntegrator(inverse_mu)",
        "mass_integrator->SetIntRule(ir)",
        "mixed_integrator->SetIntRule(ir)",
        "integration_order = order_w + 2 * order",
        "GetSerialGridFunction(0, roundtrip_mesh)",
        "true_mass, stored_h_true, b_dual_true, 1",
    )
    if any(fragment not in source for fragment in required_source_fragments):
        raise V2ReplayError("D0 v2 source no longer contains the exact replay")
    if (
        "VectorFEDomainLFIntegrator" in source
        or "VectorGridFunctionCoefficient" in source
    ):
        raise V2ReplayError("D0 v2 source reintroduced the non-exact v1 assembly")
    artifacts = contract["artifacts"]
    if [artifact["id"] for artifact in artifacts] != ["fine", "air-large"]:
        raise V2ReplayError("D0 v2 artifact order changed")
    for artifact in artifacts:
        for field in ("mesh", "h_grid_function", "b_grid_function"):
            _resolve_reference(artifact[field], f"{artifact['id']} {field}")
    for field in ("mesh", "h_grid_function", "b_grid_function"):
        if artifacts[0][field]["sha256"] != artifacts[1][field]["sha256"]:
            raise V2ReplayError(f"fine/air-large {field} is not byte-identical")
    if contract["acceptance"]["stored_h_relative_residual"] != 1e-10:
        raise V2ReplayError("D0 v2 residual threshold changed")
    if contract["acceptance"]["serialization_roundtrip_relative_delta"] != 0.0:
        raise V2ReplayError("D0 v2 serialization threshold changed")
    if contract["exact_replay"]["stored_vector_evaluation"] != (
        "direct BilinearForm::Mult on stored H; no FormLinearSystem "
        "initial-guess transformation"
    ):
        raise V2ReplayError("D0 v2 stored-vector evaluation changed")
    if contract["exact_replay"]["parallel_reopen"] != (
        "one MPI rank; ParGridFunction(ParMesh*,const GridFunction*,nullptr); "
        "true-DOF FormLinearSystem with copy_interior=1; MFEM "
        "GetSerialGridFunction round-trip audit"
    ):
        raise V2ReplayError("D0 v2 parallel reopen policy changed")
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
        "status": "ready-to-run-read-only-exact-replay",
        "benchmark_id": contract["id"],
        "benchmark_semantic_sha256": sha256_json(contract),
        "immutable_v1_reopened": True,
        "fine_air_large_byte_identical": True,
        "residual_threshold": 1e-10,
        "solver_run": False,
        "mesh_generated": False,
        "docker_inspected": False,
    }


def validate_native(value: dict[str, Any]) -> None:
    _schema_validate(value, NATIVE_SCHEMA_PATH, "D0 v2 native output")
    assembly = value["assembly"]
    if assembly["integration_order"] != (assembly["order_w"] + 2 * assembly["order"]):
        raise V2ReplayError("native quadrature order is not OrderW + 2*order")
    expected_inverse_mu = 1.0 / 1.2566370614359173e-6
    if not math.isclose(
        assembly["inverse_permeability_per_h_m"],
        expected_inverse_mu,
        rel_tol=1e-15,
        abs_tol=0.0,
    ):
        raise V2ReplayError("native inverse permeability changed")
    recovery = value["h_recovery"]
    expected_relative = recovery["residual_norm"] / max(
        recovery["rhs_norm"], float.fromhex("0x0.0000000000001p-1022")
    )
    if not math.isclose(
        recovery["relative_residual"], expected_relative, rel_tol=5e-15
    ):
        raise V2ReplayError("native relative residual is not recomputed")
    for field in (
        "serial_replay",
        "parallel_reopen",
        "serial_parallel_comparison",
    ):
        if field not in value:
            raise V2ReplayError(f"native parallel discriminator lacks {field}")
    serial = value["serial_replay"]
    serial_relative = serial["residual_norm"] / max(
        serial["rhs_norm"], float.fromhex("0x0.0000000000001p-1022")
    )
    if not math.isclose(serial["relative_residual"], serial_relative, rel_tol=5e-15):
        raise V2ReplayError("native serial residual is not recomputed")
    comparison = value["serial_parallel_comparison"]
    absolute_delta = abs(serial["relative_residual"] - recovery["relative_residual"])
    relative_change = absolute_delta / max(
        abs(serial["relative_residual"]),
        float.fromhex("0x0.0000000000001p-1022"),
    )
    if not math.isclose(
        comparison["relative_residual_absolute_delta"],
        absolute_delta,
        rel_tol=5e-15,
        abs_tol=1e-30,
    ) or not math.isclose(
        comparison["relative_residual_relative_change"],
        relative_change,
        rel_tol=5e-15,
        abs_tol=1e-30,
    ):
        raise V2ReplayError("native serial/parallel comparison is not recomputed")
    transfer = value["parallel_reopen"]
    h_sizes = {
        transfer[name]
        for name in (
            "serial_h_vsize",
            "parallel_h_vsize",
            "parallel_h_true_vsize",
            "parallel_h_global_true_vsize",
            "roundtrip_h_vsize",
        )
    }
    if len(h_sizes) != 1:
        raise V2ReplayError("native H serial/parallel vector sizes differ")
    b_sizes = {
        transfer[name]
        for name in (
            "serial_b_vsize",
            "parallel_b_vsize",
            "parallel_b_true_vsize",
            "parallel_b_global_true_vsize",
            "roundtrip_b_vsize",
        )
    }
    if len(b_sizes) != 1:
        raise V2ReplayError("native B serial/parallel vector sizes differ")


def _expected_artifacts(contract: dict[str, Any]) -> list[dict[str, str]]:
    return [
        {
            "id": artifact["id"],
            "mesh_sha256": artifact["mesh"]["sha256"],
            "h_sha256": artifact["h_grid_function"]["sha256"],
            "b_sha256": artifact["b_grid_function"]["sha256"],
        }
        for artifact in contract["artifacts"]
    ]


def validate_report(
    report: dict[str, Any], contract: dict[str, Any] | None = None
) -> None:
    contract = load_contract() if contract is None else contract
    _schema_validate(report, REPORT_SCHEMA_PATH, "D0 v2 report")
    if report["benchmark"] != {
        "id": contract["id"],
        "semantic_sha256": sha256_json(contract),
    }:
        raise V2ReplayError("D0 v2 report benchmark identity changed")
    if report["artifacts"] != _expected_artifacts(contract):
        raise V2ReplayError("D0 v2 report artifact identity changed")
    execution = contract["execution"]
    expected_producer = {
        "execution_mode": "container-image",
        "image_tag": execution["image_tag"],
        "image_id": execution["image_id"],
        "container_executable": execution["container_executable"],
        "executable_sha256": report["producer"]["executable_sha256"],
        "adapter_source_sha256": execution["adapter_source"]["sha256"],
        "mfem_version": "4.9.0",
        "capability": "read-only-exact-algebra-no-solve",
    }
    if report["producer"] != expected_producer:
        raise V2ReplayError("D0 v2 producer identity changed")
    if [replay["artifact_id"] for replay in report["replays"]] != [
        "fine",
        "air-large",
    ]:
        raise V2ReplayError("D0 v2 replay identities changed")
    for replay in report["replays"]:
        assembly = replay["assembly"]
        if assembly["integration_order"] != assembly["order_w"] + 2 * assembly["order"]:
            raise V2ReplayError("D0 v2 report quadrature order changed")
        recovery = replay["h_recovery"]
        expected = recovery["residual_norm"] / max(
            recovery["rhs_norm"], float.fromhex("0x0.0000000000001p-1022")
        )
        if not math.isclose(recovery["relative_residual"], expected, rel_tol=5e-15):
            raise V2ReplayError("D0 v2 report residual is not recomputed")
        for field in (
            "serial_replay",
            "parallel_reopen",
            "serial_parallel_comparison",
        ):
            if field not in replay:
                raise V2ReplayError(f"D0 v2 report replay lacks {field}")
    observed = max(
        value
        for replay in report["replays"]
        for value in (
            replay["h_recovery"]["relative_residual"],
            replay["serial_replay"]["relative_residual"],
        )
    )
    threshold = contract["acceptance"]["stored_h_relative_residual"]
    residual_passed = observed <= threshold
    expected_gate = {
        "id": "exact-stored-H-relative-residual",
        "observed_max_relative_residual": observed,
        "comparison": "<=",
        "threshold": threshold,
        "passed": residual_passed,
    }
    if report["gate"] != expected_gate:
        raise V2ReplayError("D0 v2 gate was not independently recomputed")
    observed_transfer = max(
        replay["parallel_reopen"][field]
        for replay in report["replays"]
        for field in (
            "h_roundtrip_relative_delta",
            "b_roundtrip_relative_delta",
        )
    )
    transfer_threshold = contract["acceptance"][
        "serialization_roundtrip_relative_delta"
    ]
    transfer_passed = observed_transfer <= transfer_threshold
    expected_transfer_gate = {
        "id": "save-as-one-parallel-roundtrip",
        "observed_max_relative_delta": observed_transfer,
        "comparison": "<=",
        "threshold": transfer_threshold,
        "passed": transfer_passed,
    }
    if report["transfer_gate"] != expected_transfer_gate:
        raise V2ReplayError("D0 v2 transfer gate was not independently recomputed")
    passed = residual_passed and transfer_passed
    expected_status = "exact-replay-pass" if passed else "exact-replay-rejected"
    if report["status"] != expected_status or report["d1_permitted"] is not passed:
        raise V2ReplayError("D0 v2 status does not match the frozen gates")


def _docker_mount(path: Path, destination: PurePosixPath, *, readonly: bool) -> str:
    source = str(path.resolve())
    if any(character in source for character in (",", "\n", "\r")):
        raise V2ReplayError("Docker bind source has an unsafe character")
    suffix = ",readonly" if readonly else ""
    return f"type=bind,src={source},dst={destination}{suffix}"


def _container_command(
    image_id: str,
    entrypoint: str,
    arguments: list[str],
    output_dir: Path,
) -> list[str]:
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
        "OMP_NUM_THREADS=1",
        "--tmpfs",
        "/tmp:rw,nosuid,nodev,noexec,size=64m,mode=1777",
        "--mount",
        _docker_mount(ROOT, CONTAINER_REPOSITORY_ROOT, readonly=True),
        "--mount",
        _docker_mount(output_dir, CONTAINER_OUTPUT_ROOT, readonly=False),
        "--workdir",
        str(CONTAINER_REPOSITORY_ROOT),
        "--entrypoint",
        entrypoint,
        image_id,
        *arguments,
    ]


def _container_repository_path(path: Path) -> str:
    try:
        relative = path.resolve().relative_to(ROOT.resolve())
    except ValueError as error:
        raise V2ReplayError("D0 v2 input escapes the repository mount") from error
    return str(CONTAINER_REPOSITORY_ROOT.joinpath(*relative.parts))


def _write_process_log(
    path: Path,
    command: list[str],
    returncode: int,
    stdout: str,
    stderr: str,
) -> None:
    content = (
        f"command: {json.dumps(command)}\nreturncode: {returncode}\n"
        f"stdout:\n{stdout}\nstderr:\n{stderr}"
    )
    path.write_text(content, encoding="utf-8")


def _inspect_image(image_tag: str, expected_id: str) -> tuple[list[str], Any]:
    command = ["docker", "image", "inspect", image_tag]
    completed = subprocess.run(
        command,
        check=False,
        capture_output=True,
        text=True,
        timeout=30,
    )
    if completed.returncode != 0:
        raise V2ReplayError("D0 v2 image inspection failed")
    try:
        inspected = json.loads(completed.stdout)
    except json.JSONDecodeError as error:
        raise V2ReplayError("D0 v2 image inspection returned invalid JSON") from error
    if not isinstance(inspected, list) or len(inspected) != 1:
        raise V2ReplayError("D0 v2 image inspection is ambiguous")
    if inspected[0].get("Id") != expected_id:
        raise V2ReplayError("D0 v2 inspected image ID mismatch")
    return command, inspected


def _validate_description(value: dict[str, Any]) -> None:
    expected = {
        "adapter_contract": "mfem-annular-v7-d0-v2-parallel/r2",
        "mfem_version": "4.9.0",
        "scalar": "float64",
        "solve_capability": False,
        "mesh_generation_capability": False,
        "projection_capability": False,
        "rescaling_capability": False,
    }
    if value != expected:
        raise V2ReplayError("D0 v2 adapter capability description changed")


def _readme(report: dict[str, Any], contract: dict[str, Any]) -> str:
    residuals = ", ".join(
        f"{item['artifact_id']}={item['h_recovery']['relative_residual']:.17g}"
        for item in report["replays"]
    )
    return f"""# MFEM annular-loop v7 D0 v2 exact replay

Question: does the stored H field satisfy the exact H-recovery algebra used by
the pinned MFEM 4.9 TeslaSolver, with the same spaces, integrators, and explicit
`OrderW + 2*order` quadrature rule?

Result: `{report["status"]}`. Relative residuals: {residuals}. The unchanged
gate is `<= {contract["acceptance"]["stored_h_relative_residual"]:.17g}`.
Maximum SaveAsOne serial/parallel round-trip relative delta:
`{report["transfer_gate"]["observed_max_relative_delta"]:.17g}`.
D1 permitted: `{str(report["d1_permitted"]).lower()}`.

This is a read-only diagnostic. No mesh, projection, rescaling, linear recovery
solve, curl-curl solve, or acceptance operation was performed. The immutable
v1, v2 r0, and v2 r1 results remain separate and are not relabelled.

Producing command:

```sh
{contract["execution"]["run_command"]}
```

Independent reopen command:

```sh
{contract["execution"]["validate_command"]}
```

`SHA256SUMS` covers every other file in this directory and is written by the
independent reopen step.
"""


def run(
    contract_path: Path,
    image_tag: str,
    expected_image_id: str,
    container_executable: str,
    output_dir: Path,
) -> Path:
    """Execute the two read-only exact replays and write a reviewable bundle."""
    contract = load_contract(contract_path)
    execution = contract["execution"]
    if image_tag != execution["image_tag"]:
        raise V2ReplayError("D0 v2 image tag does not match the contract")
    if expected_image_id != execution["image_id"]:
        raise V2ReplayError("D0 v2 expected image ID does not match the contract")
    if container_executable != execution["container_executable"]:
        raise V2ReplayError("D0 v2 container executable does not match the contract")
    container_path = PurePosixPath(container_executable)
    if not container_path.is_absolute() or str(container_path) != container_executable:
        raise V2ReplayError("D0 v2 container executable path is unsafe")

    inspect_command, inspected = _inspect_image(image_tag, expected_image_id)
    output_dir.mkdir(parents=True, exist_ok=False)
    snapshot_path = output_dir / "benchmark.json"
    snapshot_path.write_bytes(contract_path.read_bytes())
    write_json(output_dir / "image-inspect.json", inspected)
    invocations: list[list[str]] = [inspect_command]

    cat_command = _container_command(
        expected_image_id,
        "/bin/cat",
        ["--", container_executable],
        output_dir,
    )
    cat_result = subprocess.run(
        cat_command, check=False, capture_output=True, timeout=30
    )
    invocations.append(cat_command)
    if cat_result.returncode != 0 or not isinstance(cat_result.stdout, bytes):
        raise V2ReplayError("could not obtain D0 v2 executable bytes")
    executable_sha256 = sha256_bytes(cat_result.stdout)
    _write_process_log(
        output_dir / "executable-extract.log",
        cat_command,
        cat_result.returncode,
        f"binary bytes omitted; byte_length={len(cat_result.stdout)}; "
        f"sha256={executable_sha256}\n",
        cat_result.stderr.decode("utf-8", errors="replace"),
    )

    describe_command = _container_command(
        expected_image_id,
        container_executable,
        ["--mode", "describe"],
        output_dir,
    )
    described = subprocess.run(
        describe_command,
        check=False,
        capture_output=True,
        text=True,
        timeout=30,
    )
    invocations.append(describe_command)
    _write_process_log(
        output_dir / "describe.log",
        describe_command,
        described.returncode,
        described.stdout,
        described.stderr,
    )
    if described.returncode != 0:
        raise V2ReplayError("D0 v2 adapter describe failed")
    try:
        description = json.loads(described.stdout)
    except json.JSONDecodeError as error:
        raise V2ReplayError("D0 v2 adapter description is invalid JSON") from error
    _validate_description(description)
    write_json(output_dir / "describe.json", description)

    native_values: list[tuple[Path, dict[str, Any]]] = []
    for artifact in contract["artifacts"]:
        native_path = output_dir / f"native-{artifact['id']}.json"
        arguments = [
            "--mode",
            "d0-exact",
            "--artifact-id",
            artifact["id"],
            "--mesh",
            _container_repository_path(
                _resolve_reference(artifact["mesh"], f"{artifact['id']} mesh")
            ),
            "--h-grid-function",
            _container_repository_path(
                _resolve_reference(artifact["h_grid_function"], f"{artifact['id']} H")
            ),
            "--b-grid-function",
            _container_repository_path(
                _resolve_reference(artifact["b_grid_function"], f"{artifact['id']} B")
            ),
            "--output",
            str(CONTAINER_OUTPUT_ROOT / native_path.name),
        ]
        command = _container_command(
            expected_image_id, container_executable, arguments, output_dir
        )
        completed = subprocess.run(
            command,
            check=False,
            capture_output=True,
            text=True,
            timeout=execution["run_timeout_s"],
        )
        invocations.append(command)
        _write_process_log(
            output_dir / f"native-{artifact['id']}.log",
            command,
            completed.returncode,
            completed.stdout,
            completed.stderr,
        )
        if completed.returncode != 0 or not native_path.is_file():
            raise V2ReplayError(f"D0 v2 {artifact['id']} replay failed")
        native = load_json(native_path)
        validate_native(native)
        if native["artifact_id"] != artifact["id"]:
            raise V2ReplayError("D0 v2 native artifact identity changed")
        native_values.append((native_path, native))

    write_json(
        output_dir / "commands.json",
        {
            "producing_command": execution["run_command"],
            "container_invocations": invocations,
        },
    )
    replays = [
        {
            "artifact_id": native["artifact_id"],
            "native_sha256": _sha256_file(native_path),
            "assembly": native["assembly"],
            "h_recovery": native["h_recovery"],
            "serial_replay": native["serial_replay"],
            "parallel_reopen": native["parallel_reopen"],
            "serial_parallel_comparison": native["serial_parallel_comparison"],
        }
        for native_path, native in native_values
    ]
    if replays[0]["assembly"] != replays[1]["assembly"]:
        raise V2ReplayError("byte-identical inputs changed D0 v2 assembly")
    if replays[0]["h_recovery"] != replays[1]["h_recovery"]:
        raise V2ReplayError("byte-identical inputs changed D0 v2 residual")
    for field in (
        "serial_replay",
        "parallel_reopen",
        "serial_parallel_comparison",
    ):
        if replays[0][field] != replays[1][field]:
            raise V2ReplayError(f"byte-identical inputs changed D0 v2 {field}")
    observed = max(
        value
        for replay in replays
        for value in (
            replay["h_recovery"]["relative_residual"],
            replay["serial_replay"]["relative_residual"],
        )
    )
    threshold = contract["acceptance"]["stored_h_relative_residual"]
    residual_passed = observed <= threshold
    observed_transfer = max(
        replay["parallel_reopen"][field]
        for replay in replays
        for field in (
            "h_roundtrip_relative_delta",
            "b_roundtrip_relative_delta",
        )
    )
    transfer_threshold = contract["acceptance"][
        "serialization_roundtrip_relative_delta"
    ]
    transfer_passed = observed_transfer <= transfer_threshold
    passed = residual_passed and transfer_passed
    report = {
        "$schema": "../../schemas/mfem-annular-v7-d0-v2-report.schema.json",
        "schema_version": "mfem-annular-v7-d0-v2-report/v0",
        "benchmark": {
            "id": contract["id"],
            "semantic_sha256": sha256_json(contract),
        },
        "benchmark_snapshot": {
            "path": "benchmark.json",
            "sha256": _sha256_file(snapshot_path),
            "byte_length": snapshot_path.stat().st_size,
        },
        "producer": {
            "execution_mode": "container-image",
            "image_tag": image_tag,
            "image_id": expected_image_id,
            "container_executable": container_executable,
            "executable_sha256": executable_sha256,
            "adapter_source_sha256": execution["adapter_source"]["sha256"],
            "mfem_version": description["mfem_version"],
            "capability": "read-only-exact-algebra-no-solve",
        },
        "immutable_v1_report": {
            "path": contract["immutable_v1_evidence"]["run_report"]["path"],
            "sha256": contract["immutable_v1_evidence"]["run_report"]["sha256"],
            "observed_relative_residual": contract["immutable_v1_evidence"][
                "run_report"
            ]["observed_relative_residual"],
            "interpretation": (
                "non-exact coefficient/linear-form replay retained as immutable "
                "diagnostic evidence"
            ),
        },
        "artifacts": _expected_artifacts(contract),
        "replays": replays,
        "gate": {
            "id": "exact-stored-H-relative-residual",
            "observed_max_relative_residual": observed,
            "comparison": "<=",
            "threshold": threshold,
            "passed": residual_passed,
        },
        "transfer_gate": {
            "id": "save-as-one-parallel-roundtrip",
            "observed_max_relative_delta": observed_transfer,
            "comparison": "<=",
            "threshold": transfer_threshold,
            "passed": transfer_passed,
        },
        "status": "exact-replay-pass" if passed else "exact-replay-rejected",
        "d1_permitted": passed,
        "operations": {
            "solve": False,
            "mesh_generation": False,
            "projection": False,
            "rescaling": False,
            "acceptance": False,
        },
        "limitations": [
            "This replays only Tesla's stored-H recovery algebra.",
            "A pass does not validate the rejected v6 magnetic observables or "
            "authorize release acceptance.",
        ],
    }
    validate_report(report, contract)
    report_path = output_dir / "d0-v2-report.json"
    write_json(report_path, report)
    (output_dir / "README.md").write_text(_readme(report, contract), encoding="utf-8")
    if not transfer_passed:
        raise V2ReplayError(
            "D0 v2 SaveAsOne parallel round-trip changed retained coefficients"
        )
    if not residual_passed:
        raise V2ReplayError(
            f"D0 v2 exact stored-H residual {observed:.17g} exceeds {threshold:.17g}"
        )
    return report_path


def _manifest_entries(bundle: Path) -> dict[str, str]:
    return {
        path.name: _sha256_file(path)
        for path in sorted(bundle.iterdir())
        if path.is_file() and path.name != "SHA256SUMS"
    }


def _verify_manifest(bundle: Path) -> None:
    manifest_path = bundle / "SHA256SUMS"
    if not manifest_path.is_file():
        raise V2ReplayError("D0 v2 SHA256SUMS is missing")
    listed: dict[str, str] = {}
    for line in manifest_path.read_text(encoding="utf-8").splitlines():
        digest, separator, name = line.partition("  ")
        if not separator or "/" in name or name in listed:
            raise V2ReplayError("D0 v2 SHA256SUMS is malformed")
        listed[name] = digest
    if listed != _manifest_entries(bundle):
        raise V2ReplayError("D0 v2 SHA256SUMS does not match bundle files")


def validate_bundle(bundle: Path) -> Path:
    """Independently reopen inputs, native outputs, report, logs, and hashes."""
    if not bundle.is_dir():
        raise V2ReplayError("D0 v2 bundle directory is missing")
    if (bundle / "SHA256SUMS").exists():
        _verify_manifest(bundle)
    snapshot_path = bundle / "benchmark.json"
    contract = load_json(snapshot_path)
    _schema_validate(contract, CONTRACT_SCHEMA_PATH, "D0 v2 benchmark snapshot")
    canonical = load_contract()
    if (
        contract != canonical
        or snapshot_path.read_bytes() != CONTRACT_PATH.read_bytes()
    ):
        raise V2ReplayError("D0 v2 benchmark snapshot differs from canonical bytes")
    for reference, label in (
        (contract["immutable_v1_evidence"]["benchmark"], "immutable v1 benchmark"),
        (contract["immutable_v1_evidence"]["adapter_source"], "immutable v1 adapter"),
        (contract["immutable_v1_evidence"]["run_report"], "immutable v1 report"),
        (
            contract["immutable_v2_r0_evidence"]["benchmark_snapshot"],
            "immutable v2 r0 benchmark",
        ),
        (
            contract["immutable_v2_r0_evidence"]["adapter_source"],
            "immutable v2 r0 adapter",
        ),
        (
            contract["immutable_v2_r0_evidence"]["run_report"],
            "immutable v2 r0 report",
        ),
        (
            contract["immutable_v2_r0_evidence"]["validation_report"],
            "immutable v2 r0 validation",
        ),
        (
            contract["immutable_v2_r1_evidence"]["benchmark_snapshot"],
            "immutable v2 r1 benchmark",
        ),
        (
            contract["immutable_v2_r1_evidence"]["adapter_source"],
            "immutable v2 r1 adapter",
        ),
        (
            contract["immutable_v2_r1_evidence"]["run_report"],
            "immutable v2 r1 report",
        ),
        (
            contract["immutable_v2_r1_evidence"]["validation_report"],
            "immutable v2 r1 validation",
        ),
    ):
        _resolve_reference(reference, label)
    for artifact in contract["artifacts"]:
        for field in ("mesh", "h_grid_function", "b_grid_function"):
            _resolve_reference(artifact[field], f"reopen {artifact['id']} {field}")
    report_path = bundle / "d0-v2-report.json"
    report = load_json(report_path)
    validate_report(report, contract)
    if report["benchmark_snapshot"] != {
        "path": "benchmark.json",
        "sha256": _sha256_file(snapshot_path),
        "byte_length": snapshot_path.stat().st_size,
    }:
        raise V2ReplayError("D0 v2 benchmark snapshot identity changed")
    native_values = []
    for replay in report["replays"]:
        native_path = bundle / f"native-{replay['artifact_id']}.json"
        native = load_json(native_path)
        validate_native(native)
        if _sha256_file(native_path) != replay["native_sha256"]:
            raise V2ReplayError("D0 v2 native output SHA-256 changed")
        if (
            native["assembly"] != replay["assembly"]
            or native["h_recovery"] != replay["h_recovery"]
            or native["serial_replay"] != replay["serial_replay"]
            or native["parallel_reopen"] != replay["parallel_reopen"]
            or native["serial_parallel_comparison"]
            != replay["serial_parallel_comparison"]
        ):
            raise V2ReplayError("D0 v2 native/report values disagree")
        native_values.append(native)
    if native_values[0]["assembly"] != native_values[1]["assembly"]:
        raise V2ReplayError("D0 v2 byte-identical inputs changed assembly")
    if native_values[0]["h_recovery"] != native_values[1]["h_recovery"]:
        raise V2ReplayError("D0 v2 byte-identical inputs changed residual")
    for field in (
        "serial_replay",
        "parallel_reopen",
        "serial_parallel_comparison",
    ):
        if native_values[0][field] != native_values[1][field]:
            raise V2ReplayError(f"D0 v2 byte-identical inputs changed {field}")
    required_logs = {
        "commands.json",
        "image-inspect.json",
        "executable-extract.log",
        "describe.json",
        "describe.log",
        "native-fine.log",
        "native-air-large.log",
        "README.md",
    }
    if any(not (bundle / name).is_file() for name in required_logs):
        raise V2ReplayError("D0 v2 provenance/log bundle is incomplete")
    validation = {
        "$schema": "../../schemas/mfem-annular-v7-d0-v2-validation.schema.json",
        "schema_version": "mfem-annular-v7-d0-v2-validation/v0",
        "status": "independent-reopen-pass"
        if report["d1_permitted"]
        else "independent-reopen-rejected",
        "benchmark_semantic_sha256": sha256_json(contract),
        "report_sha256": _sha256_file(report_path),
        "checks": {
            "canonical_benchmark_snapshot": True,
            "immutable_v1_evidence": True,
            "input_artifact_hashes": True,
            "native_schemas_and_hashes": True,
            "exact_assembly_metadata": True,
            "byte_identical_replay": True,
            "producer_and_logs": True,
            "gate_recomputed": True,
            "transfer_gate_recomputed": True,
        },
        "gate": report["gate"],
        "transfer_gate": report["transfer_gate"],
        "d1_permitted": report["d1_permitted"],
        "limitations": report["limitations"],
    }
    _schema_validate(validation, VALIDATION_SCHEMA_PATH, "D0 v2 validation")
    validation_path = bundle / "validation-report.json"
    write_json(validation_path, validation)
    entries = _manifest_entries(bundle)
    (bundle / "SHA256SUMS").write_text(
        "".join(f"{digest}  {name}\n" for name, digest in entries.items()),
        encoding="utf-8",
    )
    _verify_manifest(bundle)
    return validation_path


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    preflight_parser = subparsers.add_parser("preflight")
    preflight_parser.add_argument("--benchmark", type=Path, default=CONTRACT_PATH)
    run_parser = subparsers.add_parser("run")
    run_parser.add_argument("--benchmark", type=Path, default=CONTRACT_PATH)
    run_parser.add_argument("--image-tag", required=True)
    run_parser.add_argument("--expected-image-id", required=True)
    run_parser.add_argument("--container-executable", required=True)
    run_parser.add_argument("--output-dir", type=Path, required=True)
    validate_parser = subparsers.add_parser("validate-bundle")
    validate_parser.add_argument("--bundle", type=Path, required=True)
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = _parse_args(argv)
    if args.command == "preflight":
        print(json.dumps(preflight(args.benchmark), indent=2, sort_keys=True))
        return 0
    if args.command == "run":
        print(
            run(
                args.benchmark,
                args.image_tag,
                args.expected_image_id,
                args.container_executable,
                args.output_dir,
            )
        )
        return 0
    if args.command == "validate-bundle":
        print(validate_bundle(args.bundle))
        return 0
    raise AssertionError(args.command)


if __name__ == "__main__":
    raise SystemExit(main())
