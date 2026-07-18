"""Governed MFEM GridFunction sampling for the browser boundary.

MFEM owns the native mesh and A/B GridFunctions.  The compiled companion
adapter evaluates those fields at tetrahedron barycentres.  This module owns
hash admission, bounded process execution, binary/cardinality/error checks,
failure packaging, and the derived browser index.  It never solves, projects,
averages, rescales, or traces a field.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import shutil
import struct
import subprocess
from collections.abc import Iterable
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator
from jsonschema.exceptions import ValidationError

from .combined_bundle import validate_combined_bundle
from .io import load_json, write_json

ROOT = Path(__file__).resolve().parents[2]
CONTRACT_PATH = ROOT / "benchmarks" / "mfem-viewer-sampling-v0.json"
CONTRACT_SCHEMA_PATH = ROOT / "schemas" / "mfem-viewer-sampling-contract.schema.json"
REQUEST_SCHEMA_PATH = ROOT / "schemas" / "mfem-viewer-sampling-request.schema.json"
OBSERVABLES_SCHEMA_PATH = (
    ROOT / "schemas" / "mfem-viewer-sampler-observables.schema.json"
)
BUNDLE_SCHEMA_PATH = ROOT / "schemas" / "mfem-viewer-sampling-bundle.schema.json"
FAILURE_SCHEMA_PATH = ROOT / "schemas" / "mfem-viewer-sampling-failure.schema.json"
ADAPTER_SOURCE_PATH = ROOT / "magnetics" / "viewer_sampling_adapter.cpp"
RUNNER_SOURCE_PATH = ROOT / "src" / "physics_visualisations" / "mfem_viewer_sampling.py"

MFEM_COMMIT = "d9d6526cc1749980a2ba1da16e2c1ca1e07d82ec"
BASE_IMAGE_ID = (
    "sha256:2255cb24d160aa61ade1e305a3ba1cba965a86c3ae044169e154c09d4130c5f5"
)
OUTPUT_NAMES = [
    "sampler-observables.json",
    "mesh.positions.f64le",
    "mesh.positions.f32le",
    "mesh.tetrahedra.u32le",
    "mesh.attributes.u32le",
    "mesh.cell-centers.f64le",
    "A.cells.f64le",
    "A.cells.f32le",
    "B.cells.f64le",
    "B.cells.f32le",
]
_GATE_IDS = [
    "accepted-source-chain",
    "pinned-mfem-runtime",
    "authoritative-artifact-hashes",
    "tetrahedral-topology-cardinality",
    "cell-centre-reconstruction",
    "a-cell-analysis-cardinality",
    "b-cell-analysis-cardinality",
    "position-float32-error",
    "field-float32-error",
    "no-field-line-or-repair-output",
]


class MFEMViewerSamplingError(ValueError):
    """A source, process, sample, or derived browser artifact is invalid."""


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _schema_validate(value: dict[str, Any], schema_path: Path, label: str) -> None:
    try:
        Draft202012Validator(load_json(schema_path)).validate(value)
    except ValidationError as error:
        location = "/".join(str(part) for part in error.absolute_path)
        raise MFEMViewerSamplingError(
            f"{label} schema violation at {location or '<root>'}: {error.message}"
        ) from error


def _finite(value: Any, label: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise MFEMViewerSamplingError(f"{label} must be numeric")
    result = float(value)
    if not math.isfinite(result):
        raise MFEMViewerSamplingError(f"{label} must be finite")
    return result


def _safe_relative(root: Path, path: Path, label: str) -> str:
    try:
        relative = path.resolve().relative_to(root.resolve())
    except ValueError as error:
        raise MFEMViewerSamplingError(
            f"{label} is outside the artifact root"
        ) from error
    if not relative.parts or ".." in relative.parts:
        raise MFEMViewerSamplingError(f"{label} path is not relocatable")
    return relative.as_posix()


def _resolve(root: Path, reference: dict[str, Any], label: str) -> Path:
    relative = Path(reference["path"])
    if relative.is_absolute() or ".." in relative.parts:
        raise MFEMViewerSamplingError(f"{label} path is not relocatable")
    path = (root / relative).resolve()
    try:
        path.relative_to(root.resolve())
    except ValueError as error:
        raise MFEMViewerSamplingError(f"{label} path escapes artifact root") from error
    if not path.is_file():
        raise MFEMViewerSamplingError(f"{label} is missing: {path}")
    if path.stat().st_size != reference["byte_length"]:
        raise MFEMViewerSamplingError(f"{label} byte length changed")
    if _sha256_file(path) != reference["sha256"]:
        raise MFEMViewerSamplingError(f"{label} hash mismatch")
    return path


def _artifact(root: Path, path: Path, media_type: str | None = None) -> dict[str, Any]:
    result = {
        "path": _safe_relative(root, path, "artifact"),
        "sha256": _sha256_file(path),
        "byte_length": path.stat().st_size,
    }
    if media_type is not None:
        result["media_type"] = media_type
    return result


def load_sampling_contract() -> dict[str, Any]:
    """Load the frozen no-output sampling contract and verify source identity."""
    contract = load_json(CONTRACT_PATH)
    _schema_validate(contract, CONTRACT_SCHEMA_PATH, "viewer-sampling contract")
    source = contract["runtime"]["adapter_source"]
    if source["path"] != "magnetics/viewer_sampling_adapter.cpp":
        raise MFEMViewerSamplingError("sampling adapter source path changed")
    if _sha256_file(ADAPTER_SOURCE_PATH) != source["sha256"]:
        raise MFEMViewerSamplingError("sampling adapter source hash mismatch")
    runner = contract["runtime"]["runner_source"]
    if runner["path"] != "src/physics_visualisations/mfem_viewer_sampling.py":
        raise MFEMViewerSamplingError("sampling runner source path changed")
    if _sha256_file(RUNNER_SOURCE_PATH) != runner["sha256"]:
        raise MFEMViewerSamplingError("sampling runner source hash mismatch")
    if contract["runtime"]["commit"] != MFEM_COMMIT:
        raise MFEMViewerSamplingError("MFEM commit changed")
    return contract


def describe_sampler(executable: Path) -> dict[str, Any]:
    """Interrogate a compiled sampler without loading any scientific artifact."""
    if not executable.is_file():
        raise MFEMViewerSamplingError("sampler executable is missing")
    process = subprocess.run(
        [str(executable), "--describe"],
        check=False,
        capture_output=True,
        text=True,
        timeout=30,
    )
    if process.returncode != 0:
        raise MFEMViewerSamplingError("sampler --describe failed")
    try:
        description = json.loads(process.stdout)
    except json.JSONDecodeError as error:
        raise MFEMViewerSamplingError("sampler description is not JSON") from error
    validate_sampler_description(description)
    return description


def validate_sampler_description(description: dict[str, Any]) -> None:
    """Check the compile-time MFEM/source identity emitted by the adapter."""
    contract = load_sampling_contract()
    expected = {
        "adapter_contract": "mfem-viewer-sampler/v0",
        "adapter_source_sha256": contract["runtime"]["adapter_source"]["sha256"],
        "mfem_version": "4.9.0",
        "mfem_commit": MFEM_COMMIT,
        "scalar": "float64",
        "mpi_ranks": 1,
    }
    if description != expected:
        raise MFEMViewerSamplingError("sampler compile-time description changed")


def inspect_sampler_image(image_tag: str) -> dict[str, Any]:
    """Inspect the built image, labels, binary hash, and no-input description."""
    inspect_process = subprocess.run(
        ["docker", "image", "inspect", image_tag],
        check=False,
        capture_output=True,
        text=True,
        timeout=30,
    )
    if inspect_process.returncode != 0:
        raise MFEMViewerSamplingError("sampler image inspect failed")
    try:
        inspect = json.loads(inspect_process.stdout)[0]
    except (json.JSONDecodeError, IndexError, KeyError) as error:
        raise MFEMViewerSamplingError(
            "sampler image inspect output is invalid"
        ) from error
    labels = inspect.get("Config", {}).get("Labels", {})
    contract = load_sampling_contract()
    expected_labels = {
        "org.physics-visualisations.mfem.commit": MFEM_COMMIT,
        "org.physics-visualisations.mfem.base-image-id": BASE_IMAGE_ID,
        "org.physics-visualisations.viewer-sampler.adapter-source-sha256": contract[
            "runtime"
        ]["adapter_source"]["sha256"],
        "org.physics-visualisations.viewer-sampler.contract": (
            "mfem-viewer-sampler/v0"
        ),
    }
    for key, value in expected_labels.items():
        if labels.get(key) != value:
            raise MFEMViewerSamplingError(f"sampler image label changed: {key}")
    image_id = inspect.get("Id")
    if not isinstance(image_id, str) or not image_id.startswith("sha256:"):
        raise MFEMViewerSamplingError("sampler image lacks an immutable image id")
    describe_process = subprocess.run(
        [
            "docker",
            "run",
            "--rm",
            "--network",
            "none",
            image_tag,
            "mfem-viewer-sampler",
            "--describe",
        ],
        check=False,
        capture_output=True,
        text=True,
        timeout=30,
    )
    if describe_process.returncode != 0:
        raise MFEMViewerSamplingError("sampler image description failed")
    try:
        description = json.loads(describe_process.stdout)
    except json.JSONDecodeError as error:
        raise MFEMViewerSamplingError("sampler image description is invalid") from error
    validate_sampler_description(description)
    hash_process = subprocess.run(
        [
            "docker",
            "run",
            "--rm",
            "--network",
            "none",
            "--entrypoint",
            "sha256sum",
            image_tag,
            "/opt/mfem-v4.9/bin/mfem-viewer-sampler",
        ],
        check=False,
        capture_output=True,
        text=True,
        timeout=30,
    )
    executable_sha256 = hash_process.stdout.split(maxsplit=1)[0]
    if hash_process.returncode != 0 or len(executable_sha256) != 64:
        raise MFEMViewerSamplingError("sampler executable hashing failed")
    return {
        "image_tag": image_tag,
        "image_id": image_id,
        "executable_sha256": executable_sha256,
        "description": description,
    }


def _magnetics_source(
    artifact_root: Path, combined_path: Path, state_id: str
) -> tuple[dict[str, Any], Path, dict[str, Any]]:
    combined = validate_combined_bundle(combined_path)
    if combined["validation"]["status"] != "accepted":
        raise MFEMViewerSamplingError("combined source is not accepted")
    magnetics_reference = combined["artifacts"]["magnetics"]
    magnetics_path = (combined_path.parent / magnetics_reference["path"]).resolve()
    try:
        magnetics_path.relative_to(artifact_root.resolve())
    except ValueError as error:
        raise MFEMViewerSamplingError(
            "magnetics index is outside the sampling artifact root"
        ) from error
    if _sha256_file(magnetics_path) != magnetics_reference["sha256"]:
        raise MFEMViewerSamplingError("combined magnetics index hash changed")
    magnetics = load_json(magnetics_path)
    states = [state for state in magnetics["states"] if state["id"] == state_id]
    if len(states) != 1:
        raise MFEMViewerSamplingError("selected magnetics state is absent/duplicate")
    return magnetics, magnetics_path, states[0]


def prepare_sampling_request(
    request_path: Path,
    *,
    artifact_root: Path,
    combined_index_path: Path,
    combined_index_sha256: str,
    state_id: str,
    sampler_executable: Path | None,
    sampler_image_id: str,
    sampler_description: dict[str, Any] | None = None,
    sampler_image_record: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Admit an accepted source chain and write a hash-bound sampler request."""
    root = artifact_root.resolve()
    if request_path.parent.resolve() != root:
        raise MFEMViewerSamplingError("sampling request must be at artifact root")
    if _sha256_file(combined_index_path) != combined_index_sha256:
        raise MFEMViewerSamplingError("caller-supplied combined index hash mismatch")
    if not sampler_image_id.startswith("sha256:") or len(sampler_image_id) != 71:
        raise MFEMViewerSamplingError("exact sampler image id is required")
    contract = load_sampling_contract()
    if sampler_image_record is not None:
        if sampler_image_record.get("image_id") != sampler_image_id:
            raise MFEMViewerSamplingError("sampler image record id changed")
        description = sampler_image_record.get("description")
        executable_sha256 = sampler_image_record.get("executable_sha256")
        if not isinstance(executable_sha256, str) or len(executable_sha256) != 64:
            raise MFEMViewerSamplingError("sampler image record binary hash is invalid")
    else:
        if sampler_executable is None:
            raise MFEMViewerSamplingError(
                "sampler executable or inspected image record is required"
            )
        description = sampler_description or describe_sampler(sampler_executable)
        executable_sha256 = _sha256_file(sampler_executable)
    if not isinstance(description, dict):
        raise MFEMViewerSamplingError("sampler description is absent")
    validate_sampler_description(description)
    magnetics, magnetics_path, state = _magnetics_source(
        root, combined_index_path.resolve(), state_id
    )
    if state["semiconductor_state_id"] != state_id:
        raise MFEMViewerSamplingError("magnetics state mapping changed")

    contract_copy = root / "mfem-viewer-sampling-v0.json"
    if contract_copy.resolve() == CONTRACT_PATH.resolve():
        raise MFEMViewerSamplingError("production request needs an isolated root")
    shutil.copyfile(CONTRACT_PATH, contract_copy)

    mesh_path = (
        magnetics_path.parent / magnetics["mesh"]["artifact"]["path"]
    ).resolve()
    fields = state["fields"]
    source_fields: dict[str, dict[str, Any]] = {}
    for key in ("magnetic_vector_potential", "magnetic_flux_density"):
        field = fields[key]
        raw_path = (magnetics_path.parent / field["analysis"]["path"]).resolve()
        source_fields[key] = {
            "artifact": _artifact(root, raw_path),
            "unit": field["unit"],
            "association": field["association"],
            "basis_family": field["basis_family"],
            "basis_order": field["basis_order"],
            "value_type": field["value_type"],
            "component_names": field["component_names"],
            "topology_sha256": magnetics["mesh"]["artifact"]["sha256"],
        }
    request = {
        "$schema": "schemas/mfem-viewer-sampling-request.schema.json",
        "schema_version": "mfem-viewer-sampling-request/v0",
        "id": f"mfem-browser-sampling-{state_id}",
        "status": "ready-to-sample-accepted-source",
        "contract": _artifact(root, contract_copy),
        "source": {
            "combined_index": _artifact(root, combined_index_path),
            "magnetics_index": _artifact(root, magnetics_path),
            "magnetics_validation_report_sha256": magnetics["validation"]["report"][
                "sha256"
            ],
            "current_transfer_report_sha256": magnetics["source"][
                "current_transfer_report"
            ]["sha256"],
            "current_field_sha256": magnetics["source"]["current_field"]["sha256"],
            "topology_sha256": magnetics["mesh"]["artifact"]["sha256"],
            "mesh": _artifact(root, mesh_path),
            **source_fields,
        },
        "state": {
            "id": state["id"],
            "semiconductor_state_id": state["semiconductor_state_id"],
            "bias": state["bias"],
        },
        "runtime": {
            "owner": "MFEM",
            "version": "4.9",
            "commit": MFEM_COMMIT,
            "base_image_id": BASE_IMAGE_ID,
            "sampler_image_id": sampler_image_id,
            "executable_sha256": executable_sha256,
            "adapter_source_sha256": contract["runtime"]["adapter_source"]["sha256"],
            "runner_source_sha256": contract["runtime"]["runner_source"]["sha256"],
            "mpi_ranks": 1,
            "threads": 1,
            "timeout_s": contract["runtime"]["timeout_s"],
        },
        "outputs": OUTPUT_NAMES,
        "claims": {
            "physics_solve_performed": False,
            "native_grid_functions_replaced": False,
            "field_lines_generated": False,
            "accepted_browser_artifact_exists": False,
        },
    }
    _schema_validate(request, REQUEST_SCHEMA_PATH, "viewer-sampling request")
    write_json(request_path, request)
    validate_sampling_request(request_path, require_source_admission=True)
    return request


def validate_sampling_request(
    request_path: Path, *, require_source_admission: bool = True
) -> dict[str, Any]:
    """Reopen request hashes; production mode also reruns full source admission."""
    request = load_json(request_path)
    _schema_validate(request, REQUEST_SCHEMA_PATH, "viewer-sampling request")
    root = request_path.parent.resolve()
    contract_path = _resolve(root, request["contract"], "sampling contract")
    if contract_path.read_bytes() != CONTRACT_PATH.read_bytes():
        raise MFEMViewerSamplingError("request sampling contract changed")
    contract = load_sampling_contract()
    if (
        request["runtime"]["adapter_source_sha256"]
        != contract["runtime"]["adapter_source"]["sha256"]
    ):
        raise MFEMViewerSamplingError("request adapter source hash changed")
    if (
        request["runtime"]["runner_source_sha256"]
        != contract["runtime"]["runner_source"]["sha256"]
    ):
        raise MFEMViewerSamplingError("request runner source hash changed")
    for key in ("combined_index", "magnetics_index", "mesh"):
        _resolve(root, request["source"][key], f"request source {key}")
    if request["source"]["topology_sha256"] != request["source"]["mesh"]["sha256"]:
        raise MFEMViewerSamplingError("request topology differs from MFEM mesh bytes")
    for key in ("magnetic_vector_potential", "magnetic_flux_density"):
        field = request["source"][key]
        _resolve(root, field["artifact"], f"request source {key}")
        if field["topology_sha256"] != request["source"]["topology_sha256"]:
            raise MFEMViewerSamplingError(f"{key} is detached from source topology")
    a = request["source"]["magnetic_vector_potential"]
    b = request["source"]["magnetic_flux_density"]
    if (a["unit"], a["association"], a["basis_family"]) != (
        "T*m",
        "Nedelec-Hcurl-grid-function",
        "Nedelec",
    ):
        raise MFEMViewerSamplingError("authoritative A metadata changed")
    if (b["unit"], b["association"], b["basis_family"]) != (
        "T",
        "Raviart-Thomas-Hdiv-grid-function",
        "Raviart-Thomas",
    ):
        raise MFEMViewerSamplingError("authoritative B metadata changed")
    bias = request["state"]["bias"]
    if not math.isclose(
        _finite(bias["anode_v"], "anode bias")
        - _finite(bias["cathode_v"], "cathode bias"),
        _finite(bias["anode_minus_cathode_v"], "terminal bias"),
        rel_tol=0.0,
        abs_tol=1e-15,
    ):
        raise MFEMViewerSamplingError("request bias convention is inconsistent")
    if require_source_admission:
        combined_path = _resolve(
            root, request["source"]["combined_index"], "combined index"
        )
        magnetics, magnetics_path, state = _magnetics_source(
            root, combined_path, request["state"]["id"]
        )
        request_magnetics_path = _resolve(
            root, request["source"]["magnetics_index"], "magnetics index"
        )
        if (
            request_magnetics_path != magnetics_path
            or _sha256_file(magnetics_path)
            != request["source"]["magnetics_index"]["sha256"]
        ):
            raise MFEMViewerSamplingError("request magnetics index changed")
        if state["bias"] != request["state"]["bias"]:
            raise MFEMViewerSamplingError("request state bias differs from source")
        if (
            state["semiconductor_state_id"]
            != request["state"]["semiconductor_state_id"]
        ):
            raise MFEMViewerSamplingError(
                "request semiconductor state mapping differs from source"
            )
        expected_mesh_path = (
            magnetics_path.parent / magnetics["mesh"]["artifact"]["path"]
        ).resolve()
        request_mesh_path = _resolve(
            root, request["source"]["mesh"], "request MFEM mesh"
        )
        if (
            request_mesh_path != expected_mesh_path
            or request["source"]["mesh"]["sha256"]
            != magnetics["mesh"]["artifact"]["sha256"]
        ):
            raise MFEMViewerSamplingError("request MFEM mesh differs from source")
        for key in ("magnetic_vector_potential", "magnetic_flux_density"):
            request_field = request["source"][key]
            source_field = state["fields"][key]
            request_field_path = _resolve(
                root, request_field["artifact"], f"request {key} GridFunction"
            )
            expected_field_path = (
                magnetics_path.parent / source_field["analysis"]["path"]
            ).resolve()
            if (
                request_field_path != expected_field_path
                or request_field["artifact"]["sha256"]
                != source_field["analysis"]["sha256"]
            ):
                raise MFEMViewerSamplingError(
                    f"request {key} GridFunction differs from source"
                )
            expected_metadata = (
                source_field["unit"],
                source_field["association"],
                source_field["basis_family"],
                source_field["basis_order"],
                source_field["value_type"],
                source_field["component_names"],
            )
            observed_metadata = (
                request_field["unit"],
                request_field["association"],
                request_field["basis_family"],
                request_field["basis_order"],
                request_field["value_type"],
                request_field["component_names"],
            )
            if observed_metadata != expected_metadata:
                raise MFEMViewerSamplingError(f"request {key} metadata changed")
        expected = {
            "magnetics_validation_report_sha256": magnetics["validation"]["report"][
                "sha256"
            ],
            "current_transfer_report_sha256": magnetics["source"][
                "current_transfer_report"
            ]["sha256"],
            "current_field_sha256": magnetics["source"]["current_field"]["sha256"],
            "topology_sha256": magnetics["mesh"]["artifact"]["sha256"],
        }
        for key, value in expected.items():
            if request["source"][key] != value:
                raise MFEMViewerSamplingError(f"request source {key} changed")
    return request


def _write_checksums(directory: Path) -> None:
    paths = sorted(
        path
        for path in directory.iterdir()
        if path.is_file() and path.name != "SHA256SUMS"
    )
    (directory / "SHA256SUMS").write_text(
        "".join(f"{_sha256_file(path)}  {path.name}\n" for path in paths),
        encoding="utf-8",
    )


def record_sampling_failure(
    output_dir: Path,
    *,
    request_path: Path,
    reason: str,
    message: str,
    command: list[str],
    returncode: int | None,
    timed_out: bool,
) -> dict[str, Any]:
    """Retain a deterministic rejected package and never expose an index."""
    output_dir.mkdir(parents=True, exist_ok=True)
    index_path = request_path.parent / "mfem-viewer-sampling-index.json"
    if index_path.exists():
        index_path.unlink()
    partial = {
        path.name: _sha256_file(path)
        for path in sorted(output_dir.iterdir())
        if path.is_file() and path.name not in {"failure.json", "SHA256SUMS"}
    }
    request = load_json(request_path)
    failure = {
        "$schema": "schemas/mfem-viewer-sampling-failure.schema.json",
        "schema_version": "mfem-viewer-sampling-failure/v0",
        "status": "rejected",
        "claim_level": "no-browser-artifact",
        "request_sha256": _sha256_file(request_path),
        "reason": reason,
        "message": message,
        "returncode": returncode,
        "timed_out": timed_out,
        "timeout_s": request["runtime"]["timeout_s"],
        "command": command,
        "partial_artifacts": partial,
        "accepted_bundle_emitted": False,
    }
    _schema_validate(failure, FAILURE_SCHEMA_PATH, "sampling failure")
    write_json(output_dir / "failure.json", failure)
    _write_checksums(output_dir)
    return failure


def run_sampling(
    request_path: Path,
    *,
    sampler_executable: Path,
    output_dir: Path,
    index_path: Path,
) -> dict[str, Any]:
    """Run the already-built sampler once with the request's bounded policy."""
    request = validate_sampling_request(request_path, require_source_admission=True)
    if _sha256_file(sampler_executable) != request["runtime"]["executable_sha256"]:
        raise MFEMViewerSamplingError("sampler executable hash changed")
    validate_sampler_description(describe_sampler(sampler_executable))
    output_dir.mkdir(parents=True, exist_ok=True)
    if any(output_dir.iterdir()):
        raise MFEMViewerSamplingError("sampler output directory must be empty")
    root = request_path.parent.resolve()
    mesh = _resolve(root, request["source"]["mesh"], "authoritative mesh")
    a = _resolve(
        root,
        request["source"]["magnetic_vector_potential"]["artifact"],
        "authoritative A",
    )
    b = _resolve(
        root,
        request["source"]["magnetic_flux_density"]["artifact"],
        "authoritative B",
    )
    command = [
        str(sampler_executable),
        "--mesh",
        str(mesh),
        "--a-grid-function",
        str(a),
        "--b-grid-function",
        str(b),
        "--output-directory",
        str(output_dir),
    ]
    try:
        process = subprocess.run(
            command,
            check=False,
            capture_output=True,
            text=True,
            timeout=request["runtime"]["timeout_s"],
            env={**os.environ, "OMP_NUM_THREADS": "1"},
        )
    except subprocess.TimeoutExpired as error:
        (output_dir / "sampler.stdout.log").write_text(
            error.stdout or "", encoding="utf-8"
        )
        (output_dir / "sampler.stderr.log").write_text(
            error.stderr or "", encoding="utf-8"
        )
        record_sampling_failure(
            output_dir,
            request_path=request_path,
            reason="timeout",
            message="MFEM viewer sampler exceeded its frozen process timeout",
            command=command,
            returncode=None,
            timed_out=True,
        )
        raise MFEMViewerSamplingError("MFEM viewer sampler timed out") from error
    if process.returncode != 0:
        (output_dir / "sampler.stdout.log").write_text(process.stdout, encoding="utf-8")
        (output_dir / "sampler.stderr.log").write_text(process.stderr, encoding="utf-8")
        record_sampling_failure(
            output_dir,
            request_path=request_path,
            reason="nonzero-exit",
            message="MFEM viewer sampler returned nonzero",
            command=command,
            returncode=process.returncode,
            timed_out=False,
        )
        raise MFEMViewerSamplingError("MFEM viewer sampler returned nonzero")
    try:
        return finalize_sampling_bundle(
            request_path,
            output_dir=output_dir,
            index_path=index_path,
            require_source_admission=True,
        )
    except Exception as error:
        reason = (
            "missing-output"
            if any(not (output_dir / name).is_file() for name in OUTPUT_NAMES)
            else "invalid-output"
        )
        record_sampling_failure(
            output_dir,
            request_path=request_path,
            reason=reason,
            message=str(error),
            command=command,
            returncode=0,
            timed_out=False,
        )
        raise


def run_sampling_container(
    request_path: Path,
    *,
    image_tag: str,
    output_dir: Path,
    index_path: Path,
) -> dict[str, Any]:
    """Run the sampler in its exact re-inspected image with source mounts read-only."""
    request = validate_sampling_request(request_path, require_source_admission=True)
    image = inspect_sampler_image(image_tag)
    if image["image_id"] != request["runtime"]["sampler_image_id"]:
        raise MFEMViewerSamplingError("sampler image id changed after request creation")
    if image["executable_sha256"] != request["runtime"]["executable_sha256"]:
        raise MFEMViewerSamplingError(
            "sampler executable changed after request creation"
        )
    output_dir.mkdir(parents=True, exist_ok=True)
    if any(output_dir.iterdir()):
        raise MFEMViewerSamplingError("sampler output directory must be empty")
    root = request_path.parent.resolve()

    def mounted(reference: dict[str, Any]) -> str:
        _resolve(root, reference, "container source")
        return f"/work/artifacts/{reference['path']}"

    command = [
        "docker",
        "run",
        "--rm",
        "--network",
        "none",
        "--read-only",
        "--volume",
        f"{root}:/work/artifacts:ro",
        "--volume",
        f"{output_dir.resolve()}:/work/output:rw",
        "--env",
        "OMP_NUM_THREADS=1",
        image_tag,
        "mfem-viewer-sampler",
        "--mesh",
        mounted(request["source"]["mesh"]),
        "--a-grid-function",
        mounted(request["source"]["magnetic_vector_potential"]["artifact"]),
        "--b-grid-function",
        mounted(request["source"]["magnetic_flux_density"]["artifact"]),
        "--output-directory",
        "/work/output",
    ]
    try:
        process = subprocess.run(
            command,
            check=False,
            capture_output=True,
            text=True,
            timeout=request["runtime"]["timeout_s"],
        )
    except subprocess.TimeoutExpired as error:
        (output_dir / "sampler.stdout.log").write_text(
            error.stdout or "", encoding="utf-8"
        )
        (output_dir / "sampler.stderr.log").write_text(
            error.stderr or "", encoding="utf-8"
        )
        record_sampling_failure(
            output_dir,
            request_path=request_path,
            reason="timeout",
            message="containerized MFEM viewer sampler exceeded its frozen timeout",
            command=command,
            returncode=None,
            timed_out=True,
        )
        raise MFEMViewerSamplingError("MFEM viewer sampler timed out") from error
    if process.returncode != 0:
        (output_dir / "sampler.stdout.log").write_text(process.stdout, encoding="utf-8")
        (output_dir / "sampler.stderr.log").write_text(process.stderr, encoding="utf-8")
        record_sampling_failure(
            output_dir,
            request_path=request_path,
            reason="nonzero-exit",
            message="containerized MFEM viewer sampler returned nonzero",
            command=command,
            returncode=process.returncode,
            timed_out=False,
        )
        raise MFEMViewerSamplingError("MFEM viewer sampler returned nonzero")
    try:
        return finalize_sampling_bundle(
            request_path,
            output_dir=output_dir,
            index_path=index_path,
            require_source_admission=True,
        )
    except Exception as error:
        reason = (
            "missing-output"
            if any(not (output_dir / name).is_file() for name in OUTPUT_NAMES)
            else "invalid-output"
        )
        record_sampling_failure(
            output_dir,
            request_path=request_path,
            reason=reason,
            message=str(error),
            command=command,
            returncode=0,
            timed_out=False,
        )
        raise


def _require_size(path: Path, expected: int, label: str) -> None:
    if not path.is_file():
        raise MFEMViewerSamplingError(f"{label} is missing")
    if path.stat().st_size != expected:
        raise MFEMViewerSamplingError(
            f"{label} byte length is {path.stat().st_size}, expected {expected}"
        )


def _values(path: Path, code: str) -> Iterable[float | int]:
    item = struct.Struct("<" + code)
    with path.open("rb") as stream:
        while block := stream.read(item.size * 4096):
            if len(block) % item.size:
                raise MFEMViewerSamplingError(f"misaligned binary array: {path}")
            for (value,) in struct.iter_unpack("<" + code, block):
                yield value


def _float32_error(
    analysis_path: Path, render_path: Path, *, label: str
) -> tuple[float, float]:
    max_error = 0.0
    max_analysis = 0.0
    analysis_values = _values(analysis_path, "d")
    render_values = _values(render_path, "f")
    count = 0
    for analysis, render in zip(analysis_values, render_values, strict=True):
        analysis_value = _finite(analysis, f"{label} float64 value")
        render_value = _finite(render, f"{label} float32 value")
        try:
            expected_bytes = struct.pack("<f", analysis_value)
        except OverflowError as error:
            raise MFEMViewerSamplingError(
                f"{label} float64 value overflows float32"
            ) from error
        if struct.pack("<f", render_value) != expected_bytes:
            raise MFEMViewerSamplingError(
                f"{label} render value is not the exact float32 cast"
            )
        max_error = max(max_error, abs(analysis_value - render_value))
        max_analysis = max(max_analysis, abs(analysis_value))
        count += 1
    if count == 0:
        raise MFEMViewerSamplingError(f"{label} arrays are empty")
    return max_error, max_analysis


def _validate_arrays(
    output_dir: Path, observables: dict[str, Any], contract: dict[str, Any]
) -> dict[str, float]:
    nodes = observables["mesh"]["node_count"]
    cells = observables["mesh"]["cell_count"]
    expected_sizes = {
        "mesh.positions.f64le": nodes * 3 * 8,
        "mesh.positions.f32le": nodes * 3 * 4,
        "mesh.tetrahedra.u32le": cells * 4 * 4,
        "mesh.attributes.u32le": cells * 4,
        "mesh.cell-centers.f64le": cells * 3 * 8,
        "A.cells.f64le": cells * 3 * 8,
        "A.cells.f32le": cells * 3 * 4,
        "B.cells.f64le": cells * 3 * 8,
        "B.cells.f32le": cells * 3 * 4,
    }
    for name, expected in expected_sizes.items():
        _require_size(output_dir / name, expected, name)

    positions = list(_values(output_dir / "mesh.positions.f64le", "d"))
    if any(not math.isfinite(value) for value in positions):
        raise MFEMViewerSamplingError("mesh positions contain non-finite values")
    tetrahedra = list(_values(output_dir / "mesh.tetrahedra.u32le", "I"))
    for cell in range(cells):
        vertices = tetrahedra[4 * cell : 4 * cell + 4]
        if len(set(vertices)) != 4 or any(vertex >= nodes for vertex in vertices):
            raise MFEMViewerSamplingError("tetrahedral topology is invalid")
    attributes = list(_values(output_dir / "mesh.attributes.u32le", "I"))
    if any(attribute == 0 for attribute in attributes):
        raise MFEMViewerSamplingError("cell physical attribute is zero")
    centers = list(_values(output_dir / "mesh.cell-centers.f64le", "d"))
    center_error = 0.0
    for cell in range(cells):
        for component in range(3):
            expected = sum(
                positions[3 * tetrahedra[4 * cell + local] + component] / 4.0
                for local in range(4)
            )
            center_error = max(
                center_error, abs(expected - centers[3 * cell + component])
            )
    if center_error > contract["mesh_sampling"]["center_reconstruction_abs_m"]:
        raise MFEMViewerSamplingError("cell-centre reconstruction gate failed")

    position_abs_error, _ = _float32_error(
        output_dir / "mesh.positions.f64le",
        output_dir / "mesh.positions.f32le",
        label="mesh positions",
    )
    position_threshold = contract["render_error_budgets"]["positions_max_abs_m"]
    if position_abs_error > position_threshold:
        raise MFEMViewerSamplingError("position float32 error gate failed")
    field_relative_errors: dict[str, float] = {}
    field_threshold = contract["render_error_budgets"][
        "field_max_abs_over_global_abs_max"
    ]
    floor = contract["render_error_budgets"]["zero_denominator_floor"]
    for stem in ("A", "B"):
        error, scale = _float32_error(
            output_dir / f"{stem}.cells.f64le",
            output_dir / f"{stem}.cells.f32le",
            label=stem,
        )
        relative = error / max(scale, floor)
        if relative > field_threshold:
            raise MFEMViewerSamplingError(f"{stem} float32 error gate failed")
        field_relative_errors[stem] = relative
    return {
        "center_abs_m": center_error,
        "position_abs_m": position_abs_error,
        "A_relative": field_relative_errors["A"],
        "B_relative": field_relative_errors["B"],
    }


def _array_artifact(
    root: Path,
    path: Path,
    *,
    dtype: str,
    shape: list[int],
    association: str,
    unit: str,
) -> dict[str, Any]:
    return {
        **_artifact(root, path, "application/octet-stream"),
        "dtype": dtype,
        "byte_order": "little-endian",
        "shape": shape,
        "association": association,
        "unit": unit,
    }


def _derived_field(
    root: Path,
    output_dir: Path,
    request: dict[str, Any],
    *,
    key: str,
    stem: str,
    cells: int,
    relative_error: float,
    threshold: float,
) -> dict[str, Any]:
    source = request["source"][key]
    meaning = (
        "magnetic vector potential sampled inside each tetrahedron"
        if key == "magnetic_vector_potential"
        else "magnetic flux density sampled inside each tetrahedron"
    )
    return {
        "name": key,
        "meaning": meaning,
        "unit": source["unit"],
        "source_association": source["association"],
        "source_basis_family": source["basis_family"],
        "source_basis_order": source["basis_order"],
        "browser_association": "cell",
        "component_names": ["x", "y", "z"],
        "sample_operation": (
            "MFEM-GridFunction-GetVectorValue-at-reference-tetrahedron-barycentre"
        ),
        "analysis": _array_artifact(
            root,
            output_dir / f"{stem}.cells.f64le",
            dtype="float64",
            shape=[cells, 3],
            association="cell",
            unit=source["unit"],
        ),
        "render": _array_artifact(
            root,
            output_dir / f"{stem}.cells.f32le",
            dtype="float32",
            shape=[cells, 3],
            association="cell",
            unit=source["unit"],
        ),
        "render_error": {
            "metric": "max-abs-error-over-global-max-abs-analysis",
            "observed": relative_error,
            "threshold": threshold,
            "passed": True,
        },
        "topology_sha256": request["source"]["topology_sha256"],
    }


def finalize_sampling_bundle(
    request_path: Path,
    *,
    output_dir: Path,
    index_path: Path,
    require_source_admission: bool = True,
) -> dict[str, Any]:
    """Validate sampler output and emit a derived index only after all gates pass."""
    if index_path.parent.resolve() != request_path.parent.resolve():
        raise MFEMViewerSamplingError("sampling index must be at artifact root")
    if index_path.name != "mfem-viewer-sampling-index.json":
        raise MFEMViewerSamplingError("sampling index name is frozen")
    request = validate_sampling_request(
        request_path, require_source_admission=require_source_admission
    )
    missing = [name for name in OUTPUT_NAMES if not (output_dir / name).is_file()]
    if missing:
        raise MFEMViewerSamplingError(f"sampler output is incomplete: {missing}")
    observables_path = output_dir / "sampler-observables.json"
    observables = load_json(observables_path)
    _schema_validate(observables, OBSERVABLES_SCHEMA_PATH, "sampler observables")
    contract = load_sampling_contract()
    if (
        observables["adapter_source_sha256"]
        != request["runtime"]["adapter_source_sha256"]
    ):
        raise MFEMViewerSamplingError("sampler observables source hash changed")
    if not observables["mfem"]["version"].startswith("4.9"):
        raise MFEMViewerSamplingError("sampler did not use MFEM 4.9")
    cells = observables["mesh"]["cell_count"]
    nodes = observables["mesh"]["node_count"]
    for key, prefix in (
        ("magnetic_vector_potential", "ND_"),
        ("magnetic_flux_density", "RT_"),
    ):
        field = observables["fields"][key]
        if field["sample_count"] != cells:
            raise MFEMViewerSamplingError(f"{key} sample count changed")
        if not field["finite_element_collection"].startswith(prefix):
            raise MFEMViewerSamplingError(f"{key} MFEM FE family changed")
    errors = _validate_arrays(output_dir, observables, contract)
    root = request_path.parent.resolve()
    field_threshold = contract["render_error_budgets"][
        "field_max_abs_over_global_abs_max"
    ]
    position_threshold = contract["render_error_budgets"]["positions_max_abs_m"]
    source = request["source"]
    bundle_status = (
        "accepted-derived-browser-samples"
        if require_source_admission
        else "synthetic-control-only"
    )
    claim_level = (
        "sampling-and-float-conversion-integrity-only"
        if require_source_admission
        else "no-physics-synthetic-sampling-control"
    )
    validation_status = (
        "accepted-derived" if require_source_admission else "characterized-control"
    )
    index = {
        "$schema": "schemas/mfem-viewer-sampling-bundle.schema.json",
        "schema_version": "mfem-viewer-sampling-bundle/v0",
        "id": request["id"],
        "status": bundle_status,
        "claim_level": claim_level,
        "contract": {
            **request["contract"],
            "media_type": "application/json",
        },
        "source": {
            "request": _artifact(root, request_path, "application/json"),
            "combined_index": {
                **source["combined_index"],
                "media_type": "application/json",
            },
            "magnetics_index": {
                **source["magnetics_index"],
                "media_type": "application/json",
            },
            "magnetics_validation_report_sha256": source[
                "magnetics_validation_report_sha256"
            ],
            "current_transfer_report_sha256": source["current_transfer_report_sha256"],
            "current_field_sha256": source["current_field_sha256"],
            "state_id": request["state"]["id"],
            "topology_sha256": source["topology_sha256"],
        },
        "state": request["state"],
        "coordinate_frame": contract["coordinate_frame"],
        "runtime": {
            key: value
            for key, value in request["runtime"].items()
            if key != "timeout_s"
        },
        "authoritative": {
            "mesh": {**source["mesh"], "media_type": "text/plain"},
            "magnetic_vector_potential": {
                **source["magnetic_vector_potential"],
                "artifact": {
                    **source["magnetic_vector_potential"]["artifact"],
                    "media_type": "text/plain",
                },
            },
            "magnetic_flux_density": {
                **source["magnetic_flux_density"],
                "artifact": {
                    **source["magnetic_flux_density"]["artifact"],
                    "media_type": "text/plain",
                },
            },
            "policy": "native-MFEM-mesh-and-GridFunctions-remain-authoritative",
        },
        "browser_mesh": {
            "dimension": 3,
            "element": "tetrahedron",
            "node_count": nodes,
            "cell_count": cells,
            "positions_analysis": _array_artifact(
                root,
                output_dir / "mesh.positions.f64le",
                dtype="float64",
                shape=[nodes, 3],
                association="node",
                unit="m",
            ),
            "positions_render": _array_artifact(
                root,
                output_dir / "mesh.positions.f32le",
                dtype="float32",
                shape=[nodes, 3],
                association="node",
                unit="m",
            ),
            "tetrahedra": _array_artifact(
                root,
                output_dir / "mesh.tetrahedra.u32le",
                dtype="uint32",
                shape=[cells, 4],
                association="cell",
                unit="1",
            ),
            "cell_attributes": _array_artifact(
                root,
                output_dir / "mesh.attributes.u32le",
                dtype="uint32",
                shape=[cells],
                association="cell",
                unit="1",
            ),
            "cell_centers_analysis": _array_artifact(
                root,
                output_dir / "mesh.cell-centers.f64le",
                dtype="float64",
                shape=[cells, 3],
                association="cell",
                unit="m",
            ),
            "render_error": {
                "metric": "max-abs-m",
                "observed": errors["position_abs_m"],
                "threshold": position_threshold,
                "passed": True,
            },
        },
        "fields": {
            "magnetic_vector_potential": _derived_field(
                root,
                output_dir,
                request,
                key="magnetic_vector_potential",
                stem="A",
                cells=cells,
                relative_error=errors["A_relative"],
                threshold=field_threshold,
            ),
            "magnetic_flux_density": _derived_field(
                root,
                output_dir,
                request,
                key="magnetic_flux_density",
                stem="B",
                cells=cells,
                relative_error=errors["B_relative"],
                threshold=field_threshold,
            ),
        },
        "loading_policy": {
            "verify_sha256_before_use": True,
            "load_index_before_binary_data": True,
            "analysis_probes_float64": True,
            "render_values_float32": True,
            "analysis_values_authoritative_over_render_values": True,
        },
        "rendering_policy": {
            "mesh_faithful_cell_samples": True,
            "renderer_may_repair": False,
            "field_lines_available": False,
            "streamline_generation": "forbidden-no-validated-integrator",
        },
        "validation": {
            "status": validation_status,
            "gates": [{"id": gate_id, "passed": True} for gate_id in _GATE_IDS],
            "observables": _artifact(root, observables_path, "application/json"),
        },
        "limitations": [
            "This bundle accepts only sampling and float-conversion integrity; "
            "the upstream magnetics report owns the physics claim.",
            "A and B remain native MFEM H(curl)/H(div) GridFunctions; "
            "cell-centre values are derived presentation/probe samples.",
            "Float32 arrays are render-only; float64 analysis values are used "
            "for numeric probes.",
            "No streamline or field-line artifact is present or implied.",
        ],
    }
    _schema_validate(index, BUNDLE_SCHEMA_PATH, "viewer-sampling bundle")
    write_json(index_path, index)
    validate_sampling_bundle(
        index_path, require_source_admission=require_source_admission
    )
    return index


def _expected_array_bytes(reference: dict[str, Any]) -> int:
    widths = {"float64": 8, "float32": 4, "uint32": 4}
    count = math.prod(reference["shape"])
    return count * widths[reference["dtype"]]


def validate_sampling_bundle(
    index_path: Path, *, require_source_admission: bool = True
) -> dict[str, Any]:
    """Recompute hashes, cardinalities, topology, samples, and render errors."""
    index = load_json(index_path)
    _schema_validate(index, BUNDLE_SCHEMA_PATH, "viewer-sampling bundle")
    expected_status = (
        "accepted-derived-browser-samples"
        if require_source_admission
        else "synthetic-control-only"
    )
    if index["status"] != expected_status:
        raise MFEMViewerSamplingError("sampling bundle admission status changed")
    root = index_path.parent.resolve()
    request_path = _resolve(root, index["source"]["request"], "sampling request")
    request = validate_sampling_request(
        request_path, require_source_admission=require_source_admission
    )
    if index["source"]["state_id"] != request["state"]["id"]:
        raise MFEMViewerSamplingError("bundle state changed")
    if index["state"] != request["state"]:
        raise MFEMViewerSamplingError("bundle state metadata changed")
    if {
        key: value for key, value in index["contract"].items() if key != "media_type"
    } != request["contract"]:
        raise MFEMViewerSamplingError("bundle sampling contract reference changed")
    for key in ("combined_index", "magnetics_index"):
        if {
            name: value
            for name, value in index["source"][key].items()
            if name != "media_type"
        } != request["source"][key]:
            raise MFEMViewerSamplingError(f"bundle source {key} reference changed")
    expected_runtime = {
        key: value for key, value in request["runtime"].items() if key != "timeout_s"
    }
    if index["runtime"] != expected_runtime:
        raise MFEMViewerSamplingError("bundle runtime provenance changed")
    contract = load_sampling_contract()
    if index["coordinate_frame"] != contract["coordinate_frame"]:
        raise MFEMViewerSamplingError("bundle SI coordinate frame changed")
    for key in (
        "magnetics_validation_report_sha256",
        "current_transfer_report_sha256",
        "current_field_sha256",
        "topology_sha256",
    ):
        if index["source"][key] != request["source"][key]:
            raise MFEMViewerSamplingError(f"bundle source {key} changed")
    for key in ("contract",):
        _resolve(root, index[key], f"bundle {key}")
    for key in ("combined_index", "magnetics_index"):
        _resolve(root, index["source"][key], f"bundle source {key}")
    _resolve(root, index["authoritative"]["mesh"], "authoritative mesh")
    if {
        key: value
        for key, value in index["authoritative"]["mesh"].items()
        if key != "media_type"
    } != request["source"]["mesh"]:
        raise MFEMViewerSamplingError("authoritative mesh reference changed")
    for key in ("magnetic_vector_potential", "magnetic_flux_density"):
        field = index["authoritative"][key]
        _resolve(root, field["artifact"], f"authoritative {key}")
        request_field = request["source"][key]
        if {
            name: value
            for name, value in field["artifact"].items()
            if name != "media_type"
        } != request_field["artifact"]:
            raise MFEMViewerSamplingError(f"authoritative {key} artifact changed")
        for metadata in (
            "unit",
            "association",
            "basis_family",
            "basis_order",
            "value_type",
            "component_names",
            "topology_sha256",
        ):
            if field[metadata] != request_field[metadata]:
                raise MFEMViewerSamplingError(f"authoritative {key} {metadata} changed")

    mesh = index["browser_mesh"]
    nodes = mesh["node_count"]
    cells = mesh["cell_count"]
    expected_arrays = {
        "positions_analysis": ("float64", [nodes, 3], "node", "m"),
        "positions_render": ("float32", [nodes, 3], "node", "m"),
        "tetrahedra": ("uint32", [cells, 4], "cell", "1"),
        "cell_attributes": ("uint32", [cells], "cell", "1"),
        "cell_centers_analysis": ("float64", [cells, 3], "cell", "m"),
    }
    array_references = []
    for key, expected in expected_arrays.items():
        reference = mesh[key]
        observed = (
            reference["dtype"],
            reference["shape"],
            reference["association"],
            reference["unit"],
        )
        if observed != expected:
            raise MFEMViewerSamplingError(f"browser mesh {key} metadata changed")
        array_references.append(reference)
    for field in index["fields"].values():
        array_references.extend([field["analysis"], field["render"]])
    for reference in array_references:
        path = _resolve(root, reference, f"browser array {reference['path']}")
        if reference["byte_length"] != _expected_array_bytes(reference):
            raise MFEMViewerSamplingError(f"array shape/byte mismatch: {path}")
    observables_path = _resolve(
        root, index["validation"]["observables"], "sampler observables"
    )
    observables = load_json(observables_path)
    _schema_validate(observables, OBSERVABLES_SCHEMA_PATH, "sampler observables")
    output_dir = observables_path.parent
    errors = _validate_arrays(output_dir, observables, contract)
    if mesh["node_count"] != observables["mesh"]["node_count"]:
        raise MFEMViewerSamplingError("browser node count changed")
    if mesh["cell_count"] != observables["mesh"]["cell_count"]:
        raise MFEMViewerSamplingError("browser cell count changed")
    field_threshold = contract["render_error_budgets"][
        "field_max_abs_over_global_abs_max"
    ]
    for key, source_key in (
        ("magnetic_vector_potential", "magnetic_vector_potential"),
        ("magnetic_flux_density", "magnetic_flux_density"),
    ):
        field = index["fields"][key]
        source_field = request["source"][source_key]
        expected_source = (
            source_field["unit"],
            source_field["association"],
            source_field["basis_family"],
            source_field["basis_order"],
        )
        observed_source = (
            field["unit"],
            field["source_association"],
            field["source_basis_family"],
            field["source_basis_order"],
        )
        if observed_source != expected_source:
            raise MFEMViewerSamplingError(f"derived {key} source metadata changed")
        if field["topology_sha256"] != request["source"]["topology_sha256"]:
            raise MFEMViewerSamplingError(f"derived {key} topology changed")
        for layer, dtype in (("analysis", "float64"), ("render", "float32")):
            reference = field[layer]
            expected = (dtype, [cells, 3], "cell", source_field["unit"])
            observed = (
                reference["dtype"],
                reference["shape"],
                reference["association"],
                reference["unit"],
            )
            if observed != expected:
                raise MFEMViewerSamplingError(f"derived {key} {layer} metadata changed")
        if field["render_error"]["threshold"] != field_threshold:
            raise MFEMViewerSamplingError(f"derived {key} error threshold changed")
    if (
        mesh["render_error"]["threshold"]
        != contract["render_error_budgets"]["positions_max_abs_m"]
    ):
        raise MFEMViewerSamplingError("position error threshold changed")
    declared = {
        "position": mesh["render_error"]["observed"],
        "A": index["fields"]["magnetic_vector_potential"]["render_error"]["observed"],
        "B": index["fields"]["magnetic_flux_density"]["render_error"]["observed"],
    }
    recomputed = {
        "position": errors["position_abs_m"],
        "A": errors["A_relative"],
        "B": errors["B_relative"],
    }
    if declared != recomputed:
        raise MFEMViewerSamplingError("declared float32 error metrics changed")
    if [gate["id"] for gate in index["validation"]["gates"]] != _GATE_IDS:
        raise MFEMViewerSamplingError("sampling gate identity/order changed")
    if index["rendering_policy"] != {
        "mesh_faithful_cell_samples": True,
        "renderer_may_repair": False,
        "field_lines_available": False,
        "streamline_generation": "forbidden-no-validated-integrator",
    }:
        raise MFEMViewerSamplingError("rendering policy changed")
    return index


def _main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    preflight = subparsers.add_parser("preflight")
    preflight.add_argument("--sampler-executable", type=Path, required=True)
    image_preflight = subparsers.add_parser("preflight-image")
    image_preflight.add_argument("--image-tag", required=True)
    validate = subparsers.add_parser("validate")
    validate.add_argument("--index", type=Path, required=True)
    args = parser.parse_args()
    if args.command == "preflight":
        print(json.dumps(describe_sampler(args.sampler_executable), sort_keys=True))
    elif args.command == "preflight-image":
        print(json.dumps(inspect_sampler_image(args.image_tag), sort_keys=True))
    else:
        result = validate_sampling_bundle(args.index)
        print(json.dumps({"status": result["status"], "id": result["id"]}))


if __name__ == "__main__":
    _main()
