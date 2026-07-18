"""Fail-closed invocation seam for MFEM's closed-circuit H(div) transfer.

The project code in this module checks identities, units, hashes, admission, and
reported invariants.  It does not assemble a finite-element operator.  The
companion C++ adapter delegates the RT/L2 spaces, mixed forms, submesh transfer,
Krylov solve, and preconditioning to MFEM 4.9 and Hypre.
"""

from __future__ import annotations

import argparse
import copy
import hashlib
import math
import os
import subprocess
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator
from jsonschema.exceptions import ValidationError

from .current_transfer import (
    DEFAULT_CONTRACT_PATH,
    CurrentTransferContractError,
    Direct3DAdmission,
    admit_direct_3d_source,
    load_current_transfer_contract,
    validate_current_transfer_report,
    validate_interface_flux_evidence,
    validate_synthetic_control_fixture,
)
from .io import load_json, write_json

ROOT = Path(__file__).resolve().parents[2]
INPUT_SCHEMA_PATH = ROOT / "schemas" / "mfem-current-transfer-input.schema.json"
METRICS_SCHEMA_PATH = (
    ROOT / "schemas" / "mfem-current-transfer-solver-metrics.schema.json"
)
OBSERVABLES_SCHEMA_PATH = (
    ROOT / "schemas" / "mfem-current-transfer-solver-observables.schema.json"
)
MESH_SCHEMA_PATH = ROOT / "schemas" / "closed-circuit-mesh-manifest.schema.json"
MESH_SPEC_PATH = ROOT / "benchmarks" / "pn-junction-closed-circuit-mesh-v0.json"
ADAPTER_SOURCE_PATH = ROOT / "magnetics" / "closed_circuit_transfer_adapter.cpp"
CONTROL_INPUT_PATH = (
    ROOT / "tests" / "fixtures" / "closed-circuit-mfem-transfer-preflight-control.json"
)
MFEM_COMMIT = "d9d6526cc1749980a2ba1da16e2c1ca1e07d82ec"
_ZERO_SHA256 = "0" * 64
_FROZEN_FORMULATION = (
    "minimum-L2 mixed Darcy extension on the MFEM metal ParSubMesh; prescribed "
    "terminal normal trace; zero conductor-air normal trace; weak zero "
    "divergence; admitted uniform semiconductor field; ParSubMesh transfer into "
    "one parent Raviart-Thomas GridFunction"
)
_FROZEN_PRESSURE_GAUGE = (
    "MFEM OrthoSolver zero-sum projection on the pressure-Schur preconditioner; "
    "compatible singular mixed system starts from zero"
)
_FROZEN_DIVERGENCE_DEFINITION = (
    "Euclidean norm of the assembled parent L2 weak-divergence vector divided "
    "by max(abs(I_cycle),1e-30 A)"
)


class MFEMCurrentTransferError(ValueError):
    """The transfer input, process evidence, or raw solver metrics are invalid."""


@dataclass(frozen=True)
class PreparedMFEMTransfer:
    """A hash-checked input manifest and its resolved artifacts."""

    root: Path
    manifest_path: Path
    manifest_sha256: str
    manifest: dict[str, Any]
    contract: dict[str, Any]
    mesh_manifest: dict[str, Any]
    mesh_path: Path
    source_path: Path
    source_admission: Direct3DAdmission | None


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
        raise MFEMCurrentTransferError(
            f"{label} schema violation at {location or '<root>'}: {error.message}"
        ) from error


def _finite(value: Any, label: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise MFEMCurrentTransferError(f"{label} must be numeric")
    result = float(value)
    if not math.isfinite(result):
        raise MFEMCurrentTransferError(f"{label} must be finite")
    return result


def _resolve_artifact(root: Path, reference: dict[str, str], label: str) -> Path:
    relative = Path(reference["path"])
    if relative.is_absolute() or ".." in relative.parts:
        raise MFEMCurrentTransferError(f"{label} path is not relocatable")
    path = (root / relative).resolve()
    try:
        path.relative_to(root.resolve())
    except ValueError as error:
        raise MFEMCurrentTransferError(f"{label} path escapes its root") from error
    if not path.is_file():
        raise MFEMCurrentTransferError(f"{label} is absent: {path}")
    if _sha256_file(path) != reference["sha256"]:
        raise MFEMCurrentTransferError(f"{label} hash mismatch")
    return path


def _expected_tag_maps() -> tuple[dict[str, int], dict[str, int], int, int, int]:
    spec = load_json(MESH_SPEC_PATH)
    groups = spec["physical_groups"]
    regions = {item["owner_id"]: item["tag"] for item in groups["conductor_volumes"]}
    interfaces = {item["owner_id"]: item["tag"] for item in groups["interfaces"]}
    return (
        regions,
        interfaces,
        groups["conductor_exterior"]["tag"],
        groups["air_volume"]["tag"],
        groups["air_outer_boundary"]["tag"],
    )


def _check_mesh(
    root: Path, manifest: dict[str, Any], contract: dict[str, Any]
) -> tuple[dict[str, Any], Path]:
    mesh_input = manifest["mesh"]
    mesh_manifest_path = _resolve_artifact(
        root, mesh_input["manifest"], "closed-circuit mesh manifest"
    )
    mesh_manifest = load_json(mesh_manifest_path)
    _schema_validate(mesh_manifest, MESH_SCHEMA_PATH, "closed-circuit mesh manifest")
    if mesh_manifest["status"] != "topology-compatible" or any(
        mesh_manifest["claims"].values()
    ):
        raise MFEMCurrentTransferError(
            "the admitted mesh must remain topology-only before this solve"
        )
    if mesh_manifest["geometry_contract"]["sha256"] != _sha256_file(
        DEFAULT_CONTRACT_PATH
    ):
        raise MFEMCurrentTransferError("mesh and transfer contracts are detached")
    if mesh_manifest["geometry_contract"]["id"] != contract["id"]:
        raise MFEMCurrentTransferError("mesh names a different transfer contract")
    if mesh_manifest["domain"]["id"] != mesh_input["domain_id"]:
        raise MFEMCurrentTransferError("mesh domain id changed")
    if mesh_manifest["hashes"]["topology_sha256"] != mesh_input["topology_sha256"]:
        raise MFEMCurrentTransferError("mesh topology hash changed")

    mesh_path = _resolve_artifact(root, mesh_input["artifact"], "closed-circuit mesh")
    if mesh_manifest["hashes"]["msh_sha256"] != mesh_input["artifact"]["sha256"]:
        raise MFEMCurrentTransferError("mesh bytes differ from the topology manifest")
    region_tags, interface_tags, exterior_tag, air_tag, air_outer_tag = (
        _expected_tag_maps()
    )
    if mesh_input["region_physical_tags"] != region_tags:
        raise MFEMCurrentTransferError("conductor physical-tag map changed")
    if mesh_input["interface_physical_tags"] != interface_tags:
        raise MFEMCurrentTransferError("interface physical-tag map changed")
    if mesh_input["conductor_exterior_physical_tag"] != exterior_tag:
        raise MFEMCurrentTransferError("conductor-air boundary tag changed")
    if mesh_input["air_volume_physical_tag"] != air_tag:
        raise MFEMCurrentTransferError("air volume tag changed")
    if mesh_input["air_outer_physical_tag"] != air_outer_tag:
        raise MFEMCurrentTransferError("outer-air boundary tag changed")
    for entity_id, physical_tag in {**region_tags, **interface_tags}.items():
        expected = next(
            (
                group
                for name, group in mesh_manifest["physical_groups"].items()
                if group["tag"] == physical_tag
            ),
            None,
        )
        if expected is None:
            raise MFEMCurrentTransferError(
                f"mesh manifest lacks physical tag {physical_tag} for {entity_id}"
            )
    return mesh_manifest, mesh_path


def _compare_source_numbers(
    source: dict[str, Any], admission: Direct3DAdmission
) -> None:
    terminals = source["terminal_current_density_a_per_m2"]
    expected = {
        "anode terminal current density": (
            terminals["anode"],
            admission.anode_contact_current_density_a_per_m2,
        ),
        "cathode terminal current density": (
            terminals["cathode"],
            admission.cathode_contact_current_density_a_per_m2,
        ),
        "axis current density": (
            source["axis_current_density_a_per_m2"],
            admission.axis_current_density_a_per_m2,
        ),
        "cycle current": (source["cycle_current_a"], admission.cycle_current_a),
        "terminal balance": (
            source["diagnostics"]["terminal_balance_relative"],
            admission.terminal_balance_relative,
        ),
        "current uniformity": (
            source["diagnostics"]["current_uniformity_relative"],
            admission.current_uniformity_relative,
        ),
        "transverse component": (
            source["diagnostics"]["transverse_component_relative"],
            admission.transverse_component_relative,
        ),
    }
    for label, (observed, admitted) in expected.items():
        if _finite(observed, label) != admitted:
            raise MFEMCurrentTransferError(f"{label} differs from source admission")


def _check_source(
    root: Path, manifest: dict[str, Any], contract: dict[str, Any]
) -> tuple[Path, Direct3DAdmission | None]:
    source = manifest["source"]
    source_path = _resolve_artifact(root, source["artifact"], "current source")
    axis = (
        _finite(source["terminal_current_density_a_per_m2"]["anode"], "anode")
        - _finite(source["terminal_current_density_a_per_m2"]["cathode"], "cathode")
    ) / 2.0
    if source["axis_current_density_a_per_m2"] != axis:
        raise MFEMCurrentTransferError("axis-current formula changed")
    cycle = axis * contract["geometry"]["conductor_cross_section"]["area_m2"]
    if source["cycle_current_a"] != cycle:
        raise MFEMCurrentTransferError("SI cycle-current formula changed")
    if abs(cycle) < contract["acceptance"]["minimum_nonzero_current_a"]:
        raise MFEMCurrentTransferError("cycle current is below the nonzero floor")

    if source["kind"] == "synthetic-unit-current-control":
        if source["artifact"]["path"] != contract["control_fixture"]["path"]:
            raise MFEMCurrentTransferError("an arbitrary synthetic source is forbidden")
        if source["artifact"]["sha256"] != contract["control_fixture"]["sha256"]:
            raise MFEMCurrentTransferError("synthetic source hash changed")
        try:
            validate_synthetic_control_fixture(contract, root=root)
        except CurrentTransferContractError as error:
            raise MFEMCurrentTransferError(str(error)) from error
        if manifest["activation_allowed"] or manifest["status"] != (
            "preflight-control-only"
        ):
            raise MFEMCurrentTransferError("synthetic control cannot activate a solve")
        if source["state_id"] != "synthetic-control-no-semiconductor-state":
            raise MFEMCurrentTransferError("synthetic control cannot claim a state")
        if any(source["diagnostics"].values()) or cycle != 1.0:
            raise MFEMCurrentTransferError("synthetic control values changed")
        return source_path, None

    if not manifest["activation_allowed"] or manifest["status"] != "ready-to-solve":
        raise MFEMCurrentTransferError("physical source is not explicitly activated")
    try:
        admission = admit_direct_3d_source(
            contract,
            index_path=source_path,
            expected_sha256=source["artifact"]["sha256"],
            state_id=source["state_id"],
        )
    except CurrentTransferContractError as error:
        raise MFEMCurrentTransferError(str(error)) from error
    _compare_source_numbers(source, admission)
    index = load_json(source_path)
    validation = source["validation_report"]
    chunk = source["state_analysis_chunk"]
    if validation["sha256"] != index["validation"]["report_sha256"]:
        raise MFEMCurrentTransferError("source validation report hash changed")
    if chunk["sha256"] != admission.state_analysis_chunk_sha256:
        raise MFEMCurrentTransferError("selected source analysis chunk hash changed")
    _resolve_artifact(root, validation, "source validation report")
    _resolve_artifact(root, chunk, "selected source analysis chunk")
    return source_path, admission


def _check_transfer_policy(manifest: dict[str, Any], contract: dict[str, Any]) -> None:
    transfer = manifest["transfer"]
    if (
        transfer["version"]
        != contract["integrations"]["current_transfer"]["required_version"]
    ):
        raise MFEMCurrentTransferError("MFEM version changed")
    if transfer["commit"] != MFEM_COMMIT:
        raise MFEMCurrentTransferError("MFEM source commit changed")
    if transfer["formulation"] != _FROZEN_FORMULATION:
        raise MFEMCurrentTransferError("mixed-transfer formulation changed")
    if transfer["pressure_gauge"] != _FROZEN_PRESSURE_GAUGE:
        raise MFEMCurrentTransferError("pressure gauge changed")
    if transfer["weak_divergence_definition"] != _FROZEN_DIVERGENCE_DEFINITION:
        raise MFEMCurrentTransferError("weak-divergence norm changed")
    if transfer["current_space"]["order"] != transfer["multiplier_space"]["order"]:
        raise MFEMCurrentTransferError("the frozen RT/L2 exact-sequence order changed")
    if (
        transfer["current_space"]["order"]
        != manifest["outputs"]["field_contract"]["basis_order"]
    ):
        raise MFEMCurrentTransferError("input and output RT orders differ")
    region_cycle = contract["topology"]["ordered_region_cycle"]
    if transfer["metal_region_ids"] != [
        region_id for region_id in region_cycle if region_id != "semiconductor"
    ]:
        raise MFEMCurrentTransferError("metal submesh ownership changed")
    if transfer["project_owned_numerical_core"]:
        raise MFEMCurrentTransferError("project-owned transfer numerics are forbidden")
    adapter_path = _resolve_artifact(
        ROOT, transfer["adapter_source"], "MFEM transfer adapter source"
    )
    if adapter_path != ADAPTER_SOURCE_PATH.resolve():
        raise MFEMCurrentTransferError("an unpinned transfer adapter was selected")


def load_mfem_transfer_input(
    manifest_path: Path, *, root: Path = ROOT
) -> PreparedMFEMTransfer:
    """Validate a no-solve control or an admitted production launch manifest."""
    path = manifest_path.resolve()
    try:
        path.relative_to(root.resolve())
    except ValueError as error:
        raise MFEMCurrentTransferError(
            "input manifest escapes its artifact root"
        ) from error
    manifest = load_json(path)
    _schema_validate(manifest, INPUT_SCHEMA_PATH, "MFEM transfer input")
    contract_path = _resolve_artifact(
        root, manifest["contract"]["artifact"], "contract"
    )
    if _sha256_file(contract_path) != _sha256_file(DEFAULT_CONTRACT_PATH):
        raise MFEMCurrentTransferError("MFEM input does not use the pinned contract")
    contract = load_current_transfer_contract(contract_path)
    mesh_manifest, mesh_path = _check_mesh(root, manifest, contract)
    source_path, admission = _check_source(root, manifest, contract)
    _check_transfer_policy(manifest, contract)
    if any(manifest["claims"].values()):
        raise MFEMCurrentTransferError("an input manifest cannot claim solved physics")
    return PreparedMFEMTransfer(
        root=root.resolve(),
        manifest_path=path,
        manifest_sha256=_sha256_file(path),
        manifest=manifest,
        contract=contract,
        mesh_manifest=mesh_manifest,
        mesh_path=mesh_path,
        source_path=source_path,
        source_admission=admission,
    )


def _root_relative_artifact(root: Path, path: Path) -> dict[str, str]:
    resolved = path.resolve()
    try:
        relative = resolved.relative_to(root.resolve())
    except ValueError as error:
        raise MFEMCurrentTransferError(
            "production artifacts must share one relocatable root"
        ) from error
    if not resolved.is_file():
        raise MFEMCurrentTransferError(f"production artifact is absent: {resolved}")
    return {"path": relative.as_posix(), "sha256": _sha256_file(resolved)}


def build_production_input_manifest(
    *,
    source_index_path: Path,
    expected_source_sha256: str,
    state_id: str,
    output_path: Path,
    root: Path = ROOT,
) -> PreparedMFEMTransfer:
    """Materialize the solve input only from a fully admitted direct-3D state."""
    contract = load_current_transfer_contract()
    try:
        admission = admit_direct_3d_source(
            contract,
            index_path=source_index_path,
            expected_sha256=expected_source_sha256,
            state_id=state_id,
        )
    except CurrentTransferContractError as error:
        raise MFEMCurrentTransferError(str(error)) from error
    index = load_json(source_index_path)
    state = next(item for item in index["states"] if item["id"] == state_id)
    report_path = source_index_path.parent / index["validation"]["report_path"]
    chunk_path = source_index_path.parent / state["analysis_chunk"]["path"]
    template = load_json(CONTROL_INPUT_PATH)
    manifest = copy.deepcopy(template)
    manifest["id"] = f"closed-circuit-mfem-transfer-{state_id}"
    manifest["status"] = "ready-to-solve"
    manifest["activation_allowed"] = True
    manifest["source"] = {
        "kind": "accepted-direct-3d-semiconductor",
        "artifact": _root_relative_artifact(root, source_index_path),
        "validation_report": _root_relative_artifact(root, report_path),
        "state_analysis_chunk": _root_relative_artifact(root, chunk_path),
        "state_id": state_id,
        "terminal_current_density_a_per_m2": {
            "anode": admission.anode_contact_current_density_a_per_m2,
            "cathode": admission.cathode_contact_current_density_a_per_m2,
            "unit": "A/m^2",
        },
        "diagnostics": {
            "terminal_balance_relative": admission.terminal_balance_relative,
            "current_uniformity_relative": admission.current_uniformity_relative,
            "transverse_component_relative": admission.transverse_component_relative,
        },
        "axis_current_density_a_per_m2": admission.axis_current_density_a_per_m2,
        "cycle_current_a": admission.cycle_current_a,
        "unit_policy": {
            "coordinate": "m",
            "current_density": "A/m^2",
            "integrated_current": "A",
            "project_to_mfem_factor": 1.0,
        },
    }
    manifest["limitations"] = [
        "This input activates only one admitted non-equilibrium direct-3D "
        "full-face symmetry state.",
        "The input itself is not an H(div) field, accepted transfer, or magnetic "
        "field.",
        "Acceptance still requires fresh MFEM solve, interface, exterior-flux, "
        "weak-divergence, residual, hash, and report gates.",
        "No post-solve current normalization or rescaling is permitted.",
    ]
    output_path.parent.mkdir(parents=True, exist_ok=True)
    write_json(output_path, manifest)
    return load_mfem_transfer_input(output_path, root=root)


def build_mfem_transfer_argv(
    prepared: PreparedMFEMTransfer,
    *,
    executable: Path,
    output_dir: Path,
    preflight_only: bool,
) -> list[str]:
    """Translate only a validated manifest into the thin MFEM adapter CLI."""
    if not preflight_only and (
        not prepared.manifest["activation_allowed"] or prepared.source_admission is None
    ):
        raise MFEMCurrentTransferError(
            "the synthetic control is reader/API preflight only and cannot solve"
        )
    source = prepared.manifest["source"]
    mesh = prepared.manifest["mesh"]
    transfer = prepared.manifest["transfer"]
    regions = mesh["region_physical_tags"]
    interfaces = mesh["interface_physical_tags"]
    normals = {
        item["id"]: item["forward_normal"]
        for item in prepared.contract["topology"]["interfaces"]
    }
    args = [
        str(executable),
        "--mesh",
        str(prepared.mesh_path),
        "--output-directory",
        str(output_dir),
        "--input-manifest-sha256",
        prepared.manifest_sha256,
        "--source-index-sha256",
        source["artifact"]["sha256"],
        "--source-state-chunk-sha256",
        (
            source["state_analysis_chunk"]["sha256"]
            if source["state_analysis_chunk"] is not None
            else _ZERO_SHA256
        ),
        "--mesh-sha256",
        mesh["artifact"]["sha256"],
        "--topology-sha256",
        mesh["topology_sha256"],
        "--state-id",
        source["state_id"],
        "--axis-current-density-a-per-m2",
        format(source["axis_current_density_a_per_m2"], ".17g"),
        "--cycle-current-a",
        format(source["cycle_current_a"], ".17g"),
        "--order",
        str(transfer["current_space"]["order"]),
        "--maximum-iterations",
        str(transfer["maximum_iterations"]),
        "--relative-tolerance",
        format(transfer["relative_tolerance"], ".17g"),
        "--semiconductor-attribute",
        str(regions[transfer["semiconductor_region_id"]]),
        "--metal-attributes",
        " ".join(str(regions[item]) for item in transfer["metal_region_ids"]),
        "--interface-attributes",
        " ".join(
            str(interfaces[item["id"]])
            for item in prepared.contract["topology"]["interfaces"]
        ),
        "--interface-forward-normals",
        " ".join(
            format(component, ".17g")
            for item in prepared.contract["topology"]["interfaces"]
            for component in normals[item["id"]]
        ),
        "--conductor-exterior-attribute",
        str(mesh["conductor_exterior_physical_tag"]),
        "--air-attribute",
        str(mesh["air_volume_physical_tag"]),
        "--air-outer-attribute",
        str(mesh["air_outer_physical_tag"]),
    ]
    if preflight_only:
        args.append("--preflight-only")
    return args


def _process_evidence(
    *,
    argv: list[str],
    returncode: int | None,
    timed_out: bool,
    stdout_path: Path,
    stderr_path: Path,
) -> dict[str, Any]:
    return {
        "schema_version": "mfem-current-transfer-process/v0",
        "status": (
            "timeout" if timed_out else "completed" if returncode == 0 else "failed"
        ),
        "argv": argv,
        "returncode": returncode,
        "timed_out": timed_out,
        "thread_environment": {
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
        },
        "stdout": {
            "path": stdout_path.name,
            "sha256": _sha256_file(stdout_path),
        },
        "stderr": {
            "path": stderr_path.name,
            "sha256": _sha256_file(stderr_path),
        },
        "recorded_at_utc": datetime.now(UTC).isoformat(),
    }


def run_mfem_transfer(
    prepared: PreparedMFEMTransfer,
    *,
    executable: Path,
    output_dir: Path,
    preflight_only: bool,
    timeout_seconds: int = 1800,
) -> dict[str, Any]:
    """Run one bounded serial adapter process and always retain failure evidence."""
    if timeout_seconds <= 0:
        raise MFEMCurrentTransferError("adapter timeout must be positive")
    output_dir.mkdir(parents=True, exist_ok=True)
    argv = build_mfem_transfer_argv(
        prepared,
        executable=executable,
        output_dir=output_dir,
        preflight_only=preflight_only,
    )
    stdout_path = output_dir / "adapter.stdout.log"
    stderr_path = output_dir / "adapter.stderr.log"
    environment = os.environ.copy()
    environment.update(
        {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}
    )
    write_json(
        output_dir / "environment.json",
        {
            "schema_version": "mfem-current-transfer-environment/v0",
            "mfem": {"version": "4.9", "commit": MFEM_COMMIT},
            "algebra": "MFEM/Hypre",
            "mpi_ranks": 1,
            "threads": 1,
            "network_required": False,
            "input_manifest_sha256": prepared.manifest_sha256,
            "adapter_source_sha256": prepared.manifest["transfer"]["adapter_source"][
                "sha256"
            ],
        },
    )
    returncode: int | None = None
    timed_out = False
    try:
        with stdout_path.open("wb") as stdout, stderr_path.open("wb") as stderr:
            completed = subprocess.run(
                argv,
                stdout=stdout,
                stderr=stderr,
                env=environment,
                check=False,
                timeout=timeout_seconds,
            )
        returncode = completed.returncode
    except subprocess.TimeoutExpired:
        timed_out = True
    evidence = _process_evidence(
        argv=argv,
        returncode=returncode,
        timed_out=timed_out,
        stdout_path=stdout_path,
        stderr_path=stderr_path,
    )
    write_json(output_dir / "process.json", evidence)
    if evidence["status"] != "completed":
        failure = {
            "schema_version": "mfem-current-transfer-failure/v0",
            "status": "rejected",
            "claim_level": "no-physics-process-failure",
            "input_manifest_sha256": prepared.manifest_sha256,
            "process": {
                "path": "process.json",
                "sha256": _sha256_file(output_dir / "process.json"),
            },
            "hdiv_field_accepted": False,
            "magnetic_solve_performed": False,
        }
        write_json(output_dir / "failure.json", failure)
    return evidence


def validate_solver_metrics(
    prepared: PreparedMFEMTransfer, metrics_path: Path
) -> dict[str, float]:
    """Recompute the frozen gates from raw MFEM metrics and exact artifacts."""
    if prepared.source_admission is None:
        raise MFEMCurrentTransferError(
            "synthetic preflight controls cannot produce solver metrics or a field"
        )
    metrics = load_json(metrics_path)
    _schema_validate(metrics, METRICS_SCHEMA_PATH, "MFEM transfer metrics")
    source = prepared.manifest["source"]
    mesh = prepared.manifest["mesh"]
    transfer = prepared.manifest["transfer"]
    exact_bindings = {
        "input manifest": (
            metrics["input_manifest_sha256"],
            prepared.manifest_sha256,
        ),
        "source index": (
            metrics["source"]["index_sha256"],
            source["artifact"]["sha256"],
        ),
        "source chunk": (
            metrics["source"]["state_analysis_chunk_sha256"],
            source["state_analysis_chunk"]["sha256"],
        ),
        "mesh": (metrics["mesh"]["artifact_sha256"], mesh["artifact"]["sha256"]),
        "topology": (metrics["mesh"]["topology_sha256"], mesh["topology_sha256"]),
    }
    for label, (observed, expected) in exact_bindings.items():
        if observed != expected:
            raise MFEMCurrentTransferError(f"solver metrics {label} hash changed")
    if metrics["source"]["state_id"] != source["state_id"]:
        raise MFEMCurrentTransferError("solver metrics state id changed")
    for key in ("axis_current_density_a_per_m2", "cycle_current_a"):
        if metrics["source"][key] != source[key]:
            raise MFEMCurrentTransferError(f"solver metrics source {key} changed")
    if (
        metrics["finite_elements"]["current_order"]
        != transfer["current_space"]["order"]
        or metrics["finite_elements"]["multiplier_order"]
        != transfer["multiplier_space"]["order"]
    ):
        raise MFEMCurrentTransferError("solver finite-element order changed")
    if metrics["current_field"]["topology_sha256"] != mesh["topology_sha256"]:
        raise MFEMCurrentTransferError("current field is detached from mesh topology")
    field_path = metrics_path.parent / metrics["current_field"]["path"]
    if (
        not field_path.is_file()
        or _sha256_file(field_path) != metrics["current_field"]["sha256"]
    ):
        raise MFEMCurrentTransferError("current GridFunction hash mismatch")
    fluxes = {
        item["interface_id"]: item["forward_integrated_current_a"]
        for item in metrics["interface_fluxes"]
    }
    if len(fluxes) != len(metrics["interface_fluxes"]):
        raise MFEMCurrentTransferError("solver metrics repeat an interface id")
    compatibility = metrics["compatibility"]
    try:
        results = validate_interface_flux_evidence(
            prepared.contract,
            interface_fluxes_a=fluxes,
            cycle_current_a=source["cycle_current_a"],
            exterior_normal_flux_a=compatibility["exterior_normal_flux_a"],
            integrated_volume_divergence_a=compatibility[
                "integrated_volume_divergence_a"
            ],
            net_compatibility_residual_a=compatibility["net_compatibility_residual_a"],
            unit=compatibility["unit"],
        )
    except CurrentTransferContractError as error:
        raise MFEMCurrentTransferError(str(error)) from error
    weak_divergence = _finite(
        compatibility["weak_divergence_relative_error"], "weak divergence"
    )
    if (
        weak_divergence
        > prepared.contract["acceptance"]["weak_divergence_relative_error"]
    ):
        raise MFEMCurrentTransferError("weak-divergence gate failed")
    solver = metrics["solver"]
    if (
        metrics["status"] != "converged"
        or not solver["converged"]
        or solver["relative_residual"]
        > prepared.contract["acceptance"]["mixed_linear_relative_residual"]
    ):
        raise MFEMCurrentTransferError("mixed linear solve did not meet acceptance")
    results["weak_divergence_relative_error"] = weak_divergence
    results["mixed_linear_relative_residual"] = solver["relative_residual"]
    return results


def finalize_solver_observables(
    prepared: PreparedMFEMTransfer, *, output_dir: Path
) -> dict[str, Any]:
    """Add project-owned hashes and interface identities to raw MFEM output."""
    if prepared.source_admission is None:
        raise MFEMCurrentTransferError(
            "the synthetic control cannot be finalized as a solved field"
        )
    observables_path = output_dir / "solver-observables.json"
    current_path = output_dir / "closed-circuit-current.gf"
    parent_mesh_path = output_dir / "closed-circuit-parent.mesh"
    if not observables_path.is_file() or not current_path.is_file():
        raise MFEMCurrentTransferError("MFEM solver output is incomplete")
    if not parent_mesh_path.is_file():
        raise MFEMCurrentTransferError("MFEM parent-mesh output is absent")
    observables = load_json(observables_path)
    _schema_validate(observables, OBSERVABLES_SCHEMA_PATH, "MFEM transfer observables")
    expected_interfaces = prepared.contract["topology"]["interfaces"]
    observed_fluxes = observables["interface_fluxes"]
    expected_tags = prepared.manifest["mesh"]["interface_physical_tags"]
    if len(observed_fluxes) != len(expected_interfaces):
        raise MFEMCurrentTransferError("MFEM interface-flux count changed")
    named_fluxes: list[dict[str, Any]] = []
    for interface, flux in zip(expected_interfaces, observed_fluxes, strict=True):
        if flux["physical_tag"] != expected_tags[interface["id"]]:
            raise MFEMCurrentTransferError(
                f"MFEM interface order/tag changed at {interface['id']}"
            )
        named_fluxes.append({"interface_id": interface["id"], **flux})
    metrics = {
        "$schema": "../../schemas/mfem-current-transfer-solver-metrics.schema.json",
        **{
            key: value
            for key, value in observables.items()
            if key not in {"schema_version", "interface_fluxes"}
        },
        "schema_version": "mfem-current-transfer-solver-metrics/v0",
        "current_field": {
            "path": "closed-circuit-current.gf",
            "sha256": _sha256_file(current_path),
            "unit": "A/m^2",
            "association": "Raviart-Thomas-Hdiv-grid-function",
            "basis_family": "Raviart-Thomas",
            "basis_order": observables["finite_elements"]["current_order"],
            "value_type": "float64",
            "topology_sha256": prepared.manifest["mesh"]["topology_sha256"],
            "post_solve_rescaled": False,
        },
        "interface_fluxes": named_fluxes,
    }
    metrics_path = output_dir / "solver-metrics.json"
    write_json(metrics_path, metrics)
    validate_solver_metrics(prepared, metrics_path)
    return metrics


def package_current_transfer_report(
    prepared: PreparedMFEMTransfer,
    *,
    metrics_path: Path,
    output_root: Path,
) -> dict[str, Any]:
    """Package an accepted report only after independent metric recomputation."""
    if output_root.resolve() != prepared.root:
        raise MFEMCurrentTransferError(
            "report packaging requires one relocatable artifact root"
        )
    if prepared.root == ROOT.resolve():
        raise MFEMCurrentTransferError(
            "production report packaging requires an isolated run-bundle root"
        )
    validation = validate_solver_metrics(prepared, metrics_path)
    metrics = load_json(metrics_path)
    environment_path = output_root / "environment.json"
    process_path = output_root / "process.json"
    if not environment_path.is_file() or not process_path.is_file():
        raise MFEMCurrentTransferError("environment/process evidence is incomplete")
    process = load_json(process_path)
    if process.get("status") != "completed":
        raise MFEMCurrentTransferError("a failed process cannot produce a report")
    source = prepared.manifest["source"]
    mesh = prepared.manifest["mesh"]
    current = source["cycle_current_a"]
    denominator = max(
        abs(current), prepared.contract["acceptance"]["minimum_nonzero_current_a"]
    )
    interface_fluxes = [
        {
            "interface_id": item["interface_id"],
            "forward_integrated_current_a": item["forward_integrated_current_a"],
            "relative_error": abs(item["forward_integrated_current_a"] - current)
            / denominator,
        }
        for item in metrics["interface_fluxes"]
    ]
    diagnostics = source["diagnostics"]
    gates = [
        (
            "source-terminal-balance-relative",
            diagnostics["terminal_balance_relative"],
            "source_terminal_balance_relative",
        ),
        (
            "source-current-uniformity-relative",
            diagnostics["current_uniformity_relative"],
            "source_current_uniformity_relative",
        ),
        (
            "source-transverse-component-relative",
            diagnostics["transverse_component_relative"],
            "source_transverse_component_relative",
        ),
        (
            "interface-current-max-relative-error",
            validation["maximum_interface_current_relative_error"],
            "interface_current_relative_error",
        ),
        (
            "exterior-flux-relative-error",
            validation["exterior_flux_relative_error"],
            "exterior_flux_relative_error",
        ),
        (
            "weak-divergence-relative-error",
            validation["weak_divergence_relative_error"],
            "weak_divergence_relative_error",
        ),
        (
            "mixed-linear-relative-residual",
            validation["mixed_linear_relative_residual"],
            "mixed_linear_relative_residual",
        ),
    ]
    report = {
        "$schema": "../../schemas/current-transfer-report.schema.json",
        "schema_version": "current-transfer-report/v0",
        "benchmark": {
            "id": prepared.contract["id"],
            "sha256": _sha256_file(DEFAULT_CONTRACT_PATH),
        },
        "status": "accepted",
        "claim_level": "closed-circuit-current-transfer",
        "source": {
            "kind": "accepted-direct-3d-semiconductor",
            "index": source["artifact"],
            "validation_report": source["validation_report"],
            "selected_state_id": source["state_id"],
            "state_analysis_chunk": source["state_analysis_chunk"],
            "terminal_current_density_a_per_m2": source[
                "terminal_current_density_a_per_m2"
            ],
            "diagnostics": diagnostics,
            "axis_current_density_a_per_m2": source["axis_current_density_a_per_m2"],
            "cycle_current_a": current,
        },
        "mesh": {
            "generator": "Gmsh",
            "version": "4.15.2",
            "format": "MSH-2.2",
            "coordinate_unit": "m",
            "artifact": mesh["artifact"],
            "conformal": True,
            "region_physical_tags": mesh["region_physical_tags"],
            "interface_physical_tags": mesh["interface_physical_tags"],
        },
        "transfer": {
            "owner": "MFEM",
            "version": "4.9",
            "finite_element_family": "Raviart-Thomas",
            "finite_element_space": "H(div)",
            "order": metrics["finite_elements"]["current_order"],
            "algebra_owner": "MFEM/Hypre",
            "linear_solver": metrics["solver"]["name"],
            "relative_residual": metrics["solver"]["relative_residual"],
            "converged": metrics["solver"]["converged"],
            "iteration_count": metrics["solver"]["iterations"],
            "maximum_iterations": metrics["solver"]["maximum_iterations"],
            "project_owned_numerical_core": False,
        },
        "current_field": {
            "name": "closed_circuit_total_conventional_current_density",
            "meaning": "stationary closed-circuit total conventional current density",
            "unit": "A/m^2",
            "association": "Raviart-Thomas-Hdiv-grid-function",
            "basis_family": "Raviart-Thomas",
            "basis_order": metrics["current_field"]["basis_order"],
            "value_type": "float64",
            "component_names": ["x", "y", "z"],
            "artifact": {
                "path": metrics["current_field"]["path"],
                "sha256": metrics["current_field"]["sha256"],
            },
            "topology_reference": "mesh.artifact",
            "topology_sha256": mesh["artifact"]["sha256"],
            "post_solve_rescaled": False,
        },
        "interface_fluxes": interface_fluxes,
        "compatibility": metrics["compatibility"],
        "gates": [
            {
                "id": gate_id,
                "passed": observed <= prepared.contract["acceptance"][threshold_key],
                "observed": observed,
                "threshold": prepared.contract["acceptance"][threshold_key],
                "comparison": "<=",
                "unit": "relative",
            }
            for gate_id, observed, threshold_key in gates
        ],
        "provenance": {
            "canonical_command": " ".join(process["argv"]),
            "thread_count": 1,
            "environment": {
                "path": "environment.json",
                "sha256": _sha256_file(environment_path),
            },
            "hash_algorithm": "sha256",
        },
        "warnings": [],
        "limitations": [
            "This transfer is bounded to the accepted full-face direct-3D "
            "symmetry benchmark and selected state.",
            "It is a one-way stationary total-conventional-current source and "
            "is not a magnetic solve.",
        ],
    }
    try:
        validate_current_transfer_report(
            prepared.contract,
            report,
            source_admission=prepared.source_admission,
        )
    except CurrentTransferContractError as error:
        raise MFEMCurrentTransferError(str(error)) from error
    write_json(output_root / "current-transfer-report.json", report)
    return report


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Prepare and inspect the pinned MFEM current-transfer seam."
    )
    subcommands = parser.add_subparsers(dest="command", required=True)
    validate = subcommands.add_parser("validate-input")
    validate.add_argument("--input", type=Path, required=True)
    emit = subcommands.add_parser("emit-argv")
    emit.add_argument("--input", type=Path, required=True)
    emit.add_argument("--executable", type=Path, required=True)
    emit.add_argument("--output-dir", type=Path, required=True)
    emit.add_argument("--preflight-only", action="store_true")
    build = subcommands.add_parser("build-input")
    build.add_argument("--source-index", type=Path, required=True)
    build.add_argument("--source-sha256", required=True)
    build.add_argument("--state", required=True)
    build.add_argument("--output", type=Path, required=True)
    finalize = subcommands.add_parser("finalize")
    finalize.add_argument("--input", type=Path, required=True)
    finalize.add_argument("--output-dir", type=Path, required=True)
    return parser


def main(argv: list[str] | None = None) -> int:
    """CLI for deterministic input generation and no-execution argument emission."""
    args = _parser().parse_args(argv)
    if args.command == "build-input":
        prepared = build_production_input_manifest(
            source_index_path=args.source_index,
            expected_source_sha256=args.source_sha256,
            state_id=args.state,
            output_path=args.output,
        )
        print(prepared.manifest_sha256)
        return 0
    prepared = load_mfem_transfer_input(args.input)
    if args.command == "validate-input":
        print(prepared.manifest_sha256)
        return 0
    if args.command == "emit-argv":
        command = build_mfem_transfer_argv(
            prepared,
            executable=args.executable,
            output_dir=args.output_dir,
            preflight_only=args.preflight_only,
        )
        print("\n".join(command))
        return 0
    if args.command == "finalize":
        finalize_solver_observables(prepared, output_dir=args.output_dir)
        return 0
    raise AssertionError(f"unhandled command: {args.command}")


if __name__ == "__main__":
    raise SystemExit(main())
