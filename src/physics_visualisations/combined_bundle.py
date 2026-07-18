"""Fail-closed composition of accepted semiconductor and magnetics artifacts.

This module does not alter, resample, or solve any field.  It validates three
content-addressed upstream indexes/reports, preserves their scientific metadata,
and emits a small lazy-load reference index for the eventual release viewer.
"""

from __future__ import annotations

import argparse
import hashlib
import math
import os
import re
import shlex
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator
from jsonschema.exceptions import ValidationError

from .current_transfer import (
    CurrentTransferContractError,
    admit_direct_3d_state,
    load_current_transfer_contract,
    validate_current_transfer_report,
)
from .io import load_json
from .scalable_bundle import validate_bundle_index

ROOT = Path(__file__).resolve().parents[2]
COMBINED_SCHEMA_PATH = ROOT / "schemas" / "combined-field-bundle-index.schema.json"
MAGNETICS_SCHEMA_PATH = ROOT / "schemas" / "magnetics-field-bundle-index.schema.json"
TRANSFER_SCHEMA_PATH = ROOT / "schemas" / "current-transfer-report.schema.json"
MAGNETICS_REPORT_SCHEMA_PATH = (
    ROOT / "schemas" / "magnetics-validation-report.schema.json"
)
MAGNETICS_BENCHMARK_SCHEMA_PATH = (
    ROOT / "schemas" / "closed-circuit-magnetics-benchmark.schema.json"
)
TRANSFER_CONTRACT_PATH = (
    ROOT / "benchmarks" / "pn-junction-closed-circuit-transfer-v0.json"
)
MAGNETICS_BENCHMARK_PATH = (
    ROOT / "benchmarks" / "pn-junction-closed-circuit-magnetics-v0.json"
)
COMPOSITION_REPORT_SCHEMA_PATH = (
    ROOT / "schemas" / "combined-bundle-composition-report.schema.json"
)

_SHA256_RE = re.compile(r"^[a-f0-9]{64}$")
_SEMICONDUCTOR_BENCHMARK_ID = "pn-junction-3d-symmetry-study-v1"
_MAGNETICS_BENCHMARK_ID = "pn-junction-closed-circuit-magnetics-v0"
_IDENTITY_4X4 = [
    1.0,
    0.0,
    0.0,
    0.0,
    0.0,
    1.0,
    0.0,
    0.0,
    0.0,
    0.0,
    1.0,
    0.0,
    0.0,
    0.0,
    0.0,
    1.0,
]


class CombinedBundleContractError(ValueError):
    """An upstream artifact or combined reference violates the release seam."""


@dataclass(frozen=True)
class _AcceptedSources:
    semiconductor_path: Path
    semiconductor_sha256: str
    semiconductor: dict[str, Any]
    semiconductor_report_path: Path
    semiconductor_state: dict[str, Any]
    transfer_path: Path
    transfer_sha256: str
    transfer: dict[str, Any]
    magnetics_path: Path
    magnetics_sha256: str
    magnetics: dict[str, Any]
    magnetics_state: dict[str, Any]


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _write_json_new(path: Path, value: Any) -> str:
    """Write deterministic JSON without ever replacing an existing path."""
    from .io import json_bytes, sha256_bytes

    data = json_bytes(value)
    created = False
    try:
        with path.open("xb") as stream:
            created = True
            stream.write(data)
            stream.flush()
            os.fsync(stream.fileno())
    except Exception:
        if created:
            path.unlink(missing_ok=True)
        raise
    return sha256_bytes(data)


def _write_checksums(directory: Path) -> None:
    """Inventory every attempt artifact except the inventory itself."""
    entries = [
        f"{_sha256_file(path)}  {path.name}\n"
        for path in sorted(directory.iterdir(), key=lambda item: item.name)
        if path.is_file() and path.name != "SHA256SUMS"
    ]
    checksum_path = directory / "SHA256SUMS"
    if checksum_path.exists():
        checksum_path.unlink()
    with checksum_path.open("xb") as stream:
        stream.write("".join(entries).encode("utf-8"))
        stream.flush()
        os.fsync(stream.fileno())


def _require_sha256(value: str, label: str) -> None:
    if not _SHA256_RE.fullmatch(value):
        raise CombinedBundleContractError(f"{label} must be a lowercase SHA-256")


def _safe_path(root: Path, owner: Path, relative_path: str, label: str) -> Path:
    relative = Path(relative_path)
    if relative.is_absolute():
        raise CombinedBundleContractError(f"{label} path must be relative")
    candidate = (owner.parent / relative).resolve()
    try:
        candidate.relative_to(root.resolve())
    except ValueError as error:
        raise CombinedBundleContractError(
            f"{label} path escapes the combined artifact root"
        ) from error
    return candidate


def _verify_file(
    path: Path, expected_sha256: str, label: str, *, expected_bytes: int | None = None
) -> str:
    _require_sha256(expected_sha256, label)
    if not path.is_file():
        raise CombinedBundleContractError(f"{label} is missing: {path}")
    if expected_bytes is not None and path.stat().st_size != expected_bytes:
        raise CombinedBundleContractError(f"{label} byte length changed")
    observed = _sha256_file(path)
    if observed != expected_sha256:
        raise CombinedBundleContractError(f"{label} hash mismatch")
    return observed


def _verify_artifact(
    root: Path, owner: Path, reference: dict[str, Any], label: str
) -> Path:
    path = _safe_path(root, owner, reference["path"], label)
    _verify_file(path, reference["sha256"], label)
    return path


def _schema_validate(value: dict[str, Any], schema_path: Path, label: str) -> None:
    try:
        Draft202012Validator(load_json(schema_path)).validate(value)
    except ValidationError as error:
        location = "/".join(str(part) for part in error.absolute_path)
        raise CombinedBundleContractError(
            f"{label} schema violation at {location or '<root>'}: {error.message}"
        ) from error


def _finite(value: Any, label: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise CombinedBundleContractError(f"{label} must be numeric")
    result = float(value)
    if not math.isfinite(result):
        raise CombinedBundleContractError(f"{label} must be finite")
    return result


def _require_all_passing(gates: Any, label: str) -> None:
    if not isinstance(gates, list) or not gates:
        raise CombinedBundleContractError(f"{label} has no acceptance gates")
    if any(
        not isinstance(gate, dict) or gate.get("passed") is not True for gate in gates
    ):
        raise CombinedBundleContractError(f"{label} contains a failed gate")


def _bias(state: dict[str, Any], label: str) -> dict[str, float]:
    bias = state.get("bias", {})
    result = {
        "anode_v": _finite(bias.get("anode_v"), f"{label} anode bias"),
        "cathode_v": _finite(bias.get("cathode_v"), f"{label} cathode bias"),
        "anode_minus_cathode_v": _finite(
            bias.get("anode_minus_cathode_v"), f"{label} terminal bias"
        ),
    }
    if not math.isclose(
        result["anode_v"] - result["cathode_v"],
        result["anode_minus_cathode_v"],
        rel_tol=0.0,
        abs_tol=1e-15,
    ):
        raise CombinedBundleContractError(f"{label} bias convention is inconsistent")
    return result


def _state_by_id(states: Any, state_id: str, label: str) -> dict[str, Any]:
    if not isinstance(states, list):
        raise CombinedBundleContractError(f"{label} states are missing")
    ids = [state.get("id") for state in states if isinstance(state, dict)]
    if len(ids) != len(states) or len(set(ids)) != len(ids):
        raise CombinedBundleContractError(f"{label} state ids are malformed/duplicate")
    try:
        return states[ids.index(state_id)]
    except ValueError as error:
        raise CombinedBundleContractError(
            f"{label} does not contain state {state_id}"
        ) from error


def _admit_semiconductor(
    root: Path, path: Path, expected_sha256: str, state_id: str
) -> tuple[dict[str, Any], dict[str, Any], Path]:
    _verify_file(path, expected_sha256, "semiconductor index")
    try:
        index = validate_bundle_index(path, require_accepted=True)
    except Exception as error:
        raise CombinedBundleContractError(
            "semiconductor index failed full schema/chunk validation"
        ) from error
    if index.get("schema_version") != "field-bundle-index/v0":
        raise CombinedBundleContractError("wrong semiconductor index schema")
    if index.get("benchmark", {}).get("id") != _SEMICONDUCTOR_BENCHMARK_ID:
        raise CombinedBundleContractError("wrong direct-3D semiconductor benchmark")
    validation = index.get("validation", {})
    if validation.get("status") != "accepted":
        raise CombinedBundleContractError("semiconductor index is not accepted")
    if validation.get("claim_level") != "mesh-refined-3d-symmetry":
        raise CombinedBundleContractError("semiconductor claim level is insufficient")
    _require_all_passing(validation.get("gates"), "semiconductor index")
    mesh = index.get("mesh", {})
    if mesh.get("dimension") != 3 or mesh.get("coordinate_unit") != "m":
        raise CombinedBundleContractError("semiconductor mesh is not direct 3D SI")
    if mesh.get("axes") != ["x", "y", "z"]:
        raise CombinedBundleContractError("semiconductor coordinate axes changed")

    report_path_value = validation.get("report_path")
    report_sha = validation.get("report_sha256")
    if not isinstance(report_path_value, str) or not isinstance(report_sha, str):
        raise CombinedBundleContractError(
            "semiconductor acceptance report is not content-addressed"
        )
    report_path = _safe_path(root, path, report_path_value, "semiconductor report")
    _verify_file(report_path, report_sha, "semiconductor report")
    report = load_json(report_path)
    if report.get("status") != "accepted" or report.get("claim_level") != (
        "mesh-refined-3d-symmetry"
    ):
        raise CombinedBundleContractError(
            "semiconductor report does not carry the accepted 3D claim"
        )
    _require_all_passing(report.get("gates"), "semiconductor report")
    state = _state_by_id(index.get("states"), state_id, "semiconductor index")
    _bias(state, "semiconductor state")
    return index, state, report_path


def _admit_transfer(
    root: Path,
    path: Path,
    expected_sha256: str,
    semiconductor_path: Path,
    semiconductor_sha256: str,
    semiconductor: dict[str, Any],
    semiconductor_report_path: Path,
    semiconductor_state: dict[str, Any],
    state_id: str,
) -> dict[str, Any]:
    _verify_file(path, expected_sha256, "current-transfer report")
    report = load_json(path)
    _schema_validate(report, TRANSFER_SCHEMA_PATH, "current-transfer report")
    contract = load_current_transfer_contract()
    try:
        source_admission = admit_direct_3d_state(
            contract,
            validated_index=semiconductor,
            index_path=semiconductor_path,
            index_sha256=semiconductor_sha256,
            state_id=state_id,
        )
        validate_current_transfer_report(
            contract,
            report,
            source_admission=source_admission,
        )
    except CurrentTransferContractError as error:
        raise CombinedBundleContractError(
            f"current-transfer physical evidence failed: {error}"
        ) from error
    if report["status"] != "accepted" or report["claim_level"] != (
        "closed-circuit-current-transfer"
    ):
        raise CombinedBundleContractError("current-transfer report is not accepted")
    _require_all_passing(report["gates"], "current-transfer report")
    contract_sha = _sha256_file(TRANSFER_CONTRACT_PATH)
    if report["benchmark"]["sha256"] != contract_sha:
        raise CombinedBundleContractError("current-transfer benchmark hash changed")

    source = report["source"]
    if source["selected_state_id"] != state_id:
        raise CombinedBundleContractError("current-transfer source state changed")
    source_index_path = _verify_artifact(root, path, source["index"], "source index")
    if (
        source_index_path != semiconductor_path.resolve()
        or source["index"]["sha256"] != semiconductor_sha256
    ):
        raise CombinedBundleContractError(
            "current transfer does not reference the admitted semiconductor index"
        )
    source_report_path = _verify_artifact(
        root, path, source["validation_report"], "source validation report"
    )
    if (
        source_report_path != semiconductor_report_path.resolve()
        or source["validation_report"]["sha256"]
        != semiconductor["validation"]["report_sha256"]
    ):
        raise CombinedBundleContractError(
            "current transfer does not reference the semiconductor acceptance report"
        )
    state_chunk_path = _verify_artifact(
        root, path, source["state_analysis_chunk"], "source state analysis chunk"
    )
    expected_chunk = semiconductor_state["analysis_chunk"]
    expected_chunk_path = _safe_path(
        root, semiconductor_path, expected_chunk["path"], "semiconductor state chunk"
    )
    if (
        state_chunk_path != expected_chunk_path
        or source["state_analysis_chunk"]["sha256"] != expected_chunk["sha256"]
    ):
        raise CombinedBundleContractError(
            "current transfer does not reference the selected analysis chunk"
        )

    for reference, label in (
        (report["mesh"]["artifact"], "transfer Gmsh mesh"),
        (report["current_field"]["artifact"], "transferred H(div) current field"),
        (report["provenance"]["environment"], "transfer environment"),
    ):
        _verify_artifact(root, path, reference, label)
    if report["current_field"]["basis_order"] != report["transfer"]["order"]:
        raise CombinedBundleContractError(
            "current-field basis order differs from the MFEM transfer order"
        )
    cycle_current = _finite(source["cycle_current_a"], "transferred cycle current")
    if cycle_current == 0.0:
        raise CombinedBundleContractError("accepted transfer has zero cycle current")
    return report


def _load_pinned_magnetics_benchmark(
    artifact_path: Path, reference: dict[str, Any]
) -> dict[str, Any]:
    canonical_sha256 = _sha256_file(MAGNETICS_BENCHMARK_PATH)
    if reference["id"] != _MAGNETICS_BENCHMARK_ID:
        raise CombinedBundleContractError("wrong closed-circuit magnetics benchmark")
    if reference["sha256"] != canonical_sha256:
        raise CombinedBundleContractError(
            "magnetics benchmark does not match the pinned acceptance contract"
        )
    if _sha256_file(artifact_path) != canonical_sha256:
        raise CombinedBundleContractError("magnetics benchmark content changed")
    benchmark = load_json(artifact_path)
    _schema_validate(
        benchmark,
        MAGNETICS_BENCHMARK_SCHEMA_PATH,
        "magnetics benchmark",
    )
    if (
        benchmark["id"] != _MAGNETICS_BENCHMARK_ID
        or benchmark["schema_version"] != "closed-circuit-magnetics-benchmark/v0"
    ):
        raise CombinedBundleContractError("magnetics benchmark identity changed")
    return benchmark


def _validate_magnetics_report(
    benchmark: dict[str, Any],
    index: dict[str, Any],
    report: dict[str, Any],
    transfer: dict[str, Any],
    transfer_sha256: str,
    semiconductor_state: dict[str, Any],
    state_id: str,
) -> None:
    _schema_validate(
        report,
        MAGNETICS_REPORT_SCHEMA_PATH,
        "magnetics validation report",
    )
    canonical_benchmark_sha256 = _sha256_file(MAGNETICS_BENCHMARK_PATH)
    if report["status"] != "accepted" or report["claim_level"] != (
        "closed-circuit-diode-self-field"
    ):
        raise CombinedBundleContractError("magnetics validation report is not accepted")
    if report["benchmark"] != {
        "id": _MAGNETICS_BENCHMARK_ID,
        "sha256": canonical_benchmark_sha256,
    }:
        raise CombinedBundleContractError(
            "magnetics validation report references another benchmark"
        )
    source = report["source"]
    expected_source = {
        "current_transfer_report_sha256": transfer_sha256,
        "current_field_sha256": transfer["current_field"]["artifact"]["sha256"],
        "current_mesh_sha256": transfer["mesh"]["artifact"]["sha256"],
        "selected_semiconductor_state_id": state_id,
    }
    for key, expected in expected_source.items():
        if source[key] != expected:
            raise CombinedBundleContractError(
                f"magnetics validation report source {key} changed"
            )
    if not math.isclose(
        _finite(source["cycle_current_a"], "magnetics report cycle current"),
        _finite(transfer["source"]["cycle_current_a"], "transfer cycle current"),
        rel_tol=0.0,
        abs_tol=0.0,
    ):
        raise CombinedBundleContractError(
            "magnetics validation report cycle current was rescaled"
        )
    if report["solver"] != index["provenance"]["solver"]:
        raise CombinedBundleContractError(
            "magnetics validation report solver provenance changed"
        )
    if report["state"]["id"] != state_id or report["state"]["bias"] != _bias(
        semiconductor_state, "semiconductor state"
    ):
        raise CombinedBundleContractError(
            "magnetics validation report state or bias changed"
        )

    gates = report["gates"]
    gate_by_id = {gate["id"]: gate for gate in gates}
    if len(gate_by_id) != len(gates):
        raise CombinedBundleContractError(
            "magnetics validation report repeats a gate id"
        )
    required = {gate["id"]: gate for gate in benchmark["acceptance"]["required_gates"]}
    if set(gate_by_id) != set(required):
        raise CombinedBundleContractError(
            "magnetics validation report gate identity differs from the benchmark"
        )
    for gate_id, contract in required.items():
        gate = gate_by_id[gate_id]
        observed = _finite(gate["observed"], f"magnetics gate {gate_id}")
        if (
            gate["threshold"] != contract["threshold"]
            or gate["comparison"] != contract["comparison"]
            or gate["unit"] != contract["unit"]
            or gate["passed"] != (observed <= contract["threshold"])
        ):
            raise CombinedBundleContractError(
                f"magnetics validation gate {gate_id} changed or is inconsistent"
            )
    if index["validation"]["gates"] != gates:
        raise CombinedBundleContractError(
            "magnetics index gates differ from its validation report"
        )


def _admit_magnetics(
    root: Path,
    path: Path,
    expected_sha256: str,
    transfer_path: Path,
    transfer_sha256: str,
    transfer: dict[str, Any],
    semiconductor_state: dict[str, Any],
    state_id: str,
    explicit_report_path: Path | None = None,
    explicit_report_sha256: str | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    _verify_file(path, expected_sha256, "magnetics index")
    index = load_json(path)
    _schema_validate(index, MAGNETICS_SCHEMA_PATH, "magnetics index")
    validation = index["validation"]
    if validation["status"] != "accepted" or validation["claim_level"] != (
        "closed-circuit-diode-self-field"
    ):
        raise CombinedBundleContractError("magnetics index is not accepted")
    _require_all_passing(validation["gates"], "magnetics index")

    benchmark_path = _verify_artifact(
        root, path, index["benchmark"], "magnetics benchmark"
    )
    benchmark = _load_pinned_magnetics_benchmark(benchmark_path, index["benchmark"])

    source = index["source"]
    transfer_ref_path = _verify_artifact(
        root, path, source["current_transfer_report"], "magnetics transfer source"
    )
    if (
        transfer_ref_path != transfer_path.resolve()
        or source["current_transfer_report"]["sha256"] != transfer_sha256
    ):
        raise CombinedBundleContractError(
            "magnetics source does not reference the admitted transfer report"
        )
    current_field_path = _verify_artifact(
        root, path, source["current_field"], "magnetics current-field source"
    )
    transfer_field_path = _safe_path(
        root,
        transfer_path,
        transfer["current_field"]["artifact"]["path"],
        "transfer current field",
    )
    if (
        current_field_path != transfer_field_path
        or source["current_field"]["sha256"]
        != transfer["current_field"]["artifact"]["sha256"]
    ):
        raise CombinedBundleContractError(
            "magnetics did not consume the accepted transferred current field"
        )
    current_mesh_path = _verify_artifact(
        root, path, source["current_mesh"], "magnetics current-mesh source"
    )
    transfer_mesh_path = _safe_path(
        root,
        transfer_path,
        transfer["mesh"]["artifact"]["path"],
        "transfer mesh",
    )
    if (
        current_mesh_path != transfer_mesh_path
        or source["current_mesh"]["sha256"] != transfer["mesh"]["artifact"]["sha256"]
        or source["current_field_topology_reference"] != "mesh.artifact"
        or source["current_field_topology_sha256"]
        != transfer["current_field"]["topology_sha256"]
        or transfer["current_field"]["topology_sha256"]
        != transfer["mesh"]["artifact"]["sha256"]
    ):
        raise CombinedBundleContractError(
            "magnetics current field is not bound to the accepted transfer "
            "mesh topology"
        )
    if not math.isclose(
        _finite(source["cycle_current_a"], "magnetics cycle current"),
        _finite(transfer["source"]["cycle_current_a"], "transfer cycle current"),
        rel_tol=0.0,
        abs_tol=0.0,
    ):
        raise CombinedBundleContractError("magnetics cycle current was rescaled")
    if source["selected_semiconductor_state_id"] != state_id:
        raise CombinedBundleContractError("magnetics source state changed")

    _verify_artifact(
        root,
        path,
        index["provenance"]["environment"],
        "magnetics environment",
    )
    magnetics_mesh_path = _verify_artifact(
        root, path, index["mesh"]["artifact"], "magnetics mesh"
    )
    if (
        magnetics_mesh_path != transfer_mesh_path
        or index["mesh"]["artifact"]["sha256"] != transfer["mesh"]["artifact"]["sha256"]
    ):
        raise CombinedBundleContractError(
            "magnetics solve mesh differs from the accepted current-transfer mesh"
        )
    referenced_report_path = _verify_artifact(
        root, path, validation["report"], "magnetics validation report"
    )
    if (explicit_report_path is None) != (explicit_report_sha256 is None):
        raise CombinedBundleContractError(
            "explicit magnetics report path and SHA-256 must be supplied together"
        )
    if explicit_report_path is not None and explicit_report_sha256 is not None:
        explicit_report_path = explicit_report_path.resolve()
        _verify_file(
            explicit_report_path,
            explicit_report_sha256,
            "explicit magnetics validation report",
        )
        if (
            explicit_report_path != referenced_report_path
            or explicit_report_sha256 != validation["report"]["sha256"]
        ):
            raise CombinedBundleContractError(
                "explicit magnetics validation report differs from the index report"
            )
    report_path = _safe_path(
        root, path, validation["report"]["path"], "magnetics validation report"
    )
    report = load_json(report_path)
    state = _state_by_id(index["states"], state_id, "magnetics index")
    if state["semiconductor_state_id"] != state_id:
        raise CombinedBundleContractError("magnetics state mapping changed")
    if _bias(state, "magnetics state") != _bias(
        semiconductor_state, "semiconductor state"
    ):
        raise CombinedBundleContractError("magnetics and semiconductor bias differ")
    _validate_magnetics_report(
        benchmark,
        index,
        report,
        transfer,
        transfer_sha256,
        semiconductor_state,
        state_id,
    )
    for field_name, field in state["fields"].items():
        _verify_artifact(root, path, field["analysis"], f"magnetics field {field_name}")
    return index, state


def _admit_sources(
    root: Path,
    *,
    semiconductor_path: Path,
    semiconductor_sha256: str,
    transfer_path: Path,
    transfer_sha256: str,
    magnetics_path: Path,
    magnetics_sha256: str,
    state_id: str,
    magnetics_report_path: Path | None = None,
    magnetics_report_sha256: str | None = None,
) -> _AcceptedSources:
    semiconductor, semiconductor_state, semiconductor_report_path = (
        _admit_semiconductor(root, semiconductor_path, semiconductor_sha256, state_id)
    )
    transfer = _admit_transfer(
        root,
        transfer_path,
        transfer_sha256,
        semiconductor_path,
        semiconductor_sha256,
        semiconductor,
        semiconductor_report_path,
        semiconductor_state,
        state_id,
    )
    magnetics, magnetics_state = _admit_magnetics(
        root,
        magnetics_path,
        magnetics_sha256,
        transfer_path,
        transfer_sha256,
        transfer,
        semiconductor_state,
        state_id,
        magnetics_report_path,
        magnetics_report_sha256,
    )
    return _AcceptedSources(
        semiconductor_path=semiconductor_path,
        semiconductor_sha256=semiconductor_sha256,
        semiconductor=semiconductor,
        semiconductor_report_path=semiconductor_report_path,
        semiconductor_state=semiconductor_state,
        transfer_path=transfer_path,
        transfer_sha256=transfer_sha256,
        transfer=transfer,
        magnetics_path=magnetics_path,
        magnetics_sha256=magnetics_sha256,
        magnetics=magnetics,
        magnetics_state=magnetics_state,
    )


def _relative_reference(
    root: Path,
    path: Path,
    sha256: str,
    *,
    schema_version: str,
    artifact_id: str,
    validation_status: str,
    claim_level: str,
) -> dict[str, Any]:
    try:
        relative = path.resolve().relative_to(root.resolve()).as_posix()
    except ValueError as error:
        raise CombinedBundleContractError(
            "all composed indexes must be below the combined artifact root"
        ) from error
    if not relative or ".." in Path(relative).parts:
        raise CombinedBundleContractError("combined artifact path is unsafe")
    return {
        "path": relative,
        "sha256": sha256,
        "byte_length": path.stat().st_size,
        "media_type": "application/json",
        "schema_version": schema_version,
        "artifact_id": artifact_id,
        "validation_status": validation_status,
        "claim_level": claim_level,
    }


def _field_catalog(sources: _AcceptedSources, state_id: str) -> list[dict[str, Any]]:
    catalog: list[dict[str, Any]] = []
    state_chunk_sha = sources.semiconductor_state["analysis_chunk"]["sha256"]
    semiconductor_state_index = sources.semiconductor["states"].index(
        sources.semiconductor_state
    )
    for key in sorted(sources.semiconductor_state["fields"]):
        field = sources.semiconductor_state["fields"][key]
        catalog.append(
            {
                "key": key,
                "domain": "semiconductor",
                "source_artifact": "semiconductor",
                "source_state_id": state_id,
                "source_metadata_pointer": (
                    f"/states/{semiconductor_state_index}/fields/{key}"
                ),
                "meaning": field.get("name", key.replace("_", " ")),
                "association": field["association"],
                "topology_reference": field["topology_reference"],
                "topology_sha256": sources.semiconductor["mesh"]["analysis_chunk"][
                    "sha256"
                ],
                "component_names": field["component_names"],
                "unit": field["unit"],
                "basis_family": field.get("basis_family"),
                "basis_order": field["basis_order"],
                "value_type": field["analysis"]["dtype"],
                "data_sha256": state_chunk_sha,
            }
        )

    transfer_field = sources.transfer["current_field"]
    catalog.append(
        {
            "key": transfer_field["name"],
            "domain": "current-transfer",
            "source_artifact": "current_transfer",
            "source_state_id": state_id,
            "source_metadata_pointer": "/current_field",
            "meaning": transfer_field["meaning"],
            "association": transfer_field["association"],
            "topology_reference": transfer_field["topology_reference"],
            "topology_sha256": transfer_field["topology_sha256"],
            "component_names": transfer_field["component_names"],
            "unit": transfer_field["unit"],
            "basis_family": transfer_field["basis_family"],
            "basis_order": transfer_field["basis_order"],
            "value_type": transfer_field["value_type"],
            "data_sha256": transfer_field["artifact"]["sha256"],
        }
    )

    magnetics_state_index = sources.magnetics["states"].index(sources.magnetics_state)
    for key in sorted(sources.magnetics_state["fields"]):
        field = sources.magnetics_state["fields"][key]
        catalog.append(
            {
                "key": key,
                "domain": "magnetics",
                "source_artifact": "magnetics",
                "source_state_id": sources.magnetics_state["id"],
                "source_metadata_pointer": (
                    f"/states/{magnetics_state_index}/fields/{key}"
                ),
                "meaning": field["meaning"],
                "association": field["association"],
                "topology_reference": field["topology_reference"],
                "topology_sha256": sources.magnetics["mesh"]["artifact"]["sha256"],
                "component_names": field["component_names"],
                "unit": field["unit"],
                "basis_family": field["basis_family"],
                "basis_order": field["basis_order"],
                "value_type": field["value_type"],
                "data_sha256": field["analysis"]["sha256"],
            }
        )
    return catalog


def _build_index(
    root: Path,
    sources: _AcceptedSources,
    state_id: str,
    canonical_command: str,
) -> dict[str, Any]:
    bias = _bias(sources.semiconductor_state, "semiconductor state")
    transfer_contract_sha = _sha256_file(TRANSFER_CONTRACT_PATH)
    return {
        "$schema": "../../schemas/combined-field-bundle-index.schema.json",
        "schema_version": "combined-field-bundle-index/v0",
        "id": f"pn-junction-combined-self-field-{state_id}",
        "composition": {
            "producer": "physics-visualisations",
            "canonical_command": canonical_command,
            "hash_algorithm": "sha256",
            "operation": "content-addressed-reference-composition-only",
        },
        "artifacts": {
            "semiconductor": _relative_reference(
                root,
                sources.semiconductor_path,
                sources.semiconductor_sha256,
                schema_version="field-bundle-index/v0",
                artifact_id=sources.semiconductor["benchmark"]["id"],
                validation_status="accepted",
                claim_level="mesh-refined-3d-symmetry",
            ),
            "current_transfer": _relative_reference(
                root,
                sources.transfer_path,
                sources.transfer_sha256,
                schema_version="current-transfer-report/v0",
                artifact_id=sources.transfer["benchmark"]["id"],
                validation_status="accepted",
                claim_level="closed-circuit-current-transfer",
            ),
            "magnetics": _relative_reference(
                root,
                sources.magnetics_path,
                sources.magnetics_sha256,
                schema_version="magnetics-field-bundle-index/v0",
                artifact_id=sources.magnetics["benchmark"]["id"],
                validation_status="accepted",
                claim_level="closed-circuit-diode-self-field",
            ),
        },
        "coordinate_frames": {
            "semiconductor": {
                "id": "semiconductor-device-cartesian",
                "handedness": "right-handed",
                "axes": ["x", "y", "z"],
                "origin_m": [0.0, 0.0, 0.0],
                "coordinate_unit": "m",
            },
            "closed_circuit": {
                "id": "closed-circuit-cartesian",
                "handedness": "right-handed",
                "axes": ["x", "y", "z"],
                "origin_m": [0.0, 0.0, 0.0],
                "coordinate_unit": "m",
            },
            "magnetics": sources.magnetics["coordinate_frame"],
            "semiconductor_to_closed_circuit": {
                "kind": "identity-embedding",
                "matrix_row_major": _IDENTITY_4X4,
                "source_contract_sha256": transfer_contract_sha,
            },
        },
        "states": [
            {
                "id": state_id,
                "bias": bias,
                "semiconductor_state_id": state_id,
                "transfer_selected_state_id": sources.transfer["source"][
                    "selected_state_id"
                ],
                "magnetics_state_id": sources.magnetics_state["id"],
            }
        ],
        "field_catalog": _field_catalog(sources, state_id),
        "loading_policy": {
            "load_indexes_before_binary_data": True,
            "verify_sha256_before_use": True,
            "state_data_lazy": True,
            "analysis_values_authoritative": True,
            "renderer_may_repair_data": False,
        },
        "validation": {
            "status": "accepted",
            "claim_level": "content-integrity-and-state-linkage",
            "gates": [
                {"id": "semiconductor-index-and-chunks", "passed": True},
                {"id": "semiconductor-acceptance-report", "passed": True},
                {"id": "physical-current-transfer-report", "passed": True},
                {"id": "closed-circuit-current-field", "passed": True},
                {"id": "mfem-magnetics-index-and-fields", "passed": True},
                {"id": "mfem-magnetics-acceptance-report", "passed": True},
                {"id": "source-hash-chain", "passed": True},
                {"id": "state-and-bias-linkage", "passed": True},
                {"id": "si-frame-and-field-metadata", "passed": True},
            ],
            "warnings": [],
        },
        "limitations": [
            "This index composes immutable references; it does not validate new "
            "physics beyond the accepted upstream evidence.",
            "Only the selected stationary full-face symmetry state and its one-way "
            "closed-circuit self-field are indexed.",
            "No two-way magnetic transport, finite-contact edge effect, transient, "
            "thermal, or applied-field claim is made.",
        ],
    }


def compose_combined_bundle(
    output_path: Path,
    *,
    semiconductor_index_path: Path,
    semiconductor_index_sha256: str,
    current_transfer_report_path: Path,
    current_transfer_report_sha256: str,
    magnetics_index_path: Path,
    magnetics_index_sha256: str,
    state_id: str,
    canonical_command: str,
) -> dict[str, Any]:
    """Compose three accepted artifacts without copying or transforming fields."""
    if not canonical_command.strip():
        raise CombinedBundleContractError("canonical composition command is required")
    root = output_path.parent.resolve()
    if not root.is_dir():
        raise CombinedBundleContractError(
            "combined artifact root must already exist and contain the upstream chain"
        )
    if output_path.exists():
        raise CombinedBundleContractError("combined output index already exists")
    sources = _admit_sources(
        root,
        semiconductor_path=semiconductor_index_path.resolve(),
        semiconductor_sha256=semiconductor_index_sha256,
        transfer_path=current_transfer_report_path.resolve(),
        transfer_sha256=current_transfer_report_sha256,
        magnetics_path=magnetics_index_path.resolve(),
        magnetics_sha256=magnetics_index_sha256,
        state_id=state_id,
    )
    index = _build_index(root, sources, state_id, canonical_command)
    _schema_validate(index, COMBINED_SCHEMA_PATH, "combined index")
    staging_path = root / f".{output_path.name}.write-staging"
    if staging_path.exists():
        raise CombinedBundleContractError("combined output staging path already exists")
    try:
        _write_json_new(staging_path, index)
        if load_json(staging_path) != index:
            raise CombinedBundleContractError(
                "combined staged index changed during serialization"
            )
        os.replace(staging_path, output_path)
    except Exception:
        staging_path.unlink(missing_ok=True)
        raise
    return index


def validate_combined_bundle(index_path: Path) -> dict[str, Any]:
    """Recompute the complete hash/status/frame/state/field composition contract."""
    if not index_path.is_file():
        raise CombinedBundleContractError("combined index is missing")
    index = load_json(index_path)
    _schema_validate(index, COMBINED_SCHEMA_PATH, "combined index")
    if len(index["states"]) != 1:
        raise CombinedBundleContractError(
            "combined index v0 admits exactly one solved state per composition"
        )
    root = index_path.parent.resolve()
    artifacts = index["artifacts"]
    source_paths = {
        name: _safe_path(root, index_path, reference["path"], f"{name} index")
        for name, reference in artifacts.items()
    }
    for name, reference in artifacts.items():
        _verify_file(
            source_paths[name],
            reference["sha256"],
            f"{name} index",
            expected_bytes=reference["byte_length"],
        )
    state_id = index["states"][0]["id"]
    sources = _admit_sources(
        root,
        semiconductor_path=source_paths["semiconductor"],
        semiconductor_sha256=artifacts["semiconductor"]["sha256"],
        transfer_path=source_paths["current_transfer"],
        transfer_sha256=artifacts["current_transfer"]["sha256"],
        magnetics_path=source_paths["magnetics"],
        magnetics_sha256=artifacts["magnetics"]["sha256"],
        state_id=state_id,
    )
    expected = _build_index(
        root, sources, state_id, index["composition"]["canonical_command"]
    )
    if index != expected:
        raise CombinedBundleContractError(
            "combined metadata differs from the authoritative upstream artifacts"
        )
    return index


def _request_path(root: Path, path: Path) -> str:
    resolved = path.resolve()
    try:
        return resolved.relative_to(root).as_posix()
    except ValueError:
        return resolved.as_posix()


def _composition_request(
    *,
    root: Path,
    output_index_path: Path,
    semiconductor_index_path: Path,
    semiconductor_index_sha256: str,
    current_transfer_report_path: Path,
    current_transfer_report_sha256: str,
    magnetics_index_path: Path,
    magnetics_index_sha256: str,
    magnetics_validation_report_path: Path,
    magnetics_validation_report_sha256: str,
    state_id: str,
    canonical_command: str,
) -> dict[str, Any]:
    return {
        "schema_version": "combined-bundle-composition-request/v0",
        "operation": "content-addressed-reference-composition-only",
        "canonical_command": canonical_command,
        "artifact_root": ".",
        "output_index": _request_path(root, output_index_path),
        "selected_state_id": state_id,
        "sources": {
            "semiconductor_index": {
                "path": _request_path(root, semiconductor_index_path),
                "sha256": semiconductor_index_sha256,
            },
            "current_transfer_report": {
                "path": _request_path(root, current_transfer_report_path),
                "sha256": current_transfer_report_sha256,
            },
            "magnetics_index": {
                "path": _request_path(root, magnetics_index_path),
                "sha256": magnetics_index_sha256,
            },
            "magnetics_validation_report": {
                "path": _request_path(root, magnetics_validation_report_path),
                "sha256": magnetics_validation_report_sha256,
            },
        },
    }


def _composition_report(
    *,
    status: str,
    request_sha256: str,
    candidate_index: dict[str, Any] | None,
    failure: dict[str, str] | None,
) -> dict[str, Any]:
    admitted = status == "admitted"
    return {
        "$schema": (
            "https://physics-visualisations.local/schemas/"
            "combined-bundle-composition-report.schema.json"
        ),
        "schema_version": "combined-bundle-composition-report/v0",
        "status": status,
        "claim_level": ("publication-admitted" if admitted else "composition-rejected"),
        "operation": "content-addressed-reference-composition-only",
        "request_sha256": request_sha256,
        "candidate_index": candidate_index,
        "failure": failure,
        "limitations": [
            "Composition reopens accepted upstream evidence but does not add a new "
            "physics claim.",
            "No scientific field is copied, resampled, normalized, or solved by this "
            "operation.",
        ],
    }


def _publication_committed(
    output_path: Path,
    staging_path: Path,
    expected_sha256: str | None,
    expected_index: dict[str, Any] | None,
) -> bool:
    if (
        expected_sha256 is None
        or expected_index is None
        or staging_path.exists()
        or not output_path.is_file()
    ):
        return False
    try:
        return (
            _sha256_file(output_path) == expected_sha256
            and validate_combined_bundle(output_path) == expected_index
        )
    except Exception:
        return False


def publish_combined_bundle(
    *,
    artifact_root: Path,
    output_index_path: Path,
    evidence_dir: Path,
    semiconductor_index_path: Path,
    semiconductor_index_sha256: str,
    current_transfer_report_path: Path,
    current_transfer_report_sha256: str,
    magnetics_index_path: Path,
    magnetics_index_sha256: str,
    magnetics_validation_report_path: Path,
    magnetics_validation_report_sha256: str,
    state_id: str,
    canonical_command: str,
) -> dict[str, Any]:
    """Stage, independently reopen, and atomically publish one combined index.

    The non-empty artifact root owns the immutable upstream chain and the final
    relocatable index.  The caller-supplied evidence directory must be fresh; a
    rejection is retained there and can never be mistaken for an accepted index.
    """
    root = artifact_root.resolve()
    output_path = output_index_path.resolve()
    evidence_path = evidence_dir.resolve()
    source_paths = (
        semiconductor_index_path.resolve(),
        current_transfer_report_path.resolve(),
        magnetics_index_path.resolve(),
        magnetics_validation_report_path.resolve(),
    )
    if evidence_path.exists():
        raise CombinedBundleContractError(
            "composition evidence directory must not already exist"
        )
    if not evidence_path.parent.is_dir():
        raise CombinedBundleContractError(
            "composition evidence parent directory must already exist"
        )
    evidence_path.mkdir()
    request = _composition_request(
        root=root,
        output_index_path=output_path,
        semiconductor_index_path=source_paths[0],
        semiconductor_index_sha256=semiconductor_index_sha256,
        current_transfer_report_path=source_paths[1],
        current_transfer_report_sha256=current_transfer_report_sha256,
        magnetics_index_path=source_paths[2],
        magnetics_index_sha256=magnetics_index_sha256,
        magnetics_validation_report_path=source_paths[3],
        magnetics_validation_report_sha256=magnetics_validation_report_sha256,
        state_id=state_id,
        canonical_command=canonical_command,
    )
    request_sha256 = _write_json_new(
        evidence_path / "composition-request.json", request
    )
    stage = "preflight"
    staging_path = root / f".{output_path.name}.staging"
    staging_owned = False
    report_path = evidence_path / "composition-report.json"
    staged_sha256: str | None = None
    index: dict[str, Any] | None = None
    admitted_report: dict[str, Any] | None = None
    try:
        if not root.is_dir():
            raise CombinedBundleContractError("artifact root must already exist")
        if not canonical_command.strip():
            raise CombinedBundleContractError(
                "canonical composition command is required"
            )
        if not state_id.strip():
            raise CombinedBundleContractError("selected state id is required")
        if output_path.parent != root:
            raise CombinedBundleContractError(
                "final combined index must be directly below the artifact root"
            )
        if output_path.exists():
            raise CombinedBundleContractError(
                "final combined index already exists; publication never overwrites"
            )
        if staging_path.exists():
            raise CombinedBundleContractError(
                "combined publication staging path already exists"
            )
        if evidence_path in (root, output_path, staging_path):
            raise CombinedBundleContractError(
                "composition evidence must be separate from the artifact root/index"
            )
        for source_path in source_paths:
            try:
                source_path.relative_to(root)
            except ValueError as error:
                raise CombinedBundleContractError(
                    "every production source must be below the artifact root"
                ) from error

        stage = "admission"
        sources = _admit_sources(
            root,
            semiconductor_path=source_paths[0],
            semiconductor_sha256=semiconductor_index_sha256,
            transfer_path=source_paths[1],
            transfer_sha256=current_transfer_report_sha256,
            magnetics_path=source_paths[2],
            magnetics_sha256=magnetics_index_sha256,
            state_id=state_id,
            magnetics_report_path=source_paths[3],
            magnetics_report_sha256=magnetics_validation_report_sha256,
        )
        index = _build_index(root, sources, state_id, canonical_command)
        _schema_validate(index, COMBINED_SCHEMA_PATH, "combined index")

        stage = "staging"
        staged_sha256 = _write_json_new(staging_path, index)
        staging_owned = True

        stage = "validation"
        if validate_combined_bundle(staging_path) != index:
            raise CombinedBundleContractError(
                "staged combined index differs after independent reopening"
            )

        admitted_report = _composition_report(
            status="admitted",
            request_sha256=request_sha256,
            candidate_index={
                "path": output_path.name,
                "sha256": staged_sha256,
                "byte_length": staging_path.stat().st_size,
            },
            failure=None,
        )
        _schema_validate(
            admitted_report,
            COMPOSITION_REPORT_SCHEMA_PATH,
            "combined composition report",
        )
        _write_json_new(report_path, admitted_report)
        _write_checksums(evidence_path)

        stage = "publication"
        os.replace(staging_path, output_path)
        return admitted_report
    except Exception as error:
        if (
            stage == "publication"
            and admitted_report is not None
            and _publication_committed(output_path, staging_path, staged_sha256, index)
        ):
            # A platform wrapper may report an error after rename committed.  The
            # exact validated output is authoritative; do not mislabel it rejected.
            return admitted_report
        if staging_owned:
            staging_path.unlink(missing_ok=True)
        report_path.unlink(missing_ok=True)
        (evidence_path / "SHA256SUMS").unlink(missing_ok=True)
        rejected_report = _composition_report(
            status="rejected",
            request_sha256=request_sha256,
            candidate_index=None,
            failure={
                "stage": stage,
                "error_type": type(error).__name__,
                "message": str(error) or type(error).__name__,
            },
        )
        _schema_validate(
            rejected_report,
            COMPOSITION_REPORT_SCHEMA_PATH,
            "combined composition rejection report",
        )
        _write_json_new(report_path, rejected_report)
        _write_checksums(evidence_path)
        return rejected_report


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    compose = subparsers.add_parser(
        "compose", help="atomically publish an admitted production combined index"
    )
    compose.add_argument("--artifact-root", type=Path, required=True)
    compose.add_argument("--output-index", type=Path, required=True)
    compose.add_argument("--evidence-dir", type=Path, required=True)
    compose.add_argument("--semiconductor-index", type=Path, required=True)
    compose.add_argument("--semiconductor-index-sha256", required=True)
    compose.add_argument("--current-transfer-report", type=Path, required=True)
    compose.add_argument("--current-transfer-report-sha256", required=True)
    compose.add_argument("--magnetics-index", type=Path, required=True)
    compose.add_argument("--magnetics-index-sha256", required=True)
    compose.add_argument("--magnetics-validation-report", type=Path, required=True)
    compose.add_argument("--magnetics-validation-report-sha256", required=True)
    compose.add_argument("--state", required=True)
    validate = subparsers.add_parser(
        "validate", help="reopen an already published combined index"
    )
    validate.add_argument("--input", type=Path, required=True)
    return parser


def main(argv: list[str] | None = None) -> int:
    arguments = list(sys.argv[1:] if argv is None else argv)
    args = _parser().parse_args(arguments)
    if args.command == "validate":
        validate_combined_bundle(args.input)
        print("accepted combined field-bundle index")
        return 0
    canonical_command = shlex.join(
        ["python", "-m", "physics_visualisations.combined_bundle", *arguments]
    )
    try:
        report = publish_combined_bundle(
            artifact_root=args.artifact_root,
            output_index_path=args.output_index,
            evidence_dir=args.evidence_dir,
            semiconductor_index_path=args.semiconductor_index,
            semiconductor_index_sha256=args.semiconductor_index_sha256,
            current_transfer_report_path=args.current_transfer_report,
            current_transfer_report_sha256=args.current_transfer_report_sha256,
            magnetics_index_path=args.magnetics_index,
            magnetics_index_sha256=args.magnetics_index_sha256,
            magnetics_validation_report_path=args.magnetics_validation_report,
            magnetics_validation_report_sha256=(
                args.magnetics_validation_report_sha256
            ),
            state_id=args.state,
            canonical_command=canonical_command,
        )
    except CombinedBundleContractError as error:
        print(f"combined composition precondition failed: {error}", file=sys.stderr)
        return 2
    if report["status"] != "admitted":
        failure = report["failure"]
        print(
            f"combined composition rejected during {failure['stage']}: "
            f"{failure['message']}",
            file=sys.stderr,
        )
        return 1
    print(f"published accepted combined index: {args.output_index}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
