"""Offline-only coordinate-matching correction for the completed v5 evidence."""

from __future__ import annotations

import argparse
import copy
import tempfile
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator

from . import charge_transport_3d_tracer_v5_evidence as v5
from .io import json_bytes, load_json, sha256_bytes

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CORRECTION = (
    ROOT / "benchmarks" / "pn-junction-charge-transport-3d-tracer-v5-evidence-v1.json"
)
DEFAULT_RUN_DIR = v5.DEFAULT_RUN_DIR
DEFAULT_REPORT = v5.DEFAULT_REPORT
CORRECTION_SCHEMA = (
    ROOT / "schemas" / "benchmark-charge-transport-3d-tracer-v5-evidence-v1.schema.json"
)

_ORIGINAL_VALIDATE_RESULT = v5._validate_result
_ORIGINAL_DEVSIM_2D_METRICS = v5._devsim_2d_metrics
_ORIGINAL_COPY_FRESH = v5._copy_fresh


class ChargeTransport3DV5EvidenceV1Error(RuntimeError):
    """Raised when the offline evidence correction exceeds its frozen scope."""


def _sha256(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def _root_path(relative: str) -> Path:
    path = (ROOT / relative).resolve()
    if not path.is_relative_to(ROOT):
        raise ChargeTransport3DV5EvidenceV1Error(f"path escapes root: {relative}")
    return path


def _verify_hash(evidence: dict[str, Any]) -> Path:
    path = _root_path(evidence["path"])
    if not path.is_file() or _sha256(path) != evidence["sha256"]:
        raise ChargeTransport3DV5EvidenceV1Error(f"hash mismatch: {evidence['path']}")
    if "byte_length" in evidence and path.stat().st_size != evidence["byte_length"]:
        raise ChargeTransport3DV5EvidenceV1Error(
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
        raise ChargeTransport3DV5EvidenceV1Error(
            f"schema violation at {location}: {error.message}"
        )


def _match_coordinates(
    contract: dict[str, Any], result: dict[str, Any]
) -> tuple[dict[str, Any], int]:
    """Return an in-memory coordinate-key normalization and mismatch count."""
    normalized = copy.deepcopy(result)
    geometry = contract["geometry"]
    expected_x = [geometry["length_m"] * index / 16 for index in range(17)]
    expected_y = [0.0, geometry["width_m"]]
    expected_z = [0.0, geometry["depth_m"]]
    mismatch_count = 0
    for state in normalized["states"]:
        inventory: set[tuple[float, float, float]] = set()
        for coordinate in state["raw_nodes"]["coordinates_m"]:
            matched = []
            for axis_value, candidates in zip(
                coordinate, (expected_x, expected_y, expected_z), strict=True
            ):
                axis_matches = [
                    candidate
                    for candidate in candidates
                    if v5._close(axis_value, candidate)
                ]
                if len(axis_matches) != 1:
                    raise ChargeTransport3DV5EvidenceV1Error(
                        "raw coordinate does not match exactly one frozen "
                        "tensor coordinate"
                    )
                matched.append(axis_matches[0])
            matched_tuple = tuple(matched)
            if tuple(coordinate) != matched_tuple:
                mismatch_count += 1
            coordinate[:] = matched
            inventory.add(matched_tuple)
        if len(inventory) != contract["mesh"]["expected_node_count"]:
            raise ChargeTransport3DV5EvidenceV1Error(
                "coordinate correction is not a tensor-inventory bijection"
            )
    if mismatch_count == 0:
        raise ChargeTransport3DV5EvidenceV1Error(
            "original binary64 coordinate blocker is no longer present"
        )
    return normalized, mismatch_count


def _corrected_validate_result(
    contract: dict[str, Any], result_path: Path, benchmark_sha256: str
) -> dict[str, Any]:
    original = load_json(result_path)
    normalized, _ = _match_coordinates(contract, original)
    with tempfile.TemporaryDirectory(
        prefix="physics-visualisations-v5-evidence-"
    ) as tmp:
        normalized_path = Path(tmp) / "coordinate-key-normalized.json"
        normalized_path.write_bytes(json_bytes(normalized))
        _ORIGINAL_VALIDATE_RESULT(contract, normalized_path, benchmark_sha256)
    return original


def _corrected_devsim_2d_metrics(
    contract: dict[str, Any], result: dict[str, Any]
) -> dict[str, float]:
    normalized, _ = _match_coordinates(contract, result)
    return _ORIGINAL_DEVSIM_2D_METRICS(contract, normalized)


def _reuse_identical_copy(source: Path, destination: Path) -> None:
    if destination.exists():
        if destination.is_file() and destination.read_bytes() == source.read_bytes():
            return
        raise ChargeTransport3DV5EvidenceV1Error(
            f"existing interrupted-seal copy differs: {destination}"
        )
    _ORIGINAL_COPY_FRESH(source, destination)


def _install_correction() -> None:
    v5._validate_result = _corrected_validate_result
    v5._devsim_2d_metrics = _corrected_devsim_2d_metrics
    v5._copy_fresh = _reuse_identical_copy


def validate_correction(correction_path: Path) -> dict[str, Any]:
    correction = load_json(correction_path)
    _validate_schema(correction)
    _verify_hash(correction["original_benchmark"])
    _verify_hash(correction["schema"])
    _verify_hash(correction["validator"])
    for evidence in correction["raw_evidence"].values():
        _verify_hash(evidence)
    contract = load_json(_verify_hash(correction["original_benchmark"]))
    v5._validate_contract(contract)
    raw_result = load_json(_verify_hash(correction["raw_evidence"]["result"]))
    _, mismatch_count = _match_coordinates(contract, raw_result)
    if mismatch_count <= 0:
        raise ChargeTransport3DV5EvidenceV1Error("coordinate blocker not reproduced")
    return correction


def seal_screen(correction_path: Path, run_dir: Path) -> dict[str, Any]:
    correction = validate_correction(correction_path)
    correction_copy = run_dir / "evidence-correction.json"
    if correction_copy.exists():
        raise ChargeTransport3DV5EvidenceV1Error("correction copy already exists")
    correction_copy.write_bytes(correction_path.read_bytes())
    _install_correction()
    return v5.seal_screen(_verify_hash(correction["original_benchmark"]), run_dir)


def validate_screen(correction_path: Path, report_path: Path) -> dict[str, Any]:
    correction = validate_correction(correction_path)
    correction_copy = report_path.parent / "evidence-correction.json"
    if (
        not correction_copy.is_file()
        or correction_copy.read_bytes() != correction_path.read_bytes()
    ):
        raise ChargeTransport3DV5EvidenceV1Error("sealed correction copy changed")
    _install_correction()
    return v5.validate_screen(
        _verify_hash(correction["original_benchmark"]), report_path
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    contract = commands.add_parser("contract")
    contract.add_argument("--correction", type=Path, default=DEFAULT_CORRECTION)
    seal = commands.add_parser("seal-screen")
    seal.add_argument("--correction", type=Path, default=DEFAULT_CORRECTION)
    seal.add_argument("--run-dir", type=Path, default=DEFAULT_RUN_DIR)
    screen = commands.add_parser("screen")
    screen.add_argument("--correction", type=Path, default=DEFAULT_CORRECTION)
    screen.add_argument("--report", type=Path, default=DEFAULT_REPORT)
    args = parser.parse_args()
    try:
        if args.command == "contract":
            value = validate_correction(args.correction)
            print(f"validated {value['id']} correction")
        elif args.command == "seal-screen":
            value = seal_screen(args.correction, args.run_dir)
            print(f"sealed {value['status']}: {value['decision']}")
        else:
            value = validate_screen(args.correction, args.report)
            print(f"validated {value['status']}: {value['decision']}")
    except (
        ChargeTransport3DV5EvidenceV1Error,
        v5.ChargeTransport3DV5EvidenceError,
    ) as error:
        parser.exit(1, f"ChargeTransport v5 evidence-v1 invalid: {error}\n")


if __name__ == "__main__":
    main()
