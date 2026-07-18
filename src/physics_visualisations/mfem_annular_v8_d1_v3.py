"""Hash-distinct v8 D1 successor with an outer-only source projector.

The v2 solve and its reporting failure remain immutable.  This successor
changes one scientific axis: the upstream MFEM divergence-free projector uses
the same physical outer-boundary marker as Tesla's curl-curl problem.  It also
repairs evidence plumbing and replays the sealed v2 artifacts without a solve
before a new one-shot run can start.
"""

from __future__ import annotations

import argparse
import copy
import json
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path
from typing import Any

from . import mfem_annular_v8_d1 as v1
from .io import load_json

ROOT = Path(__file__).resolve().parents[2]
CONTRACT_PATH = ROOT / "benchmarks/mfem-annular-loop-v8-d1-v3.json"
CONTRACT_SCHEMA_PATH = ROOT / "schemas/mfem-annular-v8-d1-v3.schema.json"
PREFLIGHT_SCHEMA_PATH = ROOT / "schemas/mfem-annular-v8-d1-preflight-v3.schema.json"
PRODUCER_SCHEMA_PATH = ROOT / "schemas/mfem-annular-v8-d1-producer-v3.schema.json"
REPORT_SCHEMA_PATH = ROOT / "schemas/mfem-annular-v8-d1-report-v3.schema.json"
VALIDATION_SCHEMA_PATH = ROOT / "schemas/mfem-annular-v8-d1-validation-v3.schema.json"
IMAGE_TAG = "physics-visualisations-mfem-annular-v8-d1:v3"
IMAGE_ID = "sha256:5bf9be1a19fbd818795b8c4ba2d60186801ae4ce087390124599c486a8ee948e"
PRODUCER_EXECUTABLE = "/opt/mfem-v4.9/bin/mfem-annular-v8-d1-v3"
PRODUCER_EXECUTABLE_SHA256 = (
    "960edf94ee9377a16e47c9ab02fbf0170301f34889c466db46b5a81963953495"
)
PREFLIGHT_EXECUTABLE = "/opt/mfem-v4.9/bin/mfem-annular-v8-d1-preflight-v2"
PREFLIGHT_EXECUTABLE_SHA256 = (
    "63001364d564faef7e07ccb16b531f425fef46569c3a513c6777c900634067c6"
)
OUTPUT_NAME = "2026-07-18-mfem-annular-loop-v8-d1-v3"
MODULE_NAME = "physics_visualisations.mfem_annular_v8_d1_v3"
V2_BUNDLE = ROOT / "runs/2026-07-18-mfem-annular-loop-v8-d1-v2"
V2_PRODUCER_SEAL_SHA256 = (
    "a11eff1ed46c1f0d8d178868bf2fcb77eda36b94a6f3338effcb9dbffc4c3505"
)
V1_PRODUCER_SEAL_SHA256 = (
    "c36fda9f29b944dbc12f6dc55b668a6c0c6698b6122204d9872cbd58a6fa804f"
)

_BASE_PREFLIGHT_SCHEMA = ROOT / "schemas/mfem-annular-v8-d1-preflight.schema.json"
_BASE_PRODUCER_SCHEMA = ROOT / "schemas/mfem-annular-v8-d1-producer.schema.json"
_ORIGINAL_SCHEMA_VALIDATE = v1._schema_validate
_ORIGINAL_WRITE_JSON = v1.write_json
_ORIGINAL_SCIENTIFIC_AND_GATES = v1._scientific_and_gates


def _source() -> dict[str, Any]:
    """Return the shared analytic-oracle key, distinct from the CLI spelling."""
    return {
        "profile": "smooth-compact-polynomial-cross-section",
        "inner_radius_m": 0.2,
        "outer_radius_m": 0.3,
        "axial_min_m": -0.05,
        "axial_max_m": 0.05,
        "current_a": 1.0,
        "normalization_coefficient": 36.0,
    }


def _normalized_preflight(value: dict[str, Any]) -> dict[str, Any]:
    normalized = copy.deepcopy(value)
    mesh = normalized["mesh"]
    mesh["declared_polygonal_source_volume_m3"] = mesh[
        "retained_d0_source_volume_m3"
    ]
    return normalized


def _assert_disk_identity(
    preflight_value: dict[str, Any], producer: dict[str, Any]
) -> None:
    expected = [(102, 0.0), (103, 0.1), (104, 0.2)]
    observed = [
        (int(disk["attribute"]), float(disk["z_m"]))
        for disk in producer["observation_disks"]
    ]
    if observed != expected:
        raise v1.D1Error("D1 observation-disk attribute/z identity changed")
    areas = preflight_value["mesh"]["surface_areas_m2"]
    if not (areas["102"] == areas["103"] == areas["104"]):
        raise v1.D1Error("D1 observation-disk polygonal areas differ")


def _scientific_and_gates(
    contract: dict[str, Any],
    preflight_value: dict[str, Any],
    producer: dict[str, Any],
    metrics: dict[str, Any],
    solver_stdout: str,
    wall_elapsed_s: float,
    memory_peak_bytes: int,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    v1.validate_preflight(preflight_value)
    v1.validate_producer(producer)
    _assert_disk_identity(preflight_value, producer)
    references = v1._oracle_references(contract)
    if [float(reference["z_m"]) for reference in references] != [0.0, 0.1, 0.2]:
        raise v1.D1Error("accepted D0 oracle z identity changed")
    marker = [1] + [0] * 103
    if producer.get("source_projector_boundary_marker") != marker:
        raise v1.D1Error("effective source-projector boundary marker changed")
    scientific, gates = _ORIGINAL_SCIENTIFIC_AND_GATES(
        contract,
        _normalized_preflight(preflight_value),
        producer,
        metrics,
        solver_stdout,
        wall_elapsed_s,
        memory_peak_bytes,
    )
    scientific["source_projector_boundary_marker"] = marker
    gates.insert(
        3,
        v1._gate(
            "source-projector:outer-only-boundary-marker",
            float(producer["source_projector_boundary_marker"] == marker),
            1.0,
            comparison="==",
        ),
    )
    return scientific, gates


def _solver_stdout(bundle: Path) -> str:
    log = (bundle / "solver.log").read_text(encoding="utf-8")
    start = "stdout:\n"
    end = "\nstderr:\n"
    if start not in log or end not in log:
        raise v1.D1Error("sealed v2 solver-log framing changed")
    return log.split(start, 1)[1].split(end, 1)[0]


def replay_rejected_v2(contract: dict[str, Any]) -> dict[str, Any]:
    """Exercise full v1 gate construction from v2 bytes without numerical work."""
    v1._verify_manifest(
        V2_BUNDLE,
        "SHA256SUMS",
        {"validation-report.json", "VALIDATION_SHA256SUMS"},
    )
    if v1._sha256_file(V2_BUNDLE / "SHA256SUMS") != V2_PRODUCER_SEAL_SHA256:
        raise v1.D1Error("sealed v2 producer manifest identity changed")
    preflight_value = load_json(V2_BUNDLE / "preflight.json")
    legacy_preflight = _normalized_preflight(preflight_value)
    legacy_preflight["schema_version"] = "mfem-annular-v8-d1-mesh-preflight/v0"
    legacy_preflight["mesh"].pop("retained_d0_source_volume_m3")
    producer = load_json(V2_BUNDLE / "producer-observables.json")
    metrics = load_json(V2_BUNDLE / "metrics.json")
    memory_peak = int(
        (V2_BUNDLE / "container-memory-peak-bytes.txt")
        .read_text(encoding="utf-8")
        .strip()
    )
    saved_preflight_schema = v1.PREFLIGHT_SCHEMA_PATH
    saved_producer_schema = v1.PRODUCER_SCHEMA_PATH
    saved_source = v1._source
    try:
        v1.PREFLIGHT_SCHEMA_PATH = _BASE_PREFLIGHT_SCHEMA
        v1.PRODUCER_SCHEMA_PATH = _BASE_PRODUCER_SCHEMA
        v1._source = _source
        _, gates = _ORIGINAL_SCIENTIFIC_AND_GATES(
            contract,
            legacy_preflight,
            producer,
            metrics,
            _solver_stdout(V2_BUNDLE),
            0.0,
            memory_peak,
        )
    finally:
        v1.PREFLIGHT_SCHEMA_PATH = saved_preflight_schema
        v1.PRODUCER_SCHEMA_PATH = saved_producer_schema
        v1._source = saved_source
    failed = {gate["id"] for gate in gates if not gate["passed"]}
    expected_failed = {
        "primary:relative-residual",
        "primary:configured-tolerance",
        "source:gradient-compatibility-outer-only",
        "source:clean-weak-divergence-outer-only",
        "field:div-B",
        "Ampere:conformal-discrete-curl-H-flux",
        "disk-102:analytic-average-Bz",
        "disk-103:analytic-average-Bz",
        "disk-104:analytic-average-Bz",
    }
    if failed != expected_failed:
        raise v1.D1Error("sealed v2 no-solve gate replay changed")
    return {
        "producer_seal_sha256": V2_PRODUCER_SEAL_SHA256,
        "full_gate_construction_exercised": True,
        "pde_solve_run": False,
        "failed_gate_count": len(failed),
        "failed_gate_ids": sorted(failed),
    }


@contextmanager
def _configured() -> Iterator[None]:
    def schema_validate(value: dict[str, Any], schema: Path, label: str) -> None:
        if label == "D1 report":
            value["$schema"] = "../../schemas/mfem-annular-v8-d1-report-v3.schema.json"
            value["schema_version"] = "mfem-annular-v8-d1-report/v3"
            value["lineage"].update(
                {
                    "rejected_v1_producer_seal_sha256": V1_PRODUCER_SEAL_SHA256,
                    "rejected_v2_producer_seal_sha256": V2_PRODUCER_SEAL_SHA256,
                    "scientific_successor_axis": (
                        "outer-only-source-projector-boundary-marker"
                    ),
                }
            )
        elif label == "D1 validation":
            value["schema_version"] = "mfem-annular-v8-d1-validation/v3"
            value["rejected_v1_producer_seal_sha256"] = V1_PRODUCER_SEAL_SHA256
            value["rejected_v2_producer_seal_sha256"] = V2_PRODUCER_SEAL_SHA256
            value["sealed_v2_full_gate_replay_without_solve"] = True
        _ORIGINAL_SCHEMA_VALIDATE(value, schema, label)

    def write_json(path: Path, value: Any) -> None:
        if path.name == "commands.json":
            value["producing_command"] = (
                "uv run --frozen python -m physics_visualisations."
                f"mfem_annular_v8_d1_v3 run --output-dir runs/{OUTPUT_NAME}"
            )
        elif path.name == "failure.json":
            value["schema_version"] = "mfem-annular-v8-d1-failure/v3"
            value["rejected_v1_producer_seal_sha256"] = V1_PRODUCER_SEAL_SHA256
            value["rejected_v2_producer_seal_sha256"] = V2_PRODUCER_SEAL_SHA256
        _ORIGINAL_WRITE_JSON(path, value)

    names = {
        "CONTRACT_PATH": CONTRACT_PATH,
        "CONTRACT_SCHEMA_PATH": CONTRACT_SCHEMA_PATH,
        "PREFLIGHT_SCHEMA_PATH": PREFLIGHT_SCHEMA_PATH,
        "PRODUCER_SCHEMA_PATH": PRODUCER_SCHEMA_PATH,
        "REPORT_SCHEMA_PATH": REPORT_SCHEMA_PATH,
        "VALIDATION_SCHEMA_PATH": VALIDATION_SCHEMA_PATH,
        "IMAGE_TAG": IMAGE_TAG,
        "IMAGE_ID": IMAGE_ID,
        "PRODUCER_EXECUTABLE": PRODUCER_EXECUTABLE,
        "PRODUCER_EXECUTABLE_SHA256": PRODUCER_EXECUTABLE_SHA256,
        "PREFLIGHT_EXECUTABLE": PREFLIGHT_EXECUTABLE,
        "PREFLIGHT_EXECUTABLE_SHA256": PREFLIGHT_EXECUTABLE_SHA256,
        "OUTPUT_NAME": OUTPUT_NAME,
        "MODULE_NAME": MODULE_NAME,
        "_source": _source,
        "_scientific_and_gates": _scientific_and_gates,
        "_schema_validate": schema_validate,
        "write_json": write_json,
    }
    saved = {name: getattr(v1, name) for name in names}
    try:
        for name, value in names.items():
            setattr(v1, name, value)
        yield
    finally:
        for name, value in saved.items():
            setattr(v1, name, value)


def _load_contract_configured(path: Path) -> dict[str, Any]:
    contract = v1.load_contract(path)
    for group in ("rejected_v1", "rejected_v2"):
        for name, reference in contract[group].items():
            if isinstance(reference, dict):
                v1._resolve(reference, f"{group} {name}")
    if contract["scientific_successor_axis"] != (
        "outer-only-source-projector-boundary-marker"
    ):
        raise v1.D1Error("v3 scientific successor axis changed")
    return contract


def load_contract(path: Path = CONTRACT_PATH) -> dict[str, Any]:
    with _configured():
        return _load_contract_configured(path)


def preflight(path: Path = CONTRACT_PATH) -> dict[str, Any]:
    with _configured():
        contract = _load_contract_configured(path)
        result = v1.preflight(path)
        result["sealed_v2_replay"] = replay_rejected_v2(contract)
        result["report_source_key_contract"] = (
            _source()["normalization_coefficient"] == 36.0
        )
        return result


def run(contract_path: Path, output_dir: Path) -> Path:
    with _configured():
        contract = _load_contract_configured(contract_path)
        replay_rejected_v2(contract)
        return v1.run(contract_path, output_dir)


def validate_run(output_dir: Path, contract_path: Path = CONTRACT_PATH) -> Path:
    with _configured():
        contract = _load_contract_configured(contract_path)
        replay_rejected_v2(contract)
        return v1.validate_run(output_dir, contract_path)


def reopen(output_dir: Path, contract_path: Path = CONTRACT_PATH) -> dict[str, Any]:
    with _configured():
        _load_contract_configured(contract_path)
        return v1.reopen(output_dir, contract_path)


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--benchmark", type=Path, default=CONTRACT_PATH)
    subparsers = parser.add_subparsers(dest="command", required=True)
    subparsers.add_parser("preflight")
    subparsers.add_parser("replay-v2")
    for name in ("run", "validate", "reopen"):
        command = subparsers.add_parser(name)
        command.add_argument("--output-dir", type=Path, required=True)
    return parser


def main() -> int:
    args = _parser().parse_args()
    if args.command == "preflight":
        value = preflight(args.benchmark)
    elif args.command == "replay-v2":
        value = replay_rejected_v2(load_contract(args.benchmark))
    elif args.command == "run":
        print(run(args.benchmark, args.output_dir))
        return 0
    elif args.command == "validate":
        print(validate_run(args.output_dir, args.benchmark))
        return 0
    else:
        value = reopen(args.output_dir, args.benchmark)
    print(json.dumps(value, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
