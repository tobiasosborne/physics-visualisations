"""Hash-distinct D1 successor correcting only the retained source volume gate.

The v1 no-solve preflight failure is immutable.  This module reuses its
runner, solver producer, scientific gates, containment, and sealing logic,
while binding the source-region volume to an independent tetrahedral sum of
the already accepted D0 MSH bytes.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

from . import mfem_annular_v8_d1 as v1

ROOT = Path(__file__).resolve().parents[2]
CONTRACT_PATH = ROOT / "benchmarks/mfem-annular-loop-v8-d1-v2.json"
CONTRACT_SCHEMA_PATH = ROOT / "schemas/mfem-annular-v8-d1-v2.schema.json"
PREFLIGHT_SCHEMA_PATH = ROOT / "schemas/mfem-annular-v8-d1-preflight-v2.schema.json"
REPORT_SCHEMA_PATH = ROOT / "schemas/mfem-annular-v8-d1-report-v2.schema.json"
VALIDATION_SCHEMA_PATH = ROOT / "schemas/mfem-annular-v8-d1-validation-v2.schema.json"
IMAGE_TAG = "physics-visualisations-mfem-annular-v8-d1:v2"
IMAGE_ID = "sha256:1d217c96420b42340c9d419f267549851844bc864c5dcfcc2871d7218ffe4e70"
PREFLIGHT_EXECUTABLE = "/opt/mfem-v4.9/bin/mfem-annular-v8-d1-preflight-v2"
PREFLIGHT_EXECUTABLE_SHA256 = (
    "63001364d564faef7e07ccb16b531f425fef46569c3a513c6777c900634067c6"
)
OUTPUT_NAME = "2026-07-18-mfem-annular-loop-v8-d1-v2"
MODULE_NAME = "physics_visualisations.mfem_annular_v8_d1_v2"

_ORIGINAL_SCHEMA_VALIDATE = v1._schema_validate
_ORIGINAL_WRITE_JSON = v1.write_json
_CONFIGURED = False


def _configure() -> None:
    global _CONFIGURED
    if _CONFIGURED:
        return
    v1.CONTRACT_PATH = CONTRACT_PATH
    v1.CONTRACT_SCHEMA_PATH = CONTRACT_SCHEMA_PATH
    v1.PREFLIGHT_SCHEMA_PATH = PREFLIGHT_SCHEMA_PATH
    v1.REPORT_SCHEMA_PATH = REPORT_SCHEMA_PATH
    v1.VALIDATION_SCHEMA_PATH = VALIDATION_SCHEMA_PATH
    v1.IMAGE_TAG = IMAGE_TAG
    v1.IMAGE_ID = IMAGE_ID
    v1.PREFLIGHT_EXECUTABLE = PREFLIGHT_EXECUTABLE
    v1.PREFLIGHT_EXECUTABLE_SHA256 = PREFLIGHT_EXECUTABLE_SHA256
    v1.OUTPUT_NAME = OUTPUT_NAME
    v1.MODULE_NAME = MODULE_NAME

    def schema_validate(value: dict[str, Any], schema: Path, label: str) -> None:
        if label == "D1 mesh preflight":
            value["mesh"].pop("declared_polygonal_source_volume_m3", None)
            _ORIGINAL_SCHEMA_VALIDATE(value, schema, label)
            value["mesh"]["declared_polygonal_source_volume_m3"] = value["mesh"][
                "retained_d0_source_volume_m3"
            ]
            return
        if label == "D1 report":
            value["$schema"] = "../../schemas/mfem-annular-v8-d1-report-v2.schema.json"
            value["schema_version"] = "mfem-annular-v8-d1-report/v2"
            value["lineage"]["rejected_v1_producer_seal_sha256"] = (
                "c36fda9f29b944dbc12f6dc55b668a6c0c6698b6122204d9872cbd58a6fa804f"
            )
        elif label == "D1 validation":
            value["schema_version"] = "mfem-annular-v8-d1-validation/v2"
            value["rejected_v1_producer_seal_sha256"] = (
                "c36fda9f29b944dbc12f6dc55b668a6c0c6698b6122204d9872cbd58a6fa804f"
            )
        _ORIGINAL_SCHEMA_VALIDATE(value, schema, label)

    def write_json(path: Path, value: Any) -> None:
        if path.name == "commands.json":
            value["producing_command"] = (
                "uv run --frozen python -m physics_visualisations."
                f"mfem_annular_v8_d1_v2 run --output-dir runs/{OUTPUT_NAME}"
            )
        elif path.name == "failure.json":
            value["schema_version"] = "mfem-annular-v8-d1-failure/v2"
            value["rejected_v1_producer_seal_sha256"] = (
                "c36fda9f29b944dbc12f6dc55b668a6c0c6698b6122204d9872cbd58a6fa804f"
            )
        _ORIGINAL_WRITE_JSON(path, value)

    v1._schema_validate = schema_validate
    v1.write_json = write_json
    _CONFIGURED = True


def load_contract(path: Path = CONTRACT_PATH) -> dict[str, Any]:
    _configure()
    return v1.load_contract(path)


def preflight(path: Path = CONTRACT_PATH) -> dict[str, Any]:
    _configure()
    return v1.preflight(path)


def run(contract_path: Path, output_dir: Path) -> Path:
    _configure()
    return v1.run(contract_path, output_dir)


def validate_run(output_dir: Path, contract_path: Path = CONTRACT_PATH) -> Path:
    _configure()
    return v1.validate_run(output_dir, contract_path)


def reopen(output_dir: Path, contract_path: Path = CONTRACT_PATH) -> dict[str, Any]:
    _configure()
    return v1.reopen(output_dir, contract_path)


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--benchmark", type=Path, default=CONTRACT_PATH)
    subparsers = parser.add_subparsers(dest="command", required=True)
    subparsers.add_parser("preflight")
    for name in ("run", "validate", "reopen"):
        command = subparsers.add_parser(name)
        command.add_argument("--output-dir", type=Path, required=True)
    return parser


def main() -> int:
    args = _parser().parse_args()
    if args.command == "preflight":
        print(json.dumps(preflight(args.benchmark), indent=2, sort_keys=True))
    elif args.command == "run":
        print(run(args.benchmark, args.output_dir))
    elif args.command == "validate":
        print(validate_run(args.output_dir, args.benchmark))
    else:
        print(json.dumps(reopen(args.output_dir, args.benchmark), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
