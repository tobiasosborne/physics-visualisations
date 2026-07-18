"""Non-interactive command-line entry points for the tracer pipeline."""

from __future__ import annotations

import argparse
import hashlib
import platform
import shutil
from pathlib import Path

from .benchmark import load_benchmark
from .devsim_adapter import run_devsim
from .io import load_json, sha256_bytes, write_json
from .validation import finalize_bundle, validate_bundle


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="physics-vis")
    commands = parser.add_subparsers(dest="command", required=True)

    generate = commands.add_parser("generate", help="solve, validate, and package")
    generate.add_argument("--benchmark", type=Path, required=True)
    generate.add_argument("--output-dir", type=Path, required=True)
    generate.add_argument("--fixture", type=Path)

    validate = commands.add_parser("validate", help="validate an existing bundle")
    validate.add_argument("--benchmark", type=Path, required=True)
    validate.add_argument("--input", type=Path, required=True)
    return parser


def _generate(benchmark_path: Path, output_dir: Path, fixture: Path | None) -> None:
    benchmark, benchmark_sha256 = load_benchmark(benchmark_path)
    output_dir.mkdir(parents=True, exist_ok=True)
    raw_path = output_dir / "raw-field-bundle.json"
    log_path = output_dir / "solver.log"
    report_path = output_dir / "validation-report.json"
    final_path = output_dir / "field-bundle.json"
    environment_path = output_dir / "environment.json"

    pending = run_devsim(benchmark, benchmark_sha256, log_path)
    write_json(raw_path, pending)
    final, report = finalize_bundle(pending, benchmark)
    write_json(report_path, report)
    write_json(final_path, final)
    root = Path(__file__).resolve().parents[2]
    solver = final["provenance"]["solver"]
    environment = {
        "schema_version": "run-environment/v0",
        "python_version": platform.python_version(),
        "python_implementation": platform.python_implementation(),
        "platform": platform.platform(),
        "devsim": {
            "version": solver["version"],
            "numeric_precision": solver["numeric_precision"],
            "export_value_type": solver["export_value_type"],
            "direct_solver": solver["direct_solver"],
            "math_libraries": solver["math_libraries"],
        },
        "lockfiles": {
            "uv.lock": sha256_bytes((root / "uv.lock").read_bytes()),
            "viewer/package-lock.json": sha256_bytes(
                (root / "viewer" / "package-lock.json").read_bytes()
            ),
        },
        "canonical_command": "make generate",
    }
    write_json(environment_path, environment)

    hashes = []
    for path in (raw_path, report_path, final_path, log_path, environment_path):
        hashes.append(f"{hashlib.sha256(path.read_bytes()).hexdigest()}  {path.name}")
    (output_dir / "SHA256SUMS").write_text("\n".join(hashes) + "\n", encoding="utf-8")

    if fixture is not None:
        fixture.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(final_path, fixture)

    print(f"accepted: {final_path}")


def main() -> None:
    args = _parser().parse_args()
    if args.command == "generate":
        _generate(args.benchmark, args.output_dir, args.fixture)
        return
    if args.command == "validate":
        benchmark, _ = load_benchmark(args.benchmark)
        report = validate_bundle(load_json(args.input), benchmark)
        print(f"{report['status']}: {len(report['gates'])} gates")
        return
    raise AssertionError(f"unhandled command {args.command}")
