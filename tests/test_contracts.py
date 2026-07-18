import hashlib
import json
from pathlib import Path

from jsonschema import Draft202012Validator

ROOT = Path(__file__).resolve().parents[1]


def load_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def test_benchmark_matches_schema() -> None:
    schema = load_json(ROOT / "schemas" / "benchmark.schema.json")
    benchmark = load_json(ROOT / "benchmarks" / "pn-junction-1d-v0.json")
    Draft202012Validator(schema).validate(benchmark)


def test_benchmark_freezes_the_approved_tracer() -> None:
    benchmark = load_json(ROOT / "benchmarks" / "pn-junction-1d-v0.json")
    assert benchmark["doping"]["acceptor_density_per_m3"] == 1e22
    assert benchmark["doping"]["donor_density_per_m3"] == 1e22
    assert [state["anode_bias_v"] for state in benchmark["states"]] == [0.0, 0.1]
    assert benchmark["solver"]["extended_precision_required"] is True


def test_generated_artifacts_match_their_schemas_and_hashes() -> None:
    bundle_path = ROOT / "runs" / "2026-07-16-pn-junction-tracer" / "field-bundle.json"
    report_path = (
        ROOT / "runs" / "2026-07-16-pn-junction-tracer" / "validation-report.json"
    )
    bundle = load_json(bundle_path)
    report = load_json(report_path)
    Draft202012Validator(
        load_json(ROOT / "schemas" / "field-bundle.schema.json")
    ).validate(bundle)
    Draft202012Validator(
        load_json(ROOT / "schemas" / "validation-report.schema.json")
    ).validate(report)
    assert (
        bundle["validation"]["report_sha256"]
        == hashlib.sha256(report_path.read_bytes()).hexdigest()
    )
    assert (
        bundle_path.read_bytes()
        == (
            ROOT / "viewer" / "public" / "data" / "pn-junction-1d-v0.field-bundle.json"
        ).read_bytes()
    )
