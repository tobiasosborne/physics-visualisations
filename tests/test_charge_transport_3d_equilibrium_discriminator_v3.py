from __future__ import annotations

from jsonschema import Draft202012Validator

from physics_visualisations import charge_transport_3d_tracer_evidence as evidence
from physics_visualisations.io import load_json, sha256_bytes

BENCHMARK = (
    evidence.ROOT / "benchmarks" / "pn-junction-charge-transport-3d-equilibrium-v3.json"
)
SCHEMA = (
    evidence.ROOT
    / "schemas"
    / "benchmark-charge-transport-3d-equilibrium-v3.schema.json"
)
SOURCE = (
    evidence.ROOT
    / "references"
    / "charge_transport"
    / "direct3d_tracer"
    / "run_equilibrium_v3.jl"
)


def test_v3_contract_is_pre_registered_3d_first_and_unchanged() -> None:
    contract = load_json(BENCHMARK)
    schema = load_json(SCHEMA)
    Draft202012Validator.check_schema(schema)
    Draft202012Validator(schema).validate(contract)

    assert contract["integration_mechanics"]["stage_order"] == [
        "build-system-3d",
        "equilibrium-3d",
    ]
    runner = contract["integration_mechanics"]["runner"]
    assert runner["path"] == str(SOURCE.relative_to(evidence.ROOT))
    assert runner["sha256"] == sha256_bytes(SOURCE.read_bytes())
    assert runner["byte_length"] == SOURCE.stat().st_size
    assert contract["integration_mechanics"]["output_policy"] == (
        "fresh-directory-no-overwrite"
    )
    assert contract["mesh"]["dimension"] == 3
    assert contract["mesh"]["x_node_count"] == 17
    assert contract["mesh"]["transverse_node_count"] == 2
    assert contract["solver_control"]["value_type"] == "Float64"
    assert contract["solver_control"]["absolute_tolerance"] == 1e-12
    assert contract["solver_control"]["relative_tolerance"] == 1e-12
    assert contract["solver_control"]["equilibrium_homotopy_steps"] == 20
    assert contract["execution"]["process_timeout_s"] == 180
    assert contract["execution"]["julia_compile_policy"] == "normal"


def test_v3_predecessor_is_exact_sealed_v2_timeout() -> None:
    contract = load_json(BENCHMARK)
    predecessor = contract["predecessor_v2"]
    report = evidence.ROOT / predecessor["report_path"]
    checksums = evidence.ROOT / predecessor["checksums_path"]

    assert sha256_bytes(report.read_bytes()) == predecessor["report_sha256"]
    assert sha256_bytes(checksums.read_bytes()) == predecessor["checksums_sha256"]
    assert load_json(report)["status"] == predecessor["required_status"]


def test_v3_source_is_typed_3d_only_and_has_no_postprocessing() -> None:
    source = SOURCE.read_text(encoding="utf-8")

    assert "struct TracerConfig" in source
    assert "function build_system_3d(config::TracerConfig)" in source
    assert source.count("equilibrium_solve!(") == 1
    assert "vacancyEnergyCalculation = false" in source
    assert "stage=build-system-3d start" in source
    assert "stage=package-config-load complete" in source
    assert "stage=grid-construction-3d complete" in source
    assert "stage=boundary-audit-3d complete" in source
    assert "stage=parameter-construction-3d complete" in source
    assert "stage=system-construction-3d complete" in source
    assert "stage=equilibrium-3d start" in source
    assert "checkpoint-system-built.json" in source
    assert "checkpoint-equilibrium.json" in source
    assert "refusing to use existing output directory" in source
    assert "refusing to overwrite checkpoint" in source
    assert "force = true" not in source
    assert "get_current_val" not in source
    assert "integrate_∇TxFlux" not in source
    assert "evaluate_residual_and_jacobian" not in source
    assert "function carrier_density" not in source
    assert "forward-0p1V" not in source
