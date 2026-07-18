from __future__ import annotations

import copy
import json
import subprocess
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator
from jsonschema.exceptions import ValidationError

from physics_visualisations.io import load_json, sha256_json
from physics_visualisations.mfem_annular_v7_d0_v2 import (
    CONTRACT_PATH,
    CONTRACT_SCHEMA_PATH,
    NATIVE_SCHEMA_PATH,
    REPORT_SCHEMA_PATH,
    VALIDATION_SCHEMA_PATH,
    V2ReplayError,
    load_contract,
    preflight,
    run,
    validate_native,
    validate_report,
)


def _native(artifact_id: str, residual: float = 1e-12) -> dict:
    return {
        "schema_version": "mfem-annular-v7-d0-v2-native/v0",
        "mode": "d0-exact-algebra-read-only",
        "artifact_id": artifact_id,
        "assembly": {
            "system": "M_H H = M_HDiv_to_HCurl(mu^-1) B",
            "h_space": "Nedelec H(curl)",
            "b_space": "Raviart-Thomas H(div)",
            "order": 1,
            "geometry": "Tetrahedron",
            "order_w": 0,
            "integration_order": 2,
            "mass_integrator": "VectorFEMassIntegrator",
            "mixed_integrator": "VectorFEMassIntegrator(mu^-1)",
            "trial_dofs": 20,
            "test_dofs": 10,
            "true_system_size": 10,
            "inverse_permeability_per_h_m": 1.0 / 1.2566370614359173e-6,
        },
        "h_recovery": {
            "residual_norm": residual,
            "rhs_norm": 1.0,
            "denominator": "max(rhs_l2,min_positive_float64)",
            "relative_residual": residual,
        },
        "serial_replay": {
            "mass_times_stored_h_norm": 1.0,
            "rhs_norm": 1.0,
            "residual_norm": residual,
            "relative_residual": residual,
        },
        "parallel_reopen": {
            "mpi_ranks": 1,
            "transfer_api": "ParGridFunction(ParMesh*,const GridFunction*,nullptr)",
            "h_serial_fec": "ND_3D_P1",
            "b_serial_fec": "RT_3D_P0",
            "h_parallel_fec": "ND_3D_P1",
            "b_parallel_fec": "RT_3D_P0",
            "serial_h_vsize": 10,
            "serial_b_vsize": 20,
            "parallel_h_vsize": 10,
            "parallel_b_vsize": 20,
            "parallel_h_true_vsize": 10,
            "parallel_b_true_vsize": 20,
            "parallel_h_global_true_vsize": 10,
            "parallel_b_global_true_vsize": 20,
            "roundtrip_h_vsize": 10,
            "roundtrip_b_vsize": 20,
            "h_roundtrip_delta_norm": 0.0,
            "h_roundtrip_relative_delta": 0.0,
            "b_roundtrip_delta_norm": 0.0,
            "b_roundtrip_relative_delta": 0.0,
        },
        "serial_parallel_comparison": {
            "relative_residual_absolute_delta": 0.0,
            "relative_residual_relative_change": 0.0,
        },
        "operations": {
            "solve": False,
            "mesh_generation": False,
            "projection": False,
            "rescaling": False,
        },
    }


def _report(residual: float = 1e-12) -> dict:
    contract = load_contract()
    native_values = [_native("fine", residual), _native("air-large", residual)]
    passed = residual <= 1e-10
    return {
        "$schema": "../../schemas/mfem-annular-v7-d0-v2-report.schema.json",
        "schema_version": "mfem-annular-v7-d0-v2-report/v0",
        "benchmark": {
            "id": contract["id"],
            "semantic_sha256": sha256_json(contract),
        },
        "benchmark_snapshot": {
            "path": "benchmark.json",
            "sha256": "1" * 64,
            "byte_length": 1,
        },
        "producer": {
            "execution_mode": "container-image",
            "image_tag": contract["execution"]["image_tag"],
            "image_id": contract["execution"]["image_id"],
            "container_executable": contract["execution"]["container_executable"],
            "executable_sha256": "2" * 64,
            "adapter_source_sha256": contract["execution"]["adapter_source"]["sha256"],
            "mfem_version": "4.9.0",
            "capability": "read-only-exact-algebra-no-solve",
        },
        "immutable_v1_report": {
            "path": "runs/2026-07-16-mfem-annular-loop-v7-d0/d0-report.json",
            "sha256": (
                "7dbd3ae26b2d066325cb201f0a4e6238e1bc6484f4d5d420e9cda11e138b47bc"
            ),
            "observed_relative_residual": 0.003875927858663248,
            "interpretation": (
                "non-exact coefficient/linear-form replay retained as immutable "
                "diagnostic evidence"
            ),
        },
        "artifacts": [
            {
                "id": artifact["id"],
                "mesh_sha256": artifact["mesh"]["sha256"],
                "h_sha256": artifact["h_grid_function"]["sha256"],
                "b_sha256": artifact["b_grid_function"]["sha256"],
            }
            for artifact in contract["artifacts"]
        ],
        "replays": [
            {
                "artifact_id": native["artifact_id"],
                "native_sha256": str(index + 3) * 64,
                "assembly": native["assembly"],
                "h_recovery": native["h_recovery"],
                "serial_replay": native["serial_replay"],
                "parallel_reopen": native["parallel_reopen"],
                "serial_parallel_comparison": native["serial_parallel_comparison"],
            }
            for index, native in enumerate(native_values)
        ],
        "gate": {
            "id": "exact-stored-H-relative-residual",
            "observed_max_relative_residual": residual,
            "comparison": "<=",
            "threshold": 1e-10,
            "passed": passed,
        },
        "transfer_gate": {
            "id": "save-as-one-parallel-roundtrip",
            "observed_max_relative_delta": 0.0,
            "comparison": "<=",
            "threshold": 0.0,
            "passed": True,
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
        "limitations": ["exact algebra only", "not release acceptance"],
    }


def test_v2_contract_is_hash_distinct_and_exact_replay_only() -> None:
    contract = load_contract()
    result = preflight()
    assert result["status"] == "ready-to-run-read-only-exact-replay"
    assert result["solver_run"] is False
    assert result["mesh_generated"] is False
    assert (
        contract["immutable_v1_evidence"]["run_report"]["observed_relative_residual"]
        == 0.003875927858663248
    )
    source = Path(contract["execution"]["adapter_source"]["path"]).read_text(
        encoding="utf-8"
    )
    assert "ParMixedBilinearForm mixed(b_space, h_space)" in source
    assert "ParGridFunction parallel_h(&parallel_mesh, &serial_h)" in source
    assert "new VectorFEMassIntegrator(inverse_mu)" in source
    assert "order_w + 2 * order" in source
    assert "GetSerialGridFunction(0, roundtrip_mesh)" in source
    assert "true_mass, stored_h_true, b_dual_true, 1" in source
    assert "VectorFEDomainLFIntegrator" not in source
    assert "VectorGridFunctionCoefficient" not in source


def test_v2_schemas_and_residual_gate_mutations_fail() -> None:
    for schema in (
        CONTRACT_SCHEMA_PATH,
        NATIVE_SCHEMA_PATH,
        REPORT_SCHEMA_PATH,
        VALIDATION_SCHEMA_PATH,
    ):
        Draft202012Validator.check_schema(load_json(schema))
    native = _native("fine")
    validate_native(native)
    mutated_native = copy.deepcopy(native)
    mutated_native["assembly"]["integration_order"] = 3
    with pytest.raises(V2ReplayError, match="quadrature"):
        validate_native(mutated_native)

    report = _report()
    validate_report(report)
    mutated_report = copy.deepcopy(report)
    mutated_report["gate"]["threshold"] = 1e-2
    with pytest.raises(V2ReplayError, match="schema violation"):
        validate_report(mutated_report)
    rejected = _report(1e-3)
    validate_report(rejected)
    rejected["d1_permitted"] = True
    with pytest.raises(V2ReplayError, match="schema violation|status"):
        validate_report(rejected)

    contract = load_json(CONTRACT_PATH)
    contract["acceptance"]["stored_h_relative_residual"] = 1e-2
    with pytest.raises(ValidationError):
        Draft202012Validator(load_json(CONTRACT_SCHEMA_PATH)).validate(contract)


def test_v2_image_mismatch_fails_before_creating_output(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    contract = load_contract()

    def fake_run(command: list[str], **_kwargs: object) -> subprocess.CompletedProcess:
        return subprocess.CompletedProcess(
            command,
            0,
            stdout=json.dumps([{"Id": "sha256:" + "0" * 64}]),
            stderr="",
        )

    monkeypatch.setattr(subprocess, "run", fake_run)
    output = tmp_path / "must-not-exist"
    with pytest.raises(V2ReplayError, match="image ID mismatch"):
        run(
            CONTRACT_PATH,
            contract["execution"]["image_tag"],
            contract["execution"]["image_id"],
            contract["execution"]["container_executable"],
            output,
        )
    assert not output.exists()
