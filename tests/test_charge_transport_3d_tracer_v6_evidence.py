from __future__ import annotations

import copy
import json
from pathlib import Path

import pytest

from physics_visualisations import charge_transport_3d_tracer_v5_evidence as v5
from physics_visualisations.charge_transport_3d_tracer_v6_evidence import (
    DEFAULT_BENCHMARK,
    ChargeTransport3DV6EvidenceError,
    _gates,
    _validate_contract,
    _validate_preflight_output,
    _validate_result,
)
from physics_visualisations.io import load_json, sha256_bytes


def _v6_result(contract: dict) -> dict:
    result = copy.deepcopy(load_json(v5.DEFAULT_RUN_DIR / "raw" / "result.json"))
    result["schema_version"] = "charge-transport-direct3d-tracer-result/v6"
    result["benchmark_sha256"] = sha256_bytes(DEFAULT_BENCHMARK.read_bytes())
    result["value_type"] = "Double64"
    result["precision_policy"] = {
        "unknown_assembly_algebra": "Double64",
        "physical_parameter_source": "Float64",
        "json_scientific_export": "Float64 rounded once after diagnostics",
        "double64_is_ieee_binary128": False,
    }
    return result


def _write_json(path: Path, value: dict) -> None:
    path.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")


def test_v6_contract_is_exact_same_gate_precision_successor() -> None:
    contract = load_json(DEFAULT_BENCHMARK)
    _validate_contract(contract)
    predecessor = load_json(v5.DEFAULT_BENCHMARK)
    for name in ("base_benchmark", "geometry", "mesh", "states", "oracles", "gates"):
        assert contract[name] == predecessor[name]


def test_v6_result_requires_double64_policy_and_preserves_v5_disposition(
    tmp_path: Path,
) -> None:
    contract = load_json(DEFAULT_BENCHMARK)
    result = _v6_result(contract)
    path = tmp_path / "result.json"
    _write_json(path, result)
    validated = _validate_result(contract, path, result["benchmark_sha256"])
    failed = [
        gate for gate in _gates(contract, validated) if gate["status"] == "failed"
    ]
    assert [gate["name"] for gate in failed] == [
        "equilibrium_current_density_abs_a_per_m2"
    ]

    broken = copy.deepcopy(result)
    broken["precision_policy"]["unknown_assembly_algebra"] = "Float64"
    _write_json(path, broken)
    with pytest.raises(v5.ChargeTransport3DV5EvidenceError):
        _validate_result(contract, path, result["benchmark_sha256"])


def test_preflight_proves_no_float64_scaffold_solve() -> None:
    contract = load_json(DEFAULT_BENCHMARK)
    result = _v6_result(contract)
    output = {
        "schema_version": "charge-transport-direct3d-double64-preflight/v6",
        "status": "passed-no-solve-preflight",
        "benchmark_sha256": result["benchmark_sha256"],
        "base_benchmark_sha256": contract["base_benchmark"]["sha256"],
        "value_type": "Double64",
        "unknown_value_type": "Double64",
        "active_unknown_count": 204,
        "unknown_storage_type": "VoronoiFVM.SparseSolutionArray{Double64}",
        "physical_data_rewrap_idempotent": True,
        "physical_snapshot_sha256": "0" * 64,
        "systems_constructed": ["Float64 unsolved scaffold", "Double64 target"],
        "solved_system": None,
        "boundary_audit": result["boundary_audit"],
        "boundary_type_inventory": result["boundary_type_inventory"],
        "equation_system_created": True,
        "pde_solve_performed": False,
    }
    _validate_preflight_output(contract, output, result["benchmark_sha256"])
    output["pde_solve_performed"] = True
    with pytest.raises(ChargeTransport3DV6EvidenceError, match="preflight"):
        _validate_preflight_output(contract, output, result["benchmark_sha256"])
