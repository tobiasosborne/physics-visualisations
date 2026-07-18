from __future__ import annotations

import copy
from pathlib import Path

from jsonschema import Draft202012Validator

from physics_visualisations.devsim_2d_adapter import load_2d_benchmark
from physics_visualisations.io import load_json, sha256_json
from physics_visualisations.symmetry_2d import (
    _field_contract_mismatches,
    _solver_gates,
    _transverse_node_metrics,
)

ROOT = Path(__file__).resolve().parents[1]
V0_PATH = ROOT / "benchmarks" / "pn-junction-2d-symmetry-v0.json"
V1_PATH = ROOT / "benchmarks" / "pn-junction-2d-symmetry-v1.json"
RUN = ROOT / "runs" / "2026-07-16-pn-junction-2d-symmetry-v1"


def _field(
    association: str,
    unit: str,
    components: list[str],
    values: list[float] | list[list[float]],
) -> dict:
    if components == ["x", "y"]:
        component_min = [min(value[index] for value in values) for index in range(2)]
        component_max = [max(value[index] for value in values) for index in range(2)]
    else:
        component_min = [min(values)]
        component_max = [max(values)]
    return {
        "association": association,
        "unit": unit,
        "component_names": components,
        "value_count": len(values),
        "values": values,
        "component_min": component_min,
        "component_max": component_max,
    }


def _minimal_contract_bundle() -> dict:
    node_fields = {
        "electron_density": "m^-3",
        "hole_density": "m^-3",
        "net_doping": "m^-3",
        "charge_density": "C/m^3",
        "potential": "V",
        "srh_recombination_rate": "m^-3*s^-1",
    }
    edge_fields = {
        "electric_field_edge_projection": "V/m",
        "electron_current_density_edge_projection": "A/m^2",
        "hole_current_density_edge_projection": "A/m^2",
        "total_current_density_edge_projection": "A/m^2",
    }
    vector_fields = {
        "electric_field": "V/m",
        "electron_current_density": "A/m^2",
        "hole_current_density": "A/m^2",
        "total_current_density": "A/m^2",
    }
    fields = {
        name: _field("node", unit, ["value"], [1.0, 1.0])
        for name, unit in node_fields.items()
    }
    fields.update(
        {
            name: _field("edge", unit, ["tangent"], [1.0])
            for name, unit in edge_fields.items()
        }
    )
    fields.update(
        {
            name: _field("element-edge", unit, ["x", "y"], [[1.0, 0.0]])
            for name, unit in vector_fields.items()
        }
    )
    return {
        "mesh": {
            "nodes": [[0.0, 0.0], [1.0, 0.0]],
            "topology": {"edges": [[0, 1]], "element_edges": [[0]]},
        },
        "states": [{"fields": fields}],
    }


def test_v1_is_content_addressed_and_changes_no_acceptance_threshold() -> None:
    v0 = load_json(V0_PATH)
    v1 = load_json(V1_PATH)
    Draft202012Validator(
        load_json(ROOT / "schemas" / "benchmark-2d-symmetry.schema.json")
    ).validate(v0)
    Draft202012Validator(
        load_json(ROOT / "schemas" / "benchmark-2d-symmetry-v1.schema.json")
    ).validate(v1)
    assert sha256_json(v0) == v1["supersedes"]["sha256"]
    assert v1["observable_correction"]["acceptance_thresholds_changed"] is False
    effective, benchmark_hash, _, _ = load_2d_benchmark(V1_PATH)
    assert benchmark_hash == sha256_json(v1)
    assert effective["acceptance"] == v0["acceptance"]


def test_canonical_v1_tracer_remains_rejected_for_exact_named_metrics() -> None:
    report = load_json(RUN / "validation-report.json")
    Draft202012Validator(
        load_json(ROOT / "schemas" / "validation-report-2d-symmetry.schema.json")
    ).validate(report)
    failures = [gate for gate in report["gates"] if not gate["passed"]]
    assert report["status"] == "rejected"
    assert report["claim_level"] == "tracer-only"
    assert len(report["gates"]) == 183
    assert len(failures) == 21
    assert (
        sum("node-potential-transverse-symmetry" in gate["id"] for gate in failures)
        == 10
    )
    assert (
        sum("one-dimensional-electric-field" in gate["id"] for gate in failures) == 11
    )


def test_unit_mutation_is_detected_by_field_contract() -> None:
    bundle = _minimal_contract_bundle()
    assert _field_contract_mismatches(bundle, {}) == (0, 0, 0, 0)
    mutated = copy.deepcopy(bundle)
    mutated["states"][0]["fields"]["potential"]["unit"] = "mV"
    assert _field_contract_mismatches(mutated, {}) == (0, 1, 0, 0)


def test_nonconvergence_mutation_fails_loudly() -> None:
    benchmark, _, _, _ = load_2d_benchmark(V1_PATH)
    state = {
        "id": "equilibrium",
        "solver": {"converged": False, "final_relative_error": 0.0},
    }
    gates = _solver_gates(state, benchmark["acceptance"])
    assert [gate["passed"] for gate in gates] == [False, True]
    state["solver"] = {"converged": True, "final_relative_error": 1.0}
    gates = _solver_gates(state, benchmark["acceptance"])
    assert [gate["passed"] for gate in gates] == [True, False]


def test_transverse_potential_mutation_exceeding_v1_bound_is_detected() -> None:
    benchmark, _, _, _ = load_2d_benchmark(V1_PATH)
    mesh = {
        "nodes": [
            [0.0, 0.0],
            [0.0, 1e-6],
            [1e-6, 0.0],
            [1e-6, 1e-6],
        ]
    }
    state = {
        "id": "equilibrium",
        "fields": {
            "potential": {"values": [0.0, 2e-12, 0.1, 0.1]},
            "electron_density": {"values": [1e20] * 4},
            "hole_density": {"values": [1e20] * 4},
            "net_doping": {"values": [0.0] * 4},
            "charge_density": {"values": [0.0] * 4},
            "srh_recombination_rate": {"values": [0.0] * 4},
        },
    }
    metrics, gates = _transverse_node_metrics(state, mesh, benchmark)
    assert metrics["potential_transverse_range_v"] == 2e-12
    assert gates[0]["passed"] is False
    assert gates[1]["passed"] is True
    assert gates[2]["passed"] is True
