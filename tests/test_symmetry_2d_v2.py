from __future__ import annotations

import copy
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator

from physics_visualisations.devsim_2d_adapter import Symmetry2DContractError
from physics_visualisations.io import load_json, sha256_json, write_json
from physics_visualisations.symmetry_2d import (
    _field_contract_mismatches,
    _transverse_node_metrics,
)
from physics_visualisations.symmetry_2d_v2 import (
    _solver_contract_gates,
    load_v2_contract,
)

ROOT = Path(__file__).resolve().parents[1]
V1_PATH = ROOT / "benchmarks" / "pn-junction-2d-symmetry-v1.json"
V2_PATH = ROOT / "benchmarks" / "pn-junction-2d-symmetry-v2.json"
V2_RUN = ROOT / "runs" / "2026-07-16-pn-junction-2d-symmetry-v2"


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


def _minimal_field_bundle() -> dict:
    node = {
        "electron_density": "m^-3",
        "hole_density": "m^-3",
        "net_doping": "m^-3",
        "charge_density": "C/m^3",
        "potential": "V",
        "srh_recombination_rate": "m^-3*s^-1",
    }
    edge = {
        "electric_field_edge_projection": "V/m",
        "electron_current_density_edge_projection": "A/m^2",
        "hole_current_density_edge_projection": "A/m^2",
        "total_current_density_edge_projection": "A/m^2",
    }
    vector = {
        "electric_field": "V/m",
        "electron_current_density": "A/m^2",
        "hole_current_density": "A/m^2",
        "total_current_density": "A/m^2",
    }
    fields = {
        name: _field("node", unit, ["value"], [1.0, 1.0]) for name, unit in node.items()
    }
    fields.update(
        {name: _field("edge", unit, ["tangent"], [1.0]) for name, unit in edge.items()}
    )
    fields.update(
        {
            name: _field("element-edge", unit, ["x", "y"], [[1.0, 0.0]])
            for name, unit in vector.items()
        }
    )
    return {
        "mesh": {
            "nodes": [[0.0, 0.0], [1.0, 0.0]],
            "topology": {"edges": [[0, 1]], "element_edges": [[0]]},
        },
        "states": [{"fields": fields}],
    }


def test_v2_contract_freezes_floor_before_solve_and_preserves_v1() -> None:
    contract, contract_hash, benchmark, _, _, study_report = load_v2_contract(V2_PATH)
    Draft202012Validator(
        load_json(ROOT / "schemas" / "benchmark-2d-symmetry-v2.schema.json")
    ).validate(contract)
    assert contract_hash == sha256_json(contract)
    assert (
        contract_hash
        == "b1338579582528bd800cbc03b99db05de463025b033324b2bfd9b116447caa14"
    )
    decision = contract["numerical_floor_decision"]
    assert decision["decision_timing"] == "frozen-before-v2-solve"
    assert decision["accepted_bound_v"] == 1e-11
    assert decision["bound_over_floor_factor"] == pytest.approx(1.8915137350093432)
    assert contract["inherits"]["sha256"] == sha256_json(load_json(V1_PATH))
    assert len(study_report["gates"]) == 132
    assert all(gate["passed"] for gate in study_report["gates"])
    assert benchmark["solver"]["extended_precision_required"] is True
    assert (
        "one_dimensional_electric_field_probe_relative_rms_error"
        not in benchmark["acceptance"]
    )
    assert (
        benchmark["acceptance"]["one_dimensional_electric_field_overlap_relative_l2"]
        == 0.01
    )


@pytest.mark.parametrize(
    ("key", "message"),
    [
        ("study_sha256", "stale JSON content hash"),
        ("report_file_sha256", "stale JSON file hash"),
    ],
)
def test_stale_refinement_study_or_report_hash_fails_before_solve(
    key: str, message: str, tmp_path: Path
) -> None:
    contract = load_json(V2_PATH)
    contract["refinement_evidence"][key] = "0" * 64
    path = tmp_path / "stale-v2.json"
    write_json(path, contract)
    with pytest.raises(Symmetry2DContractError, match=message):
        load_v2_contract(path)


def test_nonconvergence_and_precision_rollback_mutations_fail() -> None:
    bundle = {
        "provenance": {
            "solver": {
                "numeric_precision": "extended",
                "potential_solve": {"converged": True, "final_relative_error": 0.0},
            }
        },
        "states": [
            {
                "id": "equilibrium",
                "solver": {"converged": True, "final_relative_error": 0.0},
            }
        ],
    }
    acceptance = {"solver_final_relative_error": 1e-12}
    assert all(gate["passed"] for gate in _solver_contract_gates(bundle, acceptance))
    nonconverged = copy.deepcopy(bundle)
    nonconverged["states"][0]["solver"]["converged"] = False
    assert not all(
        gate["passed"] for gate in _solver_contract_gates(nonconverged, acceptance)
    )
    double = copy.deepcopy(bundle)
    double["provenance"]["solver"]["numeric_precision"] = "double"
    assert not _solver_contract_gates(double, acceptance)[0]["passed"]


def test_v2_association_and_unit_mutations_are_detected() -> None:
    bundle = _minimal_field_bundle()
    assert _field_contract_mismatches(bundle, {}) == (0, 0, 0, 0)
    association = copy.deepcopy(bundle)
    association["states"][0]["fields"]["potential"]["association"] = "edge"
    assert _field_contract_mismatches(association, {})[0] == 1
    units = copy.deepcopy(bundle)
    units["states"][0]["fields"]["potential"]["unit"] = "mV"
    assert _field_contract_mismatches(units, {})[1] == 1


def test_v2_transverse_mutation_above_new_bound_is_rejected() -> None:
    _, _, benchmark, _, _, _ = load_v2_contract(V2_PATH)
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
            "potential": {"values": [0.0, 1.01e-11, 0.1, 0.1]},
            "electron_density": {"values": [1e20] * 4},
            "hole_density": {"values": [1e20] * 4},
            "net_doping": {"values": [0.0] * 4},
            "charge_density": {"values": [0.0] * 4},
            "srh_recombination_rate": {"values": [0.0] * 4},
        },
    }
    metrics, gates = _transverse_node_metrics(state, mesh, benchmark)
    assert metrics["potential_transverse_range_v"] == 1.01e-11
    assert gates[0]["threshold"] == 1e-11
    assert gates[0]["passed"] is False


def test_canonical_v2_report_and_manifest_name_accepted_artifacts() -> None:
    report = load_json(V2_RUN / "validation-report.json")
    Draft202012Validator(
        load_json(ROOT / "schemas" / "validation-report-2d-symmetry-v2.schema.json")
    ).validate(report)
    assert report["status"] == "accepted"
    assert len(report["gates"]) == 327
    assert all(gate["passed"] for gate in report["gates"])
    manifest = {
        filename: expected
        for expected, filename in (
            line.split("  ", 1)
            for line in (V2_RUN / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
        )
    }
    assert manifest["field-bundle.json"] == (
        "48ec1890143b0e14ace9cc9bb72b71593b04c8a600f1be70d9cdfe3d9fee3356"
    )
    assert manifest["raw-field-bundle.json"] == (
        "984844ec2e574afd96770f21541b2e338cd8b6afb50c399adc26bb835279d3c8"
    )
    assert manifest["validation-report.json"] == (
        "3cd9c2843e286cbb8bae202f42d064979876919fe15d6129b438119717006111"
    )
