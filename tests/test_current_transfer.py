from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator, ValidationError

from physics_visualisations import scalable_bundle
from physics_visualisations.current_transfer import (
    CONTRACT_SCHEMA_PATH,
    CONTROL_SCHEMA_PATH,
    REPORT_SCHEMA_PATH,
    CurrentTransferContractError,
    admit_direct_3d_source,
    load_current_transfer_contract,
    validate_current_transfer_contract,
    validate_current_transfer_report,
    validate_interface_flux_evidence,
    validate_synthetic_control_fixture,
)
from physics_visualisations.io import load_json

ROOT = Path(__file__).resolve().parents[1]
CONTRACT_PATH = ROOT / "benchmarks" / "pn-junction-closed-circuit-transfer-v0.json"
CONTROL_PATH = ROOT / "tests" / "fixtures" / "closed-circuit-synthetic-1a.json"


def _raw_sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _accepted_source(state_id: str = "forward-0p1V") -> dict:
    terminal = {
        "electron_current_density_a_per_m2": 1.25,
        "hole_current_density_a_per_m2": 0.75,
        "total_current_density_a_per_m2": 2.0,
    }
    return {
        "schema_version": "field-bundle-index/v0",
        "benchmark": {"id": "pn-junction-3d-symmetry-study-v1"},
        "mesh": {
            "dimension": 3,
            "coordinate_unit": "m",
            "render_geometry": {"analysis_values_authoritative": True},
        },
        "states": [
            {
                "id": state_id,
                "analysis_chunk": {
                    "path": f"states/{state_id}.analysis.bin",
                    "sha256": "3" * 64,
                },
                "fields": {
                    "total_current_density": {
                        "association": "element-edge",
                        "topology_reference": "mesh.arrays.element_edges",
                        "component_names": ["x", "y", "z"],
                        "unit": "A/m^2",
                        "basis_order": 0,
                        "analysis": {"dtype": "float64-le"},
                    }
                },
                "terminals": {
                    "anode": {**terminal, "outward_normal_sign": -1},
                    "cathode": {
                        "electron_current_density_a_per_m2": -1.25,
                        "hole_current_density_a_per_m2": -0.75,
                        "total_current_density_a_per_m2": -2.0,
                        "outward_normal_sign": 1,
                    },
                },
                "diagnostics": {
                    "terminal_balance_relative": 0.0,
                    "current_uniformity": 1e-8,
                    "transverse_vector_component_relative": 1e-10,
                },
            }
        ],
        "validation": {
            "status": "accepted",
            "claim_level": "mesh-refined-3d-symmetry",
            "report_path": "validation-report.json",
            "report_sha256": "0" * 64,
            "gates": [{"id": "fixture-gate", "passed": True}],
        },
    }


def _write_json(path: Path, value: dict) -> str:
    path.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")
    return _raw_sha256(path)


def _write_source_with_report(path: Path, index: dict) -> str:
    report = {
        "status": "accepted",
        "claim_level": "mesh-refined-3d-symmetry",
    }
    report_path = path.parent / "validation-report.json"
    index["validation"]["report_sha256"] = _write_json(report_path, report)
    return _write_json(path, index)


def _artifact(path: str, digit: str) -> dict:
    return {"path": path, "sha256": digit * 64}


def _accepted_transfer_report(contract: dict) -> dict:
    current = 2e-12
    interfaces = contract["topology"]["interfaces"]
    return {
        "$schema": "../schemas/current-transfer-report.schema.json",
        "schema_version": "current-transfer-report/v0",
        "benchmark": {
            "id": "pn-junction-closed-circuit-transfer-v0",
            "sha256": _raw_sha256(CONTRACT_PATH),
        },
        "status": "accepted",
        "claim_level": "closed-circuit-current-transfer",
        "source": {
            "kind": "accepted-direct-3d-semiconductor",
            "index": _artifact("source/field-bundle-index.json", "1"),
            "validation_report": _artifact("source/validation-report.json", "2"),
            "selected_state_id": "forward-0p1V",
            "state_analysis_chunk": _artifact("source/forward-0p1V.analysis.bin", "3"),
            "terminal_current_density_a_per_m2": {
                "anode": 2.0,
                "cathode": -2.0,
                "unit": "A/m^2",
            },
            "diagnostics": {
                "terminal_balance_relative": 0.0,
                "current_uniformity_relative": 0.0,
                "transverse_component_relative": 0.0,
            },
            "axis_current_density_a_per_m2": 2.0,
            "cycle_current_a": current,
        },
        "mesh": {
            "generator": "Gmsh",
            "version": "4.15.2",
            "format": "MSH-2.2",
            "coordinate_unit": "m",
            "artifact": _artifact("mesh/closed-circuit.msh", "4"),
            "conformal": True,
            "region_physical_tags": {
                item["id"]: index + 1
                for index, item in enumerate(contract["geometry"]["regions"])
            },
            "interface_physical_tags": {
                item["id"]: index + 101 for index, item in enumerate(interfaces)
            },
        },
        "transfer": {
            "owner": "MFEM",
            "version": "4.9",
            "finite_element_family": "Raviart-Thomas",
            "finite_element_space": "H(div)",
            "order": 1,
            "algebra_owner": "MFEM/Hypre",
            "linear_solver": "fixture-only",
            "relative_residual": 1e-13,
            "converged": True,
            "iteration_count": 3,
            "maximum_iterations": 100,
            "project_owned_numerical_core": False,
        },
        "current_field": {
            "name": "closed_circuit_total_conventional_current_density",
            "meaning": ("stationary closed-circuit total conventional current density"),
            "unit": "A/m^2",
            "association": "Raviart-Thomas-Hdiv-grid-function",
            "basis_family": "Raviart-Thomas",
            "basis_order": 1,
            "value_type": "float64",
            "component_names": ["x", "y", "z"],
            "artifact": _artifact("fields/current.gf", "5"),
            "topology_reference": "mesh.artifact",
            "topology_sha256": "4" * 64,
            "post_solve_rescaled": False,
        },
        "interface_fluxes": [
            {
                "interface_id": item["id"],
                "forward_integrated_current_a": current,
                "relative_error": 0.0,
            }
            for item in interfaces
        ],
        "compatibility": {
            "unit": "A",
            "exterior_normal_flux_a": 0.0,
            "integrated_volume_divergence_a": 0.0,
            "net_compatibility_residual_a": 0.0,
            "weak_divergence_relative_error": 0.0,
        },
        "gates": [
            {
                "id": gate_id,
                "passed": True,
                "observed": observed,
                "threshold": threshold,
                "comparison": "<=",
                "unit": "relative",
            }
            for gate_id, observed, threshold in (
                ("source-terminal-balance-relative", 0.0, 1e-6),
                ("source-current-uniformity-relative", 0.0, 1e-6),
                ("source-transverse-component-relative", 0.0, 1e-8),
                ("interface-current-max-relative-error", 0.0, 1e-6),
                ("exterior-flux-relative-error", 0.0, 1e-10),
                ("weak-divergence-relative-error", 0.0, 1e-10),
                ("mixed-linear-relative-residual", 1e-13, 1e-12),
            )
        ],
        "provenance": {
            "canonical_command": "fixture only; no solve",
            "thread_count": 1,
            "environment": _artifact("environment/manifest.json", "6"),
            "hash_algorithm": "sha256",
        },
        "warnings": [],
        "limitations": ["Schema fixture only; not written as producing evidence."],
    }


def test_contract_and_synthetic_control_are_schema_valid_and_content_addressed():
    contract = load_json(CONTRACT_PATH)
    Draft202012Validator(load_json(CONTRACT_SCHEMA_PATH)).validate(contract)
    control = load_json(CONTROL_PATH)
    Draft202012Validator(load_json(CONTROL_SCHEMA_PATH)).validate(control)
    assert contract["control_fixture"]["sha256"] == _raw_sha256(CONTROL_PATH)
    Draft202012Validator.check_schema(load_json(REPORT_SCHEMA_PATH))


def test_contract_is_one_physical_closed_cycle_with_full_face_interfaces():
    contract = load_current_transfer_contract()
    assert len(contract["geometry"]["regions"]) == 12
    assert len(contract["topology"]["interfaces"]) == 12

    broken = copy.deepcopy(contract)
    broken["topology"]["interfaces"][-1]["to_region"] = "right-lead"
    with pytest.raises(CurrentTransferContractError, match="oriented cycle"):
        validate_current_transfer_contract(broken)

    displaced = copy.deepcopy(contract)
    displaced["geometry"]["regions"][1]["min_m"][0] += 1e-9
    with pytest.raises(CurrentTransferContractError, match="shared full face"):
        validate_current_transfer_contract(displaced)


def test_contract_cannot_enable_project_owned_transfer_numerics():
    contract = load_current_transfer_contract()
    mutated = copy.deepcopy(contract)
    mutated["integrations"]["current_transfer"][
        "project_owned_pde_or_linear_solver"
    ] = True
    with pytest.raises(CurrentTransferContractError, match="forbidden"):
        validate_current_transfer_contract(mutated)


def test_synthetic_one_amp_control_proves_equal_flux_and_zero_compatibility():
    contract = load_current_transfer_contract()
    metrics = validate_synthetic_control_fixture(contract)
    assert metrics == {
        "maximum_interface_current_relative_error": 0.0,
        "exterior_flux_relative_error": 0.0,
        "integrated_divergence_relative_error": 0.0,
        "compatibility_relative_error": 0.0,
    }
    control = load_json(CONTROL_PATH)
    assert control["field_generation"] == {
        "discrete_hdiv_field_generated": False,
        "magnetic_solve_performed": False,
    }
    assert not any(control["claims"].values())


def test_interface_evidence_rejects_local_error_missing_identity_units_and_source():
    contract = load_current_transfer_contract()
    fluxes = {item["id"]: 1.0 for item in contract["topology"]["interfaces"]}
    local_error = dict(fluxes)
    local_error["cathode-contact-to-right-lead"] = 0.99
    with pytest.raises(CurrentTransferContractError, match="interface .* exceeds"):
        validate_interface_flux_evidence(
            contract,
            interface_fluxes_a=local_error,
            cycle_current_a=1.0,
            exterior_normal_flux_a=0.0,
            integrated_volume_divergence_a=0.0,
            net_compatibility_residual_a=0.0,
            unit="A",
        )
    missing = dict(fluxes)
    missing.pop("return-to-left-bottom-elbow")
    with pytest.raises(CurrentTransferContractError, match="identity mismatch"):
        validate_interface_flux_evidence(
            contract,
            interface_fluxes_a=missing,
            cycle_current_a=1.0,
            exterior_normal_flux_a=0.0,
            integrated_volume_divergence_a=0.0,
            net_compatibility_residual_a=0.0,
            unit="A",
        )
    with pytest.raises(CurrentTransferContractError, match="must use A"):
        validate_interface_flux_evidence(
            contract,
            interface_fluxes_a=fluxes,
            cycle_current_a=1.0,
            exterior_normal_flux_a=0.0,
            integrated_volume_divergence_a=0.0,
            net_compatibility_residual_a=0.0,
            unit="A/m^2",
        )
    with pytest.raises(CurrentTransferContractError, match="compatibility"):
        validate_interface_flux_evidence(
            contract,
            interface_fluxes_a=fluxes,
            cycle_current_a=1.0,
            exterior_normal_flux_a=0.0,
            integrated_volume_divergence_a=0.0,
            net_compatibility_residual_a=1e-3,
            unit="A",
        )


def test_control_schema_forbids_any_diode_or_magnetic_claim():
    control = load_json(CONTROL_PATH)
    mutated = copy.deepcopy(control)
    mutated["claims"]["diode_magnetic_field"] = True
    with pytest.raises(ValidationError):
        Draft202012Validator(load_json(CONTROL_SCHEMA_PATH)).validate(mutated)


def test_direct_3d_admission_rejects_absent_hash_mismatch_and_rejected_status(
    tmp_path: Path,
):
    contract = load_current_transfer_contract()
    absent = tmp_path / "missing.json"
    with pytest.raises(CurrentTransferContractError, match="absent"):
        admit_direct_3d_source(
            contract,
            index_path=absent,
            expected_sha256="0" * 64,
            state_id="forward-0p1V",
        )

    rejected = _accepted_source()
    rejected["validation"]["status"] = "rejected"
    rejected["validation"]["claim_level"] = "characterization-only"
    path = tmp_path / "rejected-index.json"
    digest = _write_source_with_report(path, rejected)
    with pytest.raises(CurrentTransferContractError, match="not accepted"):
        admit_direct_3d_source(
            contract,
            index_path=path,
            expected_sha256=digest,
            state_id="forward-0p1V",
        )
    with pytest.raises(CurrentTransferContractError, match="hash mismatch"):
        admit_direct_3d_source(
            contract,
            index_path=path,
            expected_sha256="0" * 64,
            state_id="forward-0p1V",
        )


def test_current_transfer_source_policy_admits_v1_and_rejects_v0_identity(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    contract = load_current_transfer_contract()
    assert contract["source_policy"]["benchmark_id"] == (
        "pn-junction-3d-symmetry-study-v1"
    )
    predecessor = _accepted_source()
    predecessor["benchmark"]["id"] = "pn-junction-3d-symmetry-study-v0"
    path = tmp_path / "v0-index.json"
    digest = _write_source_with_report(path, predecessor)
    monkeypatch.setattr(
        scalable_bundle,
        "validate_bundle_index",
        lambda index_path, require_accepted: predecessor,
    )
    with pytest.raises(CurrentTransferContractError, match="wrong semiconductor"):
        admit_direct_3d_source(
            contract,
            index_path=path,
            expected_sha256=digest,
            state_id="forward-0p1V",
        )


def test_admitted_full_face_metadata_derives_only_the_signed_si_cycle_current(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    contract = load_current_transfer_contract()
    index = _accepted_source()
    path = tmp_path / "accepted-index.json"
    digest = _write_source_with_report(path, index)
    monkeypatch.setattr(
        scalable_bundle,
        "validate_bundle_index",
        lambda index_path, require_accepted: index,
    )
    admission = admit_direct_3d_source(
        contract,
        index_path=path,
        expected_sha256=digest,
        state_id="forward-0p1V",
    )
    assert admission.axis_current_density_a_per_m2 == 2.0
    assert admission.cycle_current_a == 2e-12
    assert admission.state_analysis_chunk_sha256 == "3" * 64

    wrong_unit = copy.deepcopy(index)
    wrong_unit["states"][0]["fields"]["total_current_density"]["unit"] = "A/cm^2"
    wrong_path = tmp_path / "wrong-unit.json"
    wrong_digest = _write_source_with_report(wrong_path, wrong_unit)
    monkeypatch.setattr(
        scalable_bundle,
        "validate_bundle_index",
        lambda index_path, require_accepted: wrong_unit,
    )
    with pytest.raises(CurrentTransferContractError, match="SI contract"):
        admit_direct_3d_source(
            contract,
            index_path=wrong_path,
            expected_sha256=wrong_digest,
            state_id="forward-0p1V",
        )


def test_source_diagnostics_and_total_conventional_current_are_decisive(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    contract = load_current_transfer_contract()
    for mutation, message in (
        ("uniformity", "current_uniformity"),
        ("sum", r"Jn\+Jp"),
    ):
        index = _accepted_source()
        if mutation == "uniformity":
            index["states"][0]["diagnostics"]["current_uniformity"] = 2e-6
        else:
            index["states"][0]["terminals"]["anode"][
                "total_current_density_a_per_m2"
            ] = 3.0
        path = tmp_path / f"{mutation}.json"
        digest = _write_source_with_report(path, index)
        monkeypatch.setattr(
            scalable_bundle,
            "validate_bundle_index",
            lambda index_path, require_accepted, value=index: value,
        )
        with pytest.raises(CurrentTransferContractError, match=message):
            admit_direct_3d_source(
                contract,
                index_path=path,
                expected_sha256=digest,
                state_id="forward-0p1V",
            )


def test_physical_report_contract_is_distinct_and_recomputes_every_flux_gate():
    contract = load_current_transfer_contract()
    report = _accepted_transfer_report(contract)
    metrics = validate_current_transfer_report(contract, report)
    assert metrics["maximum_interface_current_relative_error"] == 0.0

    stale = copy.deepcopy(report)
    stale["interface_fluxes"][3]["forward_integrated_current_a"] *= 0.99
    with pytest.raises(CurrentTransferContractError, match="interface .* exceeds"):
        validate_current_transfer_report(contract, stale)

    wrong_tags = copy.deepcopy(report)
    wrong_tags["mesh"]["interface_physical_tags"].pop("right-bottom-elbow-to-return")
    with pytest.raises(CurrentTransferContractError, match="physical-tag identity"):
        validate_current_transfer_report(contract, wrong_tags)

    wrong_topology = copy.deepcopy(report)
    wrong_topology["current_field"]["topology_sha256"] = "0" * 64
    with pytest.raises(
        CurrentTransferContractError, match="exact accepted transfer mesh"
    ):
        validate_current_transfer_report(contract, wrong_topology)


def test_rejected_or_synthetic_evidence_cannot_claim_accepted_physical_transfer():
    contract = load_current_transfer_contract()
    report = _accepted_transfer_report(contract)
    rejected = copy.deepcopy(report)
    rejected["status"] = "rejected"
    with pytest.raises(ValidationError):
        Draft202012Validator(load_json(REPORT_SCHEMA_PATH)).validate(rejected)
    with pytest.raises(ValidationError):
        Draft202012Validator(load_json(REPORT_SCHEMA_PATH)).validate(
            load_json(CONTROL_PATH)
        )
