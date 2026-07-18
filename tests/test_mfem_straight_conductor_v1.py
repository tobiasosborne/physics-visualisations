from __future__ import annotations

import hashlib
import math
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator
from jsonschema.exceptions import ValidationError

from physics_visualisations.io import load_json, sha256_json
from physics_visualisations.mfem_straight_conductor_v1 import (
    B_FLUX_IDS,
    CONTRACT_PATH,
    CONTRACT_SCHEMA_PATH,
    CURRENT_IDS,
    NATIVE_SCHEMA_PATH,
    REPORT_SCHEMA_PATH,
    SURFACE_IDS,
    StraightConductorV1ContractError,
    analytic_b_flux_wb,
    analytic_b_l2_norm_t_sqrt_m3,
    analytic_enclosed_current_a,
    load_contract,
    preflight,
    validate_native,
)

ROOT = Path(__file__).resolve().parents[1]


def _native() -> dict:
    contract = load_contract()
    disks = contract["observations"]["current_disks"]
    patches = contract["observations"]["b_flux_patches"]
    owners = ([2], [1, 2], [1, 2, 3], [1, 2, 3], [2], [1], [3], [1])
    areas = [
        *[math.pi * disk["radius_m"] ** 2 for disk in disks],
        *[
            (patch["x_interval_m"][1] - patch["x_interval_m"][0])
            * (patch["z_interval_m"][1] - patch["z_interval_m"][0])
            for patch in patches
        ],
    ]
    full_norm = analytic_b_l2_norm_t_sqrt_m3(contract, (0.0, 0.3))
    shell_norm = analytic_b_l2_norm_t_sqrt_m3(contract, (0.12, 0.18))
    return {
        "schema_version": "mfem-straight-conductor-v1-native/v0",
        "mesh": {
            "dimension": 3,
            "element": "tetrahedron",
            "elements": 100,
            "boundary_elements": 40,
            "conformal_surfaces": [
                {
                    "id": identifier,
                    "face_count": 12,
                    "unique_face_count": 12,
                    "all_faces_have_two_owners": True,
                    "internal_faces_in_boundary": False,
                    "owner_attributes": owner,
                    "orientation_dot_min": 1.0,
                    "area_m2": area,
                }
                for identifier, owner, area in zip(
                    SURFACE_IDS, owners, areas, strict=True
                )
            ],
        },
        "h_recovery": {
            "system": "M_H H = F_H(mu^-1 B)",
            "iterations": 20,
            "iteration_limit": 500,
            "exhausted": False,
            "reported_converged": True,
            "relative_residual": 1e-12,
        },
        "div_b_relative_l2": 1e-12,
        "current_disks": [
            {
                "id": disk["id"],
                "flux_a": analytic_enclosed_current_a(contract, disk["radius_m"]),
                "repeat_flux_a": analytic_enclosed_current_a(
                    contract, disk["radius_m"]
                ),
                "rescaled": False,
            }
            for disk in disks
        ],
        "b_flux_patches": [
            {
                "id": patch["id"],
                "flux_wb": analytic_b_flux_wb(
                    contract,
                    patch["x_interval_m"],
                    patch["z_interval_m"][1] - patch["z_interval_m"][0],
                ),
                "repeat_flux_wb": analytic_b_flux_wb(
                    contract,
                    patch["x_interval_m"],
                    patch["z_interval_m"][1] - patch["z_interval_m"][0],
                ),
                "rescaled": False,
            }
            for patch in patches
        ],
        "b_volume": {
            "full": {
                "error_l2_t_sqrt_m3": 0.0,
                "reference_l2_t_sqrt_m3": full_norm,
                "numeric_l2_t_sqrt_m3": full_norm,
            },
            "shell": {
                "error_l2_t_sqrt_m3": 0.0,
                "reference_l2_t_sqrt_m3": shell_norm,
                "numeric_l2_t_sqrt_m3": shell_norm,
            },
        },
        "operations": {
            "solve": False,
            "mesh_generation": False,
            "point_sampling": False,
            "line_sampling": False,
            "projection": False,
            "rescaling": False,
        },
    }


def test_preflight_is_hash_bound_and_performs_no_external_operation() -> None:
    contract = load_contract()
    result = preflight()
    assert result == {
        "status": "mesh-api-preflight-only-observer-successor-required",
        "benchmark_id": "mfem-straight-conductor-v1",
        "benchmark_sha256": sha256_json(contract),
        "observer_source_sha256": contract["dependency"]["observer"]["source_sha256"],
        "observer_image_id": contract["dependency"]["observer"]["image_id"],
        "observer_executable_sha256": contract["dependency"]["observer"][
            "executable_sha256"
        ],
        "observer_acceptance_eligible": False,
        "observer_blocker": (
            "v1 uses a coefficient linear form with default quadrature instead of "
            "Tesla's exact HDiv-to-HCurl mixed mass form and explicit rule"
        ),
        "unique_future_solve_count": 7,
        "shared_anchor_id": "mesh-fine",
        "docker_built": False,
        "docker_inspected": False,
        "mesh_generated": False,
        "solver_run": False,
        "release_acceptance": False,
    }
    assert (
        contract["inherited_v0"]["benchmark_sha256"]
        == hashlib.sha256(
            (ROOT / contract["inherited_v0"]["benchmark"]).read_bytes()
        ).hexdigest()
    )
    assert (
        contract["inherited_v0"]["adapter_sha256"]
        == hashlib.sha256(
            (ROOT / contract["inherited_v0"]["adapter"]).read_bytes()
        ).hexdigest()
    )
    assert sha256_json(contract) != sha256_json(
        load_json(ROOT / "benchmarks" / "mfem-straight-conductor-v0.json")
    )


def test_retained_observer_build_record_matches_schema_and_contract() -> None:
    contract = load_contract()
    record = load_json(
        ROOT
        / "runs"
        / "2026-07-16-mfem-straight-conductor-v1-observer"
        / "observer-build.json"
    )
    schema = load_json(
        ROOT / "schemas" / "mfem-straight-conductor-v1-observer-build.schema.json"
    )
    Draft202012Validator(schema).validate(record)
    assert record["benchmark"] == {
        "id": contract["id"],
        "semantic_sha256": sha256_json(contract),
        "file_sha256": hashlib.sha256(CONTRACT_PATH.read_bytes()).hexdigest(),
    }
    assert (
        record["container"]["image_id"]
        == contract["dependency"]["observer"]["image_id"]
    )
    assert (
        record["container"]["executable_sha256"]
        == contract["dependency"]["observer"]["executable_sha256"]
    )


def test_observer_source_has_only_read_only_compatible_observation_seams() -> None:
    contract = load_contract()
    source = (ROOT / contract["dependency"]["observer"]["source"]).read_text(
        encoding="utf-8"
    )
    for token in (
        "VectorFEMassIntegrator",
        "DiscreteLinearOperator",
        "CurlInterpolator",
        "GetFaceElements",
        "VolumeNorms",
    ):
        assert token in source
    for forbidden in (
        "FindPoints",
        "FieldCrossSectionCurrent",
        "AmpereCurrent",
        "TeslaSolver",
        ".Solve(",
        "Mesh::Make",
    ):
        assert forbidden not in source


def test_finite_radius_oracle_matches_closed_forms_and_zero_exterior() -> None:
    contract = load_contract()
    current = contract["source"]["current_a"]
    assert analytic_enclosed_current_a(contract, 0.15) == current
    assert analytic_enclosed_current_a(contract, 0.35) == 0.0
    gap_flux = analytic_b_flux_wb(contract, [0.12, 0.18], 0.1)
    expected_flux = (
        0.1
        * contract["physics"]["permeability_h_per_m"]
        * current
        / (2 * math.pi)
        * math.log(0.18 / 0.12)
    )
    assert math.isclose(gap_flux, expected_flux, rel_tol=1e-14, abs_tol=0)
    assert analytic_b_flux_wb(contract, [0.32, 0.38], 0.1) == 0.0
    shell_norm = analytic_b_l2_norm_t_sqrt_m3(contract, (0.12, 0.18))
    expected_norm_squared = (
        contract["geometry"]["periodic_length_m"]
        * contract["physics"]["permeability_h_per_m"] ** 2
        * current**2
        / (2 * math.pi)
        * math.log(0.18 / 0.12)
    )
    assert math.isclose(shell_norm**2, expected_norm_squared, rel_tol=1e-14)


def test_mesh_air_mesh_and_air_domain_studies_are_isolated_with_shared_anchor() -> None:
    studies = load_contract()["studies"]
    assert [item["id"] for item in studies["mesh"]] == [
        "mesh-coarse",
        "mesh-medium",
        "mesh-fine",
    ]
    assert studies["mesh"][-1] == studies["air_mesh"][-1]
    assert studies["mesh"][-1] == studies["air_domain"][-1]
    assert (
        len(
            {
                item["id"]
                for study in ("mesh", "air_mesh", "air_domain")
                for item in studies[study]
            }
        )
        == 7
    )


def test_contract_schema_and_semantics_reject_threshold_hash_and_probe_mutations(
    tmp_path: Path,
) -> None:
    contract = load_json(CONTRACT_PATH)
    contract["acceptance"]["current_flux_relative_error"] = 0.2
    path = tmp_path / "mutated.json"
    path.write_text(__import__("json").dumps(contract), encoding="utf-8")
    with pytest.raises(StraightConductorV1ContractError, match="schema violation"):
        load_contract(path)

    contract = load_json(CONTRACT_PATH)
    contract["inherited_v0"]["benchmark_sha256"] = "0" * 64
    path.write_text(__import__("json").dumps(contract), encoding="utf-8")
    with pytest.raises(StraightConductorV1ContractError, match="v0 benchmark hash"):
        load_contract(path)

    contract = load_json(CONTRACT_PATH)
    contract["observations"]["current_disks"][1]["z_m"] = -0.12
    path.write_text(__import__("json").dumps(contract), encoding="utf-8")
    with pytest.raises(StraightConductorV1ContractError, match="axially separated"):
        load_contract(path)

    contract = load_json(CONTRACT_PATH)
    contract["observations"]["ampere_loops"] = []
    with pytest.raises(ValidationError):
        Draft202012Validator(load_json(CONTRACT_SCHEMA_PATH)).validate(contract)


def test_native_compatible_observations_recompute_characterization_gates() -> None:
    native = _native()
    report = validate_native(
        native,
        configuration_id="mesh-fine",
        primary_linear_relative_residual=1e-12,
    )
    assert report["status"] == "compatible-observables-pass-proceed-to-convergence"
    assert report["claim_level"] == "configuration-characterization-only"
    assert len(report["gates"]) == 41
    assert all(gate["passed"] for gate in report["gates"])
    assert [item["id"] for item in report["current_disks"]] == CURRENT_IDS
    assert [item["id"] for item in report["b_flux_patches"]] == B_FLUX_IDS
    assert report["operations"]["release_acceptance"] is False


def test_native_association_topology_and_old_observable_mutations_fail() -> None:
    native = _native()
    native["mesh"]["conformal_surfaces"][1]["owner_attributes"] = [1]
    with pytest.raises(StraightConductorV1ContractError, match="radial-region owners"):
        validate_native(
            native,
            configuration_id="mesh-fine",
            primary_linear_relative_residual=1e-12,
        )

    native = _native()
    native["mesh"]["conformal_surfaces"][0]["unique_face_count"] -= 1
    with pytest.raises(
        StraightConductorV1ContractError, match="counted more than once"
    ):
        validate_native(
            native,
            configuration_id="mesh-fine",
            primary_linear_relative_residual=1e-12,
        )

    native = _native()
    native["ampere_loops"] = []
    with pytest.raises(StraightConductorV1ContractError, match="schema violation"):
        validate_native(
            native,
            configuration_id="mesh-fine",
            primary_linear_relative_residual=1e-12,
        )


def test_sign_residual_and_reference_mutations_fail_named_gates() -> None:
    native = _native()
    native["current_disks"][1]["flux_a"] *= -1
    native["current_disks"][1]["repeat_flux_a"] *= -1
    native["h_recovery"]["relative_residual"] = 1e-3
    native["b_volume"]["shell"]["reference_l2_t_sqrt_m3"] *= 1.1
    report = validate_native(
        native,
        configuration_id="mesh-fine",
        primary_linear_relative_residual=1e-12,
    )
    assert report["status"] == "rejected"
    failed = {gate["id"] for gate in report["gates"] if not gate["passed"]}
    assert "mesh-fine:current-source-free-gap:current-flux" in failed
    assert "mesh-fine:H-recovery-residual" in failed
    assert "mesh-fine:B-shell-reference-quadrature" in failed


def test_all_v1_schemas_are_strict() -> None:
    for path in (CONTRACT_SCHEMA_PATH, NATIVE_SCHEMA_PATH, REPORT_SCHEMA_PATH):
        Draft202012Validator.check_schema(load_json(path))

    native = _native()
    native["current_disks"][0]["association"] = "node"
    with pytest.raises(ValidationError):
        Draft202012Validator(load_json(NATIVE_SCHEMA_PATH)).validate(native)

    report = validate_native(
        _native(),
        configuration_id="mesh-fine",
        primary_linear_relative_residual=1e-12,
    )
    report["operations"]["point_sampling"] = True
    with pytest.raises(ValidationError):
        Draft202012Validator(load_json(REPORT_SCHEMA_PATH)).validate(report)
