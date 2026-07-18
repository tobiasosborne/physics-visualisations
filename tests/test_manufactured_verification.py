import copy
import math
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator

from physics_visualisations.io import load_json, sha256_bytes, sha256_json
from physics_visualisations.manufactured_verification import (
    ManufacturedVerificationError,
    assess_solver_evidence,
    bernoulli_reference,
    dual_cell_continuity_residual_map,
    manufactured_values,
    preflight,
    probe_devsim_bernoulli,
    validate_specification,
)

ROOT = Path(__file__).resolve().parents[1]
V0_SPEC_PATH = ROOT / "benchmarks" / "semiconductor-manufactured-operators-v0.json"
V1_SPEC_PATH = ROOT / "benchmarks" / "semiconductor-manufactured-operators-v1.json"
V2_SPEC_PATH = ROOT / "benchmarks" / "semiconductor-manufactured-operators-v2.json"
SPEC_PATH = V2_SPEC_PATH

V0_SEMANTIC_SHA256 = "53361508258886423bccc754c76cda1127135b61e817c3befabc74269faa778c"
V0_BYTE_SHA256 = "ca688cc29fc9b8d05a85341c3fdff6dcfd0cb3e5fa4b788549a859bf99602d41"
V1_SEMANTIC_SHA256 = "7b6046905eec5e90a9b3e2def9354c29d323eb98a4e61b5fd70f082547af7901"
V1_BYTE_SHA256 = "7dcfb9951c369ef172f8a23fd32a3bffd1de7c86d5bc6d79ac1dc47232d40628"
V2_SEMANTIC_SHA256 = "1b16b8a9086880098f9c11ed7cc07850beee2b793a9f7ad04f703e9d2b725066"


def _spec() -> dict:
    return load_json(SPEC_PATH)


def _accepted_synthetic_evidence(spec: dict) -> dict:
    errors = (
        {
            "potential": 4e-4,
            "electron_density": 3e-4,
            "hole_density": 3e-4,
            "electron_current_density": 1.6e-2,
            "hole_current_density": 1.6e-2,
        },
        {
            "potential": 1e-4,
            "electron_density": 7.5e-5,
            "hole_density": 7.5e-5,
            "electron_current_density": 8e-3,
            "hole_current_density": 8e-3,
        },
        {
            "potential": 2.5e-5,
            "electron_density": 1.875e-5,
            "hole_density": 1.875e-5,
            "electron_current_density": 4e-3,
            "hole_current_density": 4e-3,
        },
    )
    levels = []
    for index, level in enumerate(spec["mesh_refinement"]["levels"]):
        levels.append(
            {
                **level,
                "node_count": 21 * 2**index,
                "input_sha256": f"{index + 1}" * 64,
                "result_sha256": f"{index + 4}" * 64,
                "solver_final_relative_error": 1e-13,
                "row_semantics": "dirichlet-constraint-rows-not-continuity-pde-rows",
                "adapter_contract": {
                    "assembly_rhs_maximum_relative": 1e-14,
                    "contact_potential_maximum_abs_v": 1e-14,
                    "contact_electron_maximum_relative": 1e-14,
                    "contact_hole_maximum_relative": 1e-14,
                    "terminal_current_mapping_maximum_relative": 1e-14,
                },
                "relative_l2_errors": errors[index],
                "continuity_residuals": {
                    "electron_maximum_local_relative": 1e-10,
                    "hole_maximum_local_relative": 2e-10,
                    "electron_global_relative": 1e-12,
                    "hole_global_relative": 2e-12,
                },
            }
        )
    return {
        "$schema": "../../schemas/manufactured-solver-evidence.schema.json",
        "schema_version": "manufactured-solver-evidence/v0",
        "benchmark": {"id": spec["id"], "sha256": sha256_json(spec)},
        "solver": {
            "name": "DEVSIM",
            "version": "2.10.0",
            "converged": True,
            "all_levels_fresh": True,
        },
        "field_contracts": copy.deepcopy(spec["field_contracts"]),
        "levels": levels,
    }


@pytest.mark.parametrize("spec_path", [V0_SPEC_PATH, V1_SPEC_PATH, V2_SPEC_PATH])
def test_contract_matches_schema_and_preflight_is_explicitly_no_solve(
    spec_path: Path,
) -> None:
    spec = load_json(spec_path)
    Draft202012Validator(
        load_json(ROOT / "schemas" / "manufactured-semiconductor-benchmark.schema.json")
    ).validate(spec)
    result = preflight(spec)
    assert result["status"] == "preflight-passed-no-solver-evidence"
    assert result["solve_performed"] is False
    assert all(gate["passed"] for gate in result["gates"])


def test_v0_is_byte_frozen_and_v1_changes_only_preregistered_stopping_policy() -> None:
    v0 = load_json(V0_SPEC_PATH)
    v1 = load_json(V1_SPEC_PATH)
    assert sha256_bytes(V0_SPEC_PATH.read_bytes()) == V0_BYTE_SHA256
    assert sha256_json(v0) == V0_SEMANTIC_SHA256
    assert sha256_json(v1) == V1_SEMANTIC_SHA256
    assert sha256_bytes(V1_SPEC_PATH.read_bytes()) == V1_BYTE_SHA256

    normalised_v1 = copy.deepcopy(v1)
    normalised_v1["id"] = v0["id"]
    for command_name in (
        "preflight_command",
        "bernoulli_probe_command",
        "assembly_probe_command",
        "production_solver_command",
    ):
        assert (
            "semiconductor-manufactured-operators-v1.json"
            in normalised_v1["execution"][command_name]
        )
        normalised_v1["execution"][command_name] = v0["execution"][command_name]
    normalised_v1["execution"]["solver_options"]["absolute_error"] = 1e-20

    assert v1["execution"]["solver_options"]["absolute_error"] == 1e-18
    assert v1["execution"]["solver_options"]["relative_error"] == 1e-12
    assert v1["acceptance"] == v0["acceptance"]
    assert normalised_v1 == v0

    benchmark_validator = Draft202012Validator(
        load_json(ROOT / "schemas" / "manufactured-semiconductor-benchmark.schema.json")
    )
    crossed_policy = copy.deepcopy(v1)
    crossed_policy["execution"]["solver_options"]["absolute_error"] = 1e-20
    assert list(benchmark_validator.iter_errors(crossed_policy))


def test_v2_orientation_selection_and_preregistered_mesh_are_explicit() -> None:
    v1 = load_json(V1_SPEC_PATH)
    v2 = load_json(V2_SPEC_PATH)
    assert sha256_json(v2) == V2_SEMANTIC_SHA256
    assert v2["schema_version"] == "manufactured-semiconductor-benchmark/v1"
    assert v2["contact_current_convention"]["devsim_api_orientation"] == (
        "positive-from-contact-into-region"
    )
    assert v2["mesh_refinement"]["levels"] == [
        {"id": "coarse", "maximum_spacing_m": 1.25e-8},
        {"id": "medium", "maximum_spacing_m": 6.25e-9},
        {"id": "fine", "maximum_spacing_m": 3.12501e-9},
    ]
    basis = v2["mesh_refinement"]["successor_basis"]
    assert basis["parent_benchmark_sha256"] == V1_SEMANTIC_SHA256
    assert basis["parent_validation_report_sha256"] == (
        "5100eda452d1f2bdb3d6d5f2a19bf6cb6c156e0ce1ccaafdb3f43e45aa167e14"
    )
    assert min(basis["observed_adjacent_pair_orders"]["electron_current_density"]) > 1.0

    comparable_v2 = copy.deepcopy(v2)
    comparable_v2["schema_version"] = v1["schema_version"]
    comparable_v2["id"] = v1["id"]
    comparable_v2["mesh_refinement"] = v1["mesh_refinement"]
    comparable_v2.pop("contact_current_convention")
    for command_name in (
        "preflight_command",
        "bernoulli_probe_command",
        "assembly_probe_command",
        "production_solver_command",
    ):
        comparable_v2["execution"][command_name] = v1["execution"][command_name]
    assert comparable_v2 == v1


def test_identity_schemas_accept_only_exact_versioned_id_hash_pairs() -> None:
    evidence_schema = load_json(
        ROOT / "schemas" / "manufactured-solver-evidence.schema.json"
    )
    for spec_path in (V0_SPEC_PATH, V1_SPEC_PATH, V2_SPEC_PATH):
        spec = load_json(spec_path)
        evidence = _accepted_synthetic_evidence(spec)
        Draft202012Validator(evidence_schema).validate(evidence)

        mismatched = copy.deepcopy(evidence)
        mismatched["benchmark"]["sha256"] = (
            V0_SEMANTIC_SHA256 if spec_path != V0_SPEC_PATH else V2_SEMANTIC_SHA256
        )
        assert list(Draft202012Validator(evidence_schema).iter_errors(mismatched))


def test_manufactured_sources_satisfy_frozen_operator_signs() -> None:
    spec = _spec()
    length = spec["domain"]["x_max_m"] - spec["domain"]["x_min_m"]
    x = 0.31 * length
    step = 1e-4 * length
    left = manufactured_values(spec, x - step)
    centre = manufactured_values(spec, x)
    right = manufactured_values(spec, x + step)

    permittivity = (
        spec["material"]["relative_permittivity"]
        * spec["material"]["vacuum_permittivity_f_per_m"]
    )
    poisson = (
        -permittivity
        * (right["potential_v"] - 2.0 * centre["potential_v"] + left["potential_v"])
        / step**2
    )
    assert poisson == pytest.approx(centre["poisson_charge_density_c_per_m3"], rel=2e-7)

    electron_divergence = (
        right["electron_current_density_a_per_m2"]
        - left["electron_current_density_a_per_m2"]
    ) / (2.0 * step)
    hole_divergence = (
        right["hole_current_density_a_per_m2"] - left["hole_current_density_a_per_m2"]
    ) / (2.0 * step)
    assert electron_divergence + centre[
        "electron_generation_charge_density_a_per_m3"
    ] == pytest.approx(0.0, abs=2e-7 * abs(electron_divergence))
    assert hole_divergence + centre[
        "hole_generation_charge_density_a_per_m3"
    ] == pytest.approx(0.0, abs=2e-7 * abs(hole_divergence))


def test_manufactured_carriers_remain_positive_and_boundaries_are_exact() -> None:
    spec = _spec()
    length = spec["domain"]["x_max_m"]
    samples = [manufactured_values(spec, length * index / 100) for index in range(101)]
    assert min(sample["electron_density_per_m3"] for sample in samples) > 0.0
    assert min(sample["hole_density_per_m3"] for sample in samples) > 0.0
    for name, x in (("x_min", 0.0), ("x_max", length)):
        exact = manufactured_values(spec, x)
        boundary = spec["boundary_conditions"][name]
        assert exact["potential_v"] == pytest.approx(boundary["potential_v"])
        assert exact["electron_density_per_m3"] == pytest.approx(
            boundary["electron_density_per_m3"]
        )
        assert exact["hole_density_per_m3"] == pytest.approx(
            boundary["hole_density_per_m3"]
        )


@pytest.mark.parametrize("argument", [1e-12, 1.0, 50.0, 700.0])
def test_high_precision_bernoulli_oracle_has_exact_symmetry(
    argument: float,
) -> None:
    positive = bernoulli_reference(argument)
    negative = bernoulli_reference(-argument)
    assert negative == pytest.approx(positive + argument, rel=2e-15, abs=2e-15)


@pytest.mark.integration
def test_devsim_bernoulli_expression_probe_covers_extremes_without_a_solve() -> None:
    result = probe_devsim_bernoulli(_spec())
    assert result["status"] == "accepted-no-solve-probe"
    assert result["solve_performed"] is False
    assert result["solver"] == {"name": "DEVSIM", "version": "2.10.0"}
    assert all(gate["passed"] for gate in result["gates"])


def test_dual_cell_map_preserves_orientation_units_and_association() -> None:
    residual_map = dual_cell_continuity_residual_map(
        edges=[[0, 1]],
        edge_current_density_a_per_m2=[2.0],
        edge_interface_measure_m2=[3.0],
        dual_cell_volume_m3=[0.25, 0.25],
        integrated_node_source_a=[0.0, 0.0],
        boundary_outward_current_a=[-6.0, 6.0],
        normalisation_floor_a=1e-30,
    )
    assert residual_map["integrated_residual"]["values"] == [0.0, 0.0]
    assert residual_map["residual_density"]["values"] == [0.0, 0.0]
    assert residual_map["residual_density"]["association"] == "node-dual-cell"
    assert residual_map["residual_density"]["basis_order"] == 0
    assert residual_map["residual_density"]["unit"] == "A/m^3"
    assert residual_map["metrics"]["maximum_local_relative"] == 0.0
    assert residual_map["metrics"]["global_relative"] == 0.0
    Draft202012Validator(
        load_json(ROOT / "schemas" / "dual-cell-continuity-residual-map.schema.json")
    ).validate(residual_map)


def test_edge_orientation_mutation_is_visible_in_local_residual_map() -> None:
    residual_map = dual_cell_continuity_residual_map(
        edges=[[1, 0]],
        edge_current_density_a_per_m2=[2.0],
        edge_interface_measure_m2=[3.0],
        dual_cell_volume_m3=[0.25, 0.25],
        integrated_node_source_a=[0.0, 0.0],
        boundary_outward_current_a=[-6.0, 6.0],
        normalisation_floor_a=1e-30,
    )
    assert residual_map["integrated_residual"]["values"] == [-12.0, 12.0]
    assert residual_map["metrics"]["maximum_local_relative"] == 1.0


@pytest.mark.parametrize(
    "mutation",
    [
        ("electron_current_density", "unit", "V/m"),
        ("electron_current_density", "orientation", "node-1-to-node-0"),
        ("electron_continuity_residual_density", "association", "node"),
        ("electron_continuity_residual_density", "basis_order", 1),
    ],
)
def test_unit_sign_and_association_mutations_reject_solver_evidence(
    mutation: tuple[str, str, object],
) -> None:
    spec = _spec()
    evidence = _accepted_synthetic_evidence(spec)
    field, key, value = mutation
    evidence["field_contracts"][field][key] = value
    report = assess_solver_evidence(spec, evidence)
    assert report["status"] == "rejected"
    gate = next(
        gate
        for gate in report["gates"]
        if gate["id"] == "field-unit-sign-association-contract"
    )
    assert gate["passed"] is False


def test_synthetic_refinement_evidence_passes_all_recomputed_gates() -> None:
    spec = _spec()
    evidence = _accepted_synthetic_evidence(spec)
    Draft202012Validator(
        load_json(ROOT / "schemas" / "manufactured-solver-evidence.schema.json")
    ).validate(evidence)
    report = assess_solver_evidence(spec, evidence)
    Draft202012Validator(
        load_json(ROOT / "schemas" / "manufactured-verification-report.schema.json")
    ).validate(report)
    assert report["status"] == "accepted"
    assert all(gate["passed"] for gate in report["gates"])


def test_nonfinite_evidence_produces_repeatable_rejected_report() -> None:
    spec = _spec()
    evidence = _accepted_synthetic_evidence(spec)
    evidence["levels"][0]["relative_l2_errors"]["potential"] = math.nan
    first = assess_solver_evidence(spec, evidence)
    second = assess_solver_evidence(spec, evidence)
    assert first == second
    assert first["status"] == "rejected"
    assert first["input_evidence_sha256"] is None
    assert first["gates"][0]["id"] == "evidence-structure"
    assert any("finite" in warning for warning in first["warnings"])


def test_failed_refinement_order_and_nonconvergence_are_retained() -> None:
    spec = _spec()
    evidence = _accepted_synthetic_evidence(spec)
    evidence["solver"]["converged"] = False
    evidence["levels"][1]["relative_l2_errors"]["potential"] = 8e-4
    report = assess_solver_evidence(spec, evidence)
    assert report["status"] == "rejected"
    failures = {gate["id"] for gate in report["gates"] if not gate["passed"]}
    assert "solver-converged" in failures
    assert "pairwise-order:coarse:medium:potential" in failures


def test_failed_adapter_or_contact_row_audit_cannot_be_accepted() -> None:
    spec = _spec()
    evidence = _accepted_synthetic_evidence(spec)
    evidence["levels"][0]["adapter_contract"]["assembly_rhs_maximum_relative"] = 1e-3
    evidence["levels"][1]["adapter_contract"][
        "terminal_current_mapping_maximum_relative"
    ] = 1e-3
    report = assess_solver_evidence(spec, evidence)
    assert report["status"] == "rejected"
    failures = {gate["id"] for gate in report["gates"] if not gate["passed"]}
    assert "adapter-contract:coarse:assembly_rhs_maximum_relative" in failures
    assert (
        "adapter-contract:medium:terminal_current_mapping_maximum_relative" in failures
    )


def test_poisson_sign_contract_mutation_fails_preflight() -> None:
    spec = _spec()
    spec["manufactured_solution"]["operator_signs"]["poisson"] = (
        "div(epsilon*grad(psi))=rho"
    )
    with pytest.raises(ManufacturedVerificationError, match="poisson"):
        validate_specification(spec)


def test_residual_map_rejects_nonfinite_and_invalid_cardinality() -> None:
    with pytest.raises(ManufacturedVerificationError, match="finite"):
        dual_cell_continuity_residual_map(
            edges=[[0, 1]],
            edge_current_density_a_per_m2=[math.inf],
            edge_interface_measure_m2=[1.0],
            dual_cell_volume_m3=[1.0, 1.0],
            integrated_node_source_a=[0.0, 0.0],
            boundary_outward_current_a=[0.0, 0.0],
            normalisation_floor_a=1e-30,
        )
    with pytest.raises(ManufacturedVerificationError, match="equal length"):
        dual_cell_continuity_residual_map(
            edges=[[0, 1]],
            edge_current_density_a_per_m2=[],
            edge_interface_measure_m2=[1.0],
            dual_cell_volume_m3=[1.0, 1.0],
            integrated_node_source_a=[0.0, 0.0],
            boundary_outward_current_a=[0.0, 0.0],
            normalisation_floor_a=1e-30,
        )
