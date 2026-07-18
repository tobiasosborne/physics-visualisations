import copy
import math

import pytest
from jsonschema import ValidationError

from physics_visualisations.silicon_models import (
    SiliconModelContractError,
    arora_mobility_m2_per_v_s,
    charge_transport_region_mapping,
    install_devsim_model_pack_models,
    intrinsic_density_per_m3,
    load_silicon_model_pack,
    misiakos_tsamakis_raw_intrinsic_density_per_m3,
    radiative_recombination_rate_per_m3_s,
    srh_recombination_rate_per_m3_s,
    total_bulk_recombination_rate_per_m3_s,
    traditional_auger_recombination_rate_per_m3_s,
    validate_silicon_model_pack,
)


@pytest.fixture(scope="module")
def model_pack() -> dict:
    model, _ = load_silicon_model_pack()
    return model


def test_model_pack_has_frozen_primary_source_provenance(model_pack: dict) -> None:
    assert {source["doi"] for source in model_pack["provenance"].values()} == {
        "10.1109/T-ED.1982.20698",
        "10.1063/1.354551",
        "10.1063/1.1529297",
        "10.1103/PhysRev.87.835",
        "10.1103/PhysRev.87.387",
        "10.1063/1.89694",
        "10.1103/PhysRevB.86.165202",
        "10.1063/1.1610231",
    }
    assert "advanced_ce_auger" not in model_pack["recombination"]
    assert model_pack["recombination"]["srh"]["calibration_claim"] == (
        "numerical-regression-input-only"
    )


def test_arora_known_points_and_si_conversion(model_pack: dict) -> None:
    assert arora_mobility_m2_per_v_s(
        model_pack, "electron", 0.0, 300.0
    ) == pytest.approx(0.1339812247324288, rel=2e-15)
    assert arora_mobility_m2_per_v_s(model_pack, "hole", 0.0, 300.0) == pytest.approx(
        0.04612663586786008, rel=2e-15
    )
    assert arora_mobility_m2_per_v_s(
        model_pack, "electron", 1.26e23, 300.0
    ) == pytest.approx(0.0713906123662144, rel=2e-15)
    assert arora_mobility_m2_per_v_s(
        model_pack, "hole", 2.35e23, 300.0
    ) == pytest.approx(0.025778317933930036, rel=2e-15)


def test_arora_is_positive_and_decreases_with_doping(model_pack: dict) -> None:
    densities = (0.0, 1e22, 1e24, 1e26)
    for carrier in ("electron", "hole"):
        values = [
            arora_mobility_m2_per_v_s(model_pack, carrier, density, 300.0)
            for density in densities
        ]
        assert all(math.isfinite(value) and value > 0.0 for value in values)
        assert all(
            left > right for left, right in zip(values[:-1], values[1:], strict=True)
        )


@pytest.mark.parametrize(
    ("carrier", "density", "temperature"),
    [
        ("electron", -1.0, 300.0),
        ("electron", 1.0000001e26, 300.0),
        ("electron", 1e22, 249.9),
        ("hole", 1e22, 500.1),
        ("muon", 1e22, 300.0),
        ("electron", math.inf, 300.0),
    ],
)
def test_arora_rejects_out_of_domain_inputs(
    model_pack: dict, carrier: str, density: float, temperature: float
) -> None:
    with pytest.raises(SiliconModelContractError):
        arora_mobility_m2_per_v_s(model_pack, carrier, density, temperature)


def test_intrinsic_density_raw_and_300K_reconciliation(model_pack: dict) -> None:
    raw = misiakos_tsamakis_raw_intrinsic_density_per_m3(model_pack, 300.0)
    reconciled = intrinsic_density_per_m3(model_pack, 300.0)
    assert raw == pytest.approx(9.695570927400054e15, rel=2e-15)
    assert reconciled == 9.65e15
    assert reconciled / raw == pytest.approx(0.9952998201197961, rel=2e-15)
    assert intrinsic_density_per_m3(model_pack, 78.0) > 0.0
    assert intrinsic_density_per_m3(model_pack, 340.0) > reconciled


@pytest.mark.parametrize("temperature", [77.999, 340.001, -1.0, math.nan])
def test_intrinsic_density_rejects_extrapolation(
    model_pack: dict, temperature: float
) -> None:
    with pytest.raises(SiliconModelContractError):
        intrinsic_density_per_m3(model_pack, temperature)


def test_all_net_recombination_terms_are_zero_at_equilibrium(
    model_pack: dict,
) -> None:
    ni = intrinsic_density_per_m3(model_pack, 300.0)
    n = 1e22
    p = ni * ni / n
    evaluators = (
        srh_recombination_rate_per_m3_s,
        traditional_auger_recombination_rate_per_m3_s,
        radiative_recombination_rate_per_m3_s,
        total_bulk_recombination_rate_per_m3_s,
    )
    for evaluator in evaluators:
        assert evaluator(model_pack, n, p, 300.0) == pytest.approx(0.0, abs=1e-9)


def test_recombination_known_points_and_sign(model_pack: dict) -> None:
    ni = intrinsic_density_per_m3(model_pack, 300.0)
    n = 2.0 * ni
    p = ni
    assert srh_recombination_rate_per_m3_s(model_pack, n, p, 300.0) == pytest.approx(
        1.93e20, rel=2e-15
    )
    assert traditional_auger_recombination_rate_per_m3_s(
        model_pack, n, p, 300.0
    ) == pytest.approx(592198.570375, rel=2e-15)
    assert radiative_recombination_rate_per_m3_s(
        model_pack, n, p, 300.0
    ) == pytest.approx(440469425000.0, rel=2e-15)
    assert total_bulk_recombination_rate_per_m3_s(model_pack, 0.5 * ni, ni, 300.0) < 0.0


@pytest.mark.parametrize(
    ("n", "p", "temperature"),
    [(-1.0, 1.0, 300.0), (1.0, -1.0, 300.0), (math.inf, 1.0, 300.0)],
)
def test_recombination_rejects_invalid_carriers(
    model_pack: dict, n: float, p: float, temperature: float
) -> None:
    with pytest.raises(SiliconModelContractError):
        total_bulk_recombination_rate_per_m3_s(model_pack, n, p, temperature)


def test_fixed_300K_coefficients_reject_temperature_extrapolation(
    model_pack: dict,
) -> None:
    ni = intrinsic_density_per_m3(model_pack, 299.0)
    with pytest.raises(SiliconModelContractError, match="outside"):
        radiative_recombination_rate_per_m3_s(model_pack, 2.0 * ni, ni, 299.0)
    with pytest.raises(SiliconModelContractError, match="outside"):
        traditional_auger_recombination_rate_per_m3_s(model_pack, 2.0 * ni, ni, 299.0)


def test_charge_transport_mapping_uses_si_builtin_seams(model_pack: dict) -> None:
    mapping = charge_transport_region_mapping(model_pack, 1e22, 300.0)
    assert mapping["mobility_m2_per_v_s"]["electron"] == pytest.approx(
        0.12182374349741636
    )
    assert mapping["recombination_auger_m6_per_s"] == {
        "electron": 2.8e-43,
        "hole": 9.9e-44,
    }
    assert mapping["recombination_radiative_m3_per_s"] == 4.73e-21
    assert all(mapping["bulk_recombination_flags"].values())
    with pytest.raises(SiliconModelContractError):
        charge_transport_region_mapping(model_pack, 1.01e24, 300.0)


@pytest.mark.integration
def test_devsim_expression_seam_matches_pure_si_evaluators(model_pack: dict) -> None:
    import devsim
    from devsim.python_packages import model_create

    mesh = "silicon_model_pack_v1_test_mesh"
    device = "silicon_model_pack_v1_test_device"
    region = "silicon"
    if device in devsim.get_device_list():
        devsim.delete_device(device=device)
    if mesh in devsim.get_mesh_list():
        devsim.delete_mesh(mesh=mesh)
    devsim.create_1d_mesh(mesh=mesh)
    devsim.add_1d_mesh_line(mesh=mesh, pos=0.0, ps=1e-5, tag="left")
    devsim.add_1d_mesh_line(mesh=mesh, pos=1e-4, ps=1e-5, tag="right")
    devsim.add_1d_contact(mesh=mesh, name="left", tag="left", material="metal")
    devsim.add_1d_contact(mesh=mesh, name="right", tag="right", material="metal")
    devsim.add_1d_region(
        mesh=mesh, material="Si", region=region, tag1="left", tag2="right"
    )
    devsim.finalize_mesh(mesh=mesh)
    devsim.create_device(mesh=mesh, device=device)

    ni_per_cm3 = 9.65e9
    model_create.CreateNodeModel(device, region, "Acceptors", "4e15")
    model_create.CreateNodeModel(device, region, "Donors", "6e15")
    model_create.CreateNodeModel(device, region, "Electrons", f"{2 * ni_per_cm3}")
    model_create.CreateNodeModel(device, region, "Holes", f"{ni_per_cm3}")
    devsim.set_parameter(
        device=device, region=region, name="ElectronCharge", value=1.602176634e-19
    )
    names = install_devsim_model_pack_models(
        devsim,
        model_create,
        device,
        region,
        model_pack,
        300.0,
        replace_continuity_generation=True,
    )

    electron_mobility = devsim.get_edge_model_values(
        device=device, region=region, name=names["electron_edge_mobility"]
    )
    expected_mobility_native = (
        arora_mobility_m2_per_v_s(model_pack, "electron", 1e22, 300.0) * 1e4
    )
    assert electron_mobility
    assert all(
        value == pytest.approx(expected_mobility_native, rel=2e-14)
        for value in electron_mobility
    )

    for key, evaluator in (
        ("srh_rate", srh_recombination_rate_per_m3_s),
        ("traditional_auger_rate", traditional_auger_recombination_rate_per_m3_s),
        ("radiative_rate", radiative_recombination_rate_per_m3_s),
        ("total_bulk_rate", total_bulk_recombination_rate_per_m3_s),
    ):
        values = devsim.get_node_model_values(
            device=device, region=region, name=names[key]
        )
        expected_native = evaluator(model_pack, 2.0 * 9.65e15, 9.65e15, 300.0) * 1e-6
        assert values
        assert all(
            value == pytest.approx(expected_native, rel=2e-12, abs=1e-20)
            for value in values
        )


def test_coefficient_unit_sign_and_provenance_mutations_fail(
    model_pack: dict,
) -> None:
    arora_mutation = copy.deepcopy(model_pack)
    arora_mutation["mobility"]["electron"][
        "mobility_minimum_reference_cm2_per_v_s"
    ] *= 1e4
    with pytest.raises(SiliconModelContractError, match="Arora coefficients"):
        validate_silicon_model_pack(arora_mutation)

    unit_mutation = copy.deepcopy(model_pack)
    unit_mutation["mobility"]["temperature_k"]["unit"] = "degC"
    with pytest.raises(ValidationError):
        validate_silicon_model_pack(unit_mutation)

    sign_mutation = copy.deepcopy(model_pack)
    sign_mutation["recombination"]["radiative"]["coefficient_m3_per_s"] *= -1
    with pytest.raises(ValidationError):
        validate_silicon_model_pack(sign_mutation)

    source_mutation = copy.deepcopy(model_pack)
    source_mutation["provenance"]["trupke-2003"]["doi"] = "10.0000/mutated"
    with pytest.raises(SiliconModelContractError, match="DOI"):
        validate_silicon_model_pack(source_mutation)
