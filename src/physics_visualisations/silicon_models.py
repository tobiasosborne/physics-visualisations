"""Pure silicon material evaluators and opt-in external-solver mappings.

This module contains no PDE discretisation or nonlinear algebra.  It evaluates the
versioned SI material-model contract and maps those values to supported DEVSIM and
ChargeTransport inputs.  The accepted numerical benchmark does not import this module.
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator

from .io import load_json, sha256_json

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_MODEL_PACK_PATH = ROOT / "model-packs" / "silicon-moderate-doping-v1.json"
SCHEMA_PATH = ROOT / "schemas" / "silicon-model-pack.schema.json"

PER_CM3_PER_PER_M3 = 1e-6
CM2_PER_M2 = 1e4
CM3_PER_M3 = 1e6
CM6_PER_M6 = 1e12

_FROZEN_ARORA = {
    "electron": (88.0, -0.57, 7.4e8, -2.33, 1.26e17, 2.4, 0.88, -0.146),
    "hole": (54.3, -0.57, 1.36e8, -2.23, 2.35e17, 2.4, 0.88, -0.146),
}
_FROZEN_SOURCE_DOIS = {
    "arora-1982": "10.1109/T-ED.1982.20698",
    "misiakos-tsamakis-1993": "10.1063/1.354551",
    "altermatt-2003": "10.1063/1.1529297",
    "shockley-read-1952": "10.1103/PhysRev.87.835",
    "hall-1952": "10.1103/PhysRev.87.387",
    "dziewior-schmid-1977": "10.1063/1.89694",
    "richter-2012": "10.1103/PhysRevB.86.165202",
    "trupke-2003": "10.1063/1.1610231",
}


class SiliconModelContractError(ValueError):
    """The frozen model pack or an evaluator input violates its contract."""


def load_silicon_model_pack(
    path: Path = DEFAULT_MODEL_PACK_PATH,
) -> tuple[dict[str, Any], str]:
    """Load, schema-check, and independently freeze-check a model pack."""
    model_pack = load_json(path)
    validate_silicon_model_pack(model_pack)
    return model_pack, sha256_json(model_pack)


def validate_silicon_model_pack(model_pack: dict[str, Any]) -> None:
    """Validate schema, source identity, coefficients, and nested envelopes."""
    Draft202012Validator(load_json(SCHEMA_PATH)).validate(model_pack)
    _validate_semantics(model_pack)


def _validate_semantics(model_pack: dict[str, Any]) -> None:
    mobility = model_pack["mobility"]
    for carrier, expected in _FROZEN_ARORA.items():
        values = mobility[carrier]
        observed = (
            values["mobility_minimum_reference_cm2_per_v_s"],
            values["mobility_minimum_temperature_power"],
            values["mobility_difference_prefactor_cm2_k_power_per_v_s"],
            values["mobility_difference_temperature_power"],
            values["reference_dopant_density_per_cm3"],
            values["reference_dopant_temperature_power"],
            values["transition_exponent_reference"],
            values["transition_exponent_temperature_power"],
        )
        if observed != expected:
            raise SiliconModelContractError(
                f"{carrier} Arora coefficients differ from the frozen v1 values"
            )

    for section in (
        mobility["temperature_k"],
        mobility["total_ionized_dopant_density_per_m3"],
        model_pack["intrinsic_carrier_density"]["measured_temperature_k"],
        model_pack["validity_envelope"]["combined_temperature_k"],
        model_pack["validity_envelope"]["moderate_total_ionized_dopant_density_per_m3"],
    ):
        if section["minimum"] > section["maximum"]:
            raise SiliconModelContractError("validity range minimum exceeds maximum")

    combined_temperature = model_pack["validity_envelope"]["combined_temperature_k"]
    intrinsic_temperature = model_pack["intrinsic_carrier_density"][
        "measured_temperature_k"
    ]
    for endpoint in ("minimum", "maximum"):
        value = combined_temperature[endpoint]
        if not (
            mobility["temperature_k"]["minimum"]
            <= value
            <= mobility["temperature_k"]["maximum"]
            and intrinsic_temperature["minimum"]
            <= value
            <= intrinsic_temperature["maximum"]
        ):
            raise SiliconModelContractError(
                "combined temperature lies outside a constituent model envelope"
            )

    moderate_doping = model_pack["validity_envelope"][
        "moderate_total_ionized_dopant_density_per_m3"
    ]
    if (
        moderate_doping["maximum"]
        > mobility["total_ionized_dopant_density_per_m3"]["maximum"]
    ):
        raise SiliconModelContractError(
            "combined doping lies outside the Arora empirical envelope"
        )

    observed_dois = {
        source_id: source["doi"]
        for source_id, source in model_pack["provenance"].items()
    }
    if observed_dois != _FROZEN_SOURCE_DOIS:
        raise SiliconModelContractError("v1 source DOI set was mutated")


def _finite(value: float, name: str) -> float:
    number = float(value)
    if not math.isfinite(number):
        raise SiliconModelContractError(f"{name} must be finite")
    return number


def _nonnegative(value: float, name: str) -> float:
    number = _finite(value, name)
    if number < 0.0:
        raise SiliconModelContractError(f"{name} must be nonnegative")
    return number


def _positive(value: float, name: str) -> float:
    number = _finite(value, name)
    if number <= 0.0:
        raise SiliconModelContractError(f"{name} must be positive")
    return number


def _require_in_range(value: float, limits: dict[str, Any], name: str) -> float:
    number = _finite(value, name)
    if not limits["minimum"] <= number <= limits["maximum"]:
        raise SiliconModelContractError(
            f"{name}={number:.17g} lies outside "
            f"[{limits['minimum']:.17g}, {limits['maximum']:.17g}] {limits['unit']}"
        )
    return number


def arora_mobility_m2_per_v_s(
    model_pack: dict[str, Any],
    carrier: str,
    total_ionized_dopant_density_per_m3: float,
    temperature_k: float,
) -> float:
    """Evaluate Arora's empirical low-field mobility inside its source envelope."""
    if carrier not in ("electron", "hole"):
        raise SiliconModelContractError("carrier must be 'electron' or 'hole'")
    mobility = model_pack["mobility"]
    temperature = _require_in_range(
        temperature_k, mobility["temperature_k"], "temperature_k"
    )
    density_per_m3 = _require_in_range(
        total_ionized_dopant_density_per_m3,
        mobility["total_ionized_dopant_density_per_m3"],
        "total_ionized_dopant_density_per_m3",
    )
    density_per_cm3 = density_per_m3 * PER_CM3_PER_PER_M3
    parameters = mobility[carrier]
    temperature_ratio = temperature / 300.0
    mobility_minimum = (
        parameters["mobility_minimum_reference_cm2_per_v_s"]
        * temperature_ratio ** parameters["mobility_minimum_temperature_power"]
    )
    mobility_difference = (
        parameters["mobility_difference_prefactor_cm2_k_power_per_v_s"]
        * temperature ** parameters["mobility_difference_temperature_power"]
    )
    reference_density = (
        parameters["reference_dopant_density_per_cm3"]
        * temperature_ratio ** parameters["reference_dopant_temperature_power"]
    )
    transition_exponent = (
        parameters["transition_exponent_reference"]
        * temperature_ratio ** parameters["transition_exponent_temperature_power"]
    )
    mobility_per_cm2 = mobility_minimum + mobility_difference / (
        1.0 + (density_per_cm3 / reference_density) ** transition_exponent
    )
    result = mobility_per_cm2 / CM2_PER_M2
    if not math.isfinite(result) or result <= 0.0:
        raise SiliconModelContractError(
            "Arora mobility evaluation was not positive finite"
        )
    return result


def misiakos_tsamakis_raw_intrinsic_density_per_m3(
    model_pack: dict[str, Any], temperature_k: float
) -> float:
    """Evaluate the unnormalised 1993 fit only on its measured 78--340 K range."""
    model = model_pack["intrinsic_carrier_density"]
    temperature = _require_in_range(
        temperature_k, model["measured_temperature_k"], "temperature_k"
    )
    raw_per_cm3 = (
        model["prefactor_per_cm3"]
        * (temperature / model["reference_temperature_k"]) ** model["temperature_power"]
        * math.exp(-model["activation_temperature_k"] / temperature)
    )
    result = raw_per_cm3 * CM3_PER_M3
    if not math.isfinite(result) or result <= 0.0:
        raise SiliconModelContractError(
            "intrinsic-density evaluation was not positive finite"
        )
    return result


def intrinsic_density_per_m3(model_pack: dict[str, Any], temperature_k: float) -> float:
    """Evaluate the measured shape, normalised to Altermatt's 300 K value."""
    model = model_pack["intrinsic_carrier_density"]
    normalization = model["normalization"]
    raw = misiakos_tsamakis_raw_intrinsic_density_per_m3(model_pack, temperature_k)
    raw_at_reference = misiakos_tsamakis_raw_intrinsic_density_per_m3(
        model_pack, normalization["temperature_k"]
    )
    target_per_m3 = normalization["target_per_cm3"] * CM3_PER_M3
    return raw * target_per_m3 / raw_at_reference


def srh_trap_densities_per_m3(
    model_pack: dict[str, Any], temperature_k: float
) -> tuple[float, float]:
    """Return ``(n1, p1)`` for the explicit trap-energy input."""
    temperature = _positive(temperature_k, "temperature_k")
    ni = intrinsic_density_per_m3(model_pack, temperature)
    srh = model_pack["recombination"]["srh"]
    energy_offset = _finite(
        srh["trap_energy_relative_to_intrinsic_j"],
        "trap_energy_relative_to_intrinsic_j",
    )
    # Exact CODATA is an evaluator constant, not a benchmark replacement.
    boltzmann_constant_j_per_k = 1.380649e-23
    exponent = energy_offset / (boltzmann_constant_j_per_k * temperature)
    try:
        n1 = ni * math.exp(exponent)
        p1 = ni * math.exp(-exponent)
    except OverflowError as error:
        raise SiliconModelContractError(
            "SRH trap-energy exponent overflowed"
        ) from error
    if not all(math.isfinite(value) and value > 0.0 for value in (n1, p1)):
        raise SiliconModelContractError("SRH trap densities were not positive finite")
    return n1, p1


def _excess_product(
    model_pack: dict[str, Any], n_per_m3: float, p_per_m3: float, temperature_k: float
) -> tuple[float, float, float]:
    n = _nonnegative(n_per_m3, "n_per_m3")
    p = _nonnegative(p_per_m3, "p_per_m3")
    ni = intrinsic_density_per_m3(model_pack, temperature_k)
    excess = n * p - ni * ni
    if not math.isfinite(excess):
        raise SiliconModelContractError("carrier product was not finite")
    return n, p, excess


def srh_recombination_rate_per_m3_s(
    model_pack: dict[str, Any], n_per_m3: float, p_per_m3: float, temperature_k: float
) -> float:
    """Net SRH rate; positive means recombination and negative means generation."""
    n, p, excess = _excess_product(model_pack, n_per_m3, p_per_m3, temperature_k)
    srh = model_pack["recombination"]["srh"]
    tau_n = _positive(srh["electron_lifetime_s"], "electron_lifetime_s")
    tau_p = _positive(srh["hole_lifetime_s"], "hole_lifetime_s")
    n1, p1 = srh_trap_densities_per_m3(model_pack, temperature_k)
    denominator = tau_p * (n + n1) + tau_n * (p + p1)
    if not math.isfinite(denominator) or denominator <= 0.0:
        raise SiliconModelContractError("SRH denominator was not positive finite")
    result = excess / denominator
    if not math.isfinite(result):
        raise SiliconModelContractError("SRH rate was not finite")
    return result


def traditional_auger_recombination_rate_per_m3_s(
    model_pack: dict[str, Any], n_per_m3: float, p_per_m3: float, temperature_k: float
) -> float:
    """Net traditional Auger rate with Dziewior--Schmid coefficients."""
    _require_in_range(
        temperature_k,
        model_pack["validity_envelope"]["combined_temperature_k"],
        "temperature_k",
    )
    n, p, excess = _excess_product(model_pack, n_per_m3, p_per_m3, temperature_k)
    model = model_pack["recombination"]["traditional_auger"]
    coefficient_n = _positive(
        model["electron_coefficient_m6_per_s"], "electron_coefficient_m6_per_s"
    )
    coefficient_p = _positive(
        model["hole_coefficient_m6_per_s"], "hole_coefficient_m6_per_s"
    )
    result = (coefficient_n * n + coefficient_p * p) * excess
    if not math.isfinite(result):
        raise SiliconModelContractError("traditional Auger rate was not finite")
    return result


def radiative_recombination_rate_per_m3_s(
    model_pack: dict[str, Any], n_per_m3: float, p_per_m3: float, temperature_k: float
) -> float:
    """Net radiative rate using Trupke's fixed 300 K coefficient."""
    _require_in_range(
        temperature_k,
        model_pack["validity_envelope"]["combined_temperature_k"],
        "temperature_k",
    )
    _, _, excess = _excess_product(model_pack, n_per_m3, p_per_m3, temperature_k)
    coefficient = _positive(
        model_pack["recombination"]["radiative"]["coefficient_m3_per_s"],
        "coefficient_m3_per_s",
    )
    result = coefficient * excess
    if not math.isfinite(result):
        raise SiliconModelContractError("radiative rate was not finite")
    return result


def total_bulk_recombination_rate_per_m3_s(
    model_pack: dict[str, Any], n_per_m3: float, p_per_m3: float, temperature_k: float
) -> float:
    """Sum the selected v1 bulk SRH, traditional Auger, and radiative rates."""
    return (
        srh_recombination_rate_per_m3_s(model_pack, n_per_m3, p_per_m3, temperature_k)
        + traditional_auger_recombination_rate_per_m3_s(
            model_pack, n_per_m3, p_per_m3, temperature_k
        )
        + radiative_recombination_rate_per_m3_s(
            model_pack, n_per_m3, p_per_m3, temperature_k
        )
    )


def charge_transport_region_mapping(
    model_pack: dict[str, Any],
    total_ionized_dopant_density_per_m3: float,
    temperature_k: float,
) -> dict[str, Any]:
    """Map v1 values to ChargeTransport 1.8's supported region parameters."""
    _require_in_range(
        temperature_k,
        model_pack["validity_envelope"]["combined_temperature_k"],
        "temperature_k",
    )
    _require_in_range(
        total_ionized_dopant_density_per_m3,
        model_pack["validity_envelope"]["moderate_total_ionized_dopant_density_per_m3"],
        "total_ionized_dopant_density_per_m3",
    )
    srh = model_pack["recombination"]["srh"]
    auger = model_pack["recombination"]["traditional_auger"]
    n1, p1 = srh_trap_densities_per_m3(model_pack, temperature_k)
    return {
        "temperature_k": float(temperature_k),
        "mobility_m2_per_v_s": {
            "electron": arora_mobility_m2_per_v_s(
                model_pack,
                "electron",
                total_ionized_dopant_density_per_m3,
                temperature_k,
            ),
            "hole": arora_mobility_m2_per_v_s(
                model_pack,
                "hole",
                total_ionized_dopant_density_per_m3,
                temperature_k,
            ),
        },
        "recombination_srh_lifetime_s": {
            "electron": srh["electron_lifetime_s"],
            "hole": srh["hole_lifetime_s"],
        },
        "recombination_srh_trap_density_per_m3": {
            "electron_n1": n1,
            "hole_p1": p1,
        },
        "recombination_auger_m6_per_s": {
            "electron": auger["electron_coefficient_m6_per_s"],
            "hole": auger["hole_coefficient_m6_per_s"],
        },
        "recombination_radiative_m3_per_s": model_pack["recombination"]["radiative"][
            "coefficient_m3_per_s"
        ],
        "bulk_recombination_flags": {
            "bulk_recomb_SRH": True,
            "bulk_recomb_Auger": True,
            "bulk_recomb_radiative": True,
        },
        "supported_seam": (
            "ChargeTransport.Params region constants and set_bulk_recombination"
        ),
    }


def install_devsim_model_pack_models(
    devsim: Any,
    model_create: Any,
    device: str,
    region: str,
    model_pack: dict[str, Any],
    temperature_k: float,
    *,
    replace_continuity_generation: bool = False,
) -> dict[str, str]:
    """Install opt-in DEVSIM native-unit expressions on an existing Si region.

    The region must already provide ``Acceptors``, ``Donors``, ``Electrons``, and
    ``Holes`` node models plus ``ElectronCharge``.  Mobilities are arithmetic edge
    averages of the source-provenanced node values.  No accepted adapter calls this
    function implicitly.
    """
    _require_in_range(
        temperature_k,
        model_pack["validity_envelope"]["combined_temperature_k"],
        "temperature_k",
    )
    existing = set(devsim.get_node_model_list(device=device, region=region))
    required = {"Acceptors", "Donors", "Electrons", "Holes"}
    if missing := required - existing:
        raise SiliconModelContractError(
            f"DEVSIM model-pack seam is missing node models: {sorted(missing)}"
        )

    temperature_ratio = temperature_k / 300.0
    total_doping = "(Acceptors+Donors)"
    mobility_names: dict[str, str] = {}
    for carrier, native_name in (
        ("electron", "ModelPackElectronMobility"),
        ("hole", "ModelPackHoleMobility"),
    ):
        parameters = model_pack["mobility"][carrier]
        mobility_minimum = (
            parameters["mobility_minimum_reference_cm2_per_v_s"]
            * temperature_ratio ** parameters["mobility_minimum_temperature_power"]
        )
        mobility_difference = (
            parameters["mobility_difference_prefactor_cm2_k_power_per_v_s"]
            * temperature_k ** parameters["mobility_difference_temperature_power"]
        )
        reference_density = (
            parameters["reference_dopant_density_per_cm3"]
            * temperature_ratio ** parameters["reference_dopant_temperature_power"]
        )
        exponent = (
            parameters["transition_exponent_reference"]
            * temperature_ratio ** parameters["transition_exponent_temperature_power"]
        )
        expression = (
            f"{mobility_minimum:.17e}+{mobility_difference:.17e}/"
            f"(1+({total_doping}/{reference_density:.17e})^{exponent:.17e})"
        )
        model_create.CreateNodeModel(device, region, native_name, expression)
        devsim.edge_from_node_model(
            device=device, region=region, node_model=native_name
        )
        edge_name = f"{native_name}Edge"
        model_create.CreateEdgeModel(
            device,
            region,
            edge_name,
            f"0.5*({native_name}@n0+{native_name}@n1)",
        )
        mobility_names[carrier] = edge_name

    ni_per_cm3 = (
        intrinsic_density_per_m3(model_pack, temperature_k) * PER_CM3_PER_PER_M3
    )
    n1_per_m3, p1_per_m3 = srh_trap_densities_per_m3(model_pack, temperature_k)
    srh = model_pack["recombination"]["srh"]
    auger = model_pack["recombination"]["traditional_auger"]
    srh_expression = (
        f"(Electrons*Holes-{ni_per_cm3:.17e}^2)/"
        f"({srh['hole_lifetime_s']:.17e}*(Electrons+"
        f"{n1_per_m3 * PER_CM3_PER_PER_M3:.17e})+"
        f"{srh['electron_lifetime_s']:.17e}*(Holes+"
        f"{p1_per_m3 * PER_CM3_PER_PER_M3:.17e}))"
    )
    excess = f"(Electrons*Holes-{ni_per_cm3:.17e}^2)"
    auger_expression = (
        f"({auger['electron_coefficient_m6_per_s'] * CM6_PER_M6:.17e}*Electrons+"
        f"{auger['hole_coefficient_m6_per_s'] * CM6_PER_M6:.17e}*Holes)*{excess}"
    )
    radiative_native = (
        model_pack["recombination"]["radiative"]["coefficient_m3_per_s"] * CM3_PER_M3
    )
    radiative_expression = f"{radiative_native:.17e}*{excess}"
    rate_models = {
        "srh": ("ModelPackSRHRate", srh_expression),
        "traditional_auger": ("ModelPackTraditionalAugerRate", auger_expression),
        "radiative": ("ModelPackRadiativeRate", radiative_expression),
    }
    for name, expression in rate_models.values():
        model_create.CreateNodeModel(device, region, name, expression)
        for variable in ("Electrons", "Holes"):
            model_create.CreateNodeModelDerivative(
                device, region, name, expression, variable
            )
    total_name = "ModelPackTotalBulkRate"
    total_expression = "+".join(name for name, _ in rate_models.values())
    model_create.CreateNodeModel(device, region, total_name, total_expression)
    for variable in ("Electrons", "Holes"):
        model_create.CreateNodeModelDerivative(
            device, region, total_name, total_expression, variable
        )

    if replace_continuity_generation:
        generation = {
            "ElectronGeneration": f"-ElectronCharge*{total_name}",
            "HoleGeneration": f"ElectronCharge*{total_name}",
        }
        for name, expression in generation.items():
            model_create.CreateNodeModel(device, region, name, expression)
            for variable in ("Electrons", "Holes"):
                model_create.CreateNodeModelDerivative(
                    device, region, name, expression, variable
                )

    return {
        "electron_edge_mobility": mobility_names["electron"],
        "hole_edge_mobility": mobility_names["hole"],
        "srh_rate": rate_models["srh"][0],
        "traditional_auger_rate": rate_models["traditional_auger"][0],
        "radiative_rate": rate_models["radiative"][0],
        "total_bulk_rate": total_name,
    }
