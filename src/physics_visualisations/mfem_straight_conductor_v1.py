"""No-solve contract and oracle for straight-conductor compatible observables.

The v1 producer is deliberately unavailable. This module validates the frozen
successor contract, checks the read-only C++ observation seam, evaluates the
finite-radius analytic oracle, and can validate one future native observation
record without granting release acceptance.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from itertools import pairwise
from pathlib import Path
from typing import Any

import mpmath
from jsonschema import Draft202012Validator
from jsonschema.exceptions import ValidationError

from .io import load_json, sha256_json

ROOT = Path(__file__).resolve().parents[2]
CONTRACT_PATH = ROOT / "benchmarks" / "mfem-straight-conductor-v1.json"
CONTRACT_SCHEMA_PATH = ROOT / "schemas" / "mfem-straight-conductor-v1.schema.json"
NATIVE_SCHEMA_PATH = ROOT / "schemas" / "mfem-straight-conductor-v1-native.schema.json"
REPORT_SCHEMA_PATH = (
    ROOT / "schemas" / "mfem-straight-conductor-v1-observation-report.schema.json"
)
V0_BENCHMARK_PATH = ROOT / "benchmarks" / "mfem-straight-conductor-v0.json"
V0_ADAPTER_PATH = ROOT / "magnetics" / "straight_conductor_adapter.cpp"

CURRENT_IDS = [
    "current-inner-profile",
    "current-source-free-gap",
    "current-return-profile",
    "current-outside-return",
]
B_FLUX_IDS = [
    "b-flux-inner-profile",
    "b-flux-source-free-gap",
    "b-flux-return-profile",
    "b-flux-outside-return",
]
SURFACE_IDS = [*CURRENT_IDS, *B_FLUX_IDS]
OLD_ACCEPTANCE_KEYS = {
    "ampere_loops",
    "ampere_points",
    "field_current_quadrature_points_per_axis",
    "observed_current_a",
    "observed_current_2x_quadrature_a",
    "raw_inner_current_a",
    "clean_inner_current_a",
}


class StraightConductorV1ContractError(ValueError):
    """The compatible-observable contract or a future record is inadmissible."""


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _schema_validate(value: dict[str, Any], path: Path, label: str) -> None:
    try:
        Draft202012Validator(load_json(path)).validate(value)
    except ValidationError as error:
        location = "/".join(str(part) for part in error.absolute_path)
        raise StraightConductorV1ContractError(
            f"{label} schema violation at {location or '<root>'}: {error.message}"
        ) from error


def _walk_keys(value: Any) -> set[str]:
    if isinstance(value, dict):
        return set(value) | {
            key for child in value.values() for key in _walk_keys(child)
        }
    if isinstance(value, list):
        return {key for child in value for key in _walk_keys(child)}
    return set()


def _unique_configurations(contract: dict[str, Any]) -> dict[str, dict[str, Any]]:
    configurations: dict[str, dict[str, Any]] = {}
    for study in ("mesh", "air_mesh", "air_domain"):
        for configuration in contract["studies"][study]:
            identifier = configuration["id"]
            previous = configurations.get(identifier)
            if previous is not None and previous != configuration:
                raise StraightConductorV1ContractError(
                    f"shared configuration {identifier} changed between studies"
                )
            configurations[identifier] = configuration
    return configurations


def load_contract(path: Path = CONTRACT_PATH) -> dict[str, Any]:
    """Load and semantically freeze the hash-distinct v1 contract."""
    contract = load_json(path)
    _schema_validate(contract, CONTRACT_SCHEMA_PATH, "straight-conductor v1")
    inherited = contract["inherited_v0"]
    if inherited["benchmark_sha256"] != _sha256_file(V0_BENCHMARK_PATH):
        raise StraightConductorV1ContractError("inherited v0 benchmark hash changed")
    if inherited["adapter_sha256"] != _sha256_file(V0_ADAPTER_PATH):
        raise StraightConductorV1ContractError("inherited v0 adapter hash changed")
    observer = contract["dependency"]["observer"]
    observer_path = ROOT / observer["source"]
    if not observer_path.is_file():
        raise StraightConductorV1ContractError("v1 observer source is missing")
    if observer["source_sha256"] != _sha256_file(observer_path):
        raise StraightConductorV1ContractError("v1 observer source hash changed")
    if observer["byte_length"] != observer_path.stat().st_size:
        raise StraightConductorV1ContractError("v1 observer byte length changed")

    if OLD_ACCEPTANCE_KEYS & _walk_keys(contract):
        raise StraightConductorV1ContractError(
            "v1 contract contains a v0 point/line acceptance field"
        )
    current_disks = contract["observations"]["current_disks"]
    if [item["id"] for item in current_disks] != CURRENT_IDS:
        raise StraightConductorV1ContractError("current-disk identity/order changed")
    if [item["radius_m"] for item in current_disks] != [0.075, 0.15, 0.25, 0.35]:
        raise StraightConductorV1ContractError("current-disk radii changed")
    if [item["z_m"] for item in current_disks] != [-0.12, -0.04, 0.04, 0.12]:
        raise StraightConductorV1ContractError(
            "current disks must remain axially separated and non-overlapping"
        )
    patches = contract["observations"]["b_flux_patches"]
    if [item["id"] for item in patches] != B_FLUX_IDS:
        raise StraightConductorV1ContractError("B-flux patch identity/order changed")
    if [item["x_interval_m"] for item in patches] != [
        [0.04, 0.08],
        [0.12, 0.18],
        [0.22, 0.28],
        [0.32, 0.38],
    ]:
        raise StraightConductorV1ContractError("B-flux radial intervals changed")

    studies = contract["studies"]
    mesh = studies["mesh"]
    if len({item["outer_half_width_m"] for item in mesh}) != 1:
        raise StraightConductorV1ContractError("mesh study changes the air domain")
    for key in (
        "source_mesh_size_m",
        "air_mesh_size_m",
        "observation_mesh_size_m",
    ):
        if not all(a[key] > b[key] for a, b in pairwise(mesh)):
            raise StraightConductorV1ContractError(
                f"mesh study does not strictly refine {key}"
            )
    air_mesh = studies["air_mesh"]
    for key in (
        "outer_half_width_m",
        "source_mesh_size_m",
        "observation_mesh_size_m",
    ):
        if len({item[key] for item in air_mesh}) != 1:
            raise StraightConductorV1ContractError(f"air-mesh study changes {key}")
    if not all(
        a["air_mesh_size_m"] > b["air_mesh_size_m"] for a, b in pairwise(air_mesh)
    ):
        raise StraightConductorV1ContractError(
            "air-mesh study does not strictly refine the air"
        )
    air_domain = studies["air_domain"]
    for key in (
        "source_mesh_size_m",
        "air_mesh_size_m",
        "observation_mesh_size_m",
    ):
        if len({item[key] for item in air_domain}) != 1:
            raise StraightConductorV1ContractError(f"air-domain study changes {key}")
    if not all(
        a["outer_half_width_m"] < b["outer_half_width_m"]
        for a, b in pairwise(air_domain)
    ):
        raise StraightConductorV1ContractError(
            "air-domain study does not strictly enlarge the air"
        )
    if mesh[-1] != air_mesh[-1] or mesh[-1] != air_domain[-1]:
        raise StraightConductorV1ContractError(
            "mesh-fine shared convergence anchor changed"
        )
    if len(_unique_configurations(contract)) != 7:
        raise StraightConductorV1ContractError(
            "v1 must contain exactly seven unique future solves"
        )
    return contract


def analytic_enclosed_current_a(contract: dict[str, Any], radius_m: float) -> float:
    """Finite-radius cumulative current, including the coaxial return."""
    if radius_m < 0:
        raise ValueError("radius must be nonnegative")
    source = contract["source"]
    a = source["inner_conductor_radius_m"]
    b = source["return_inner_radius_m"]
    c = source["return_outer_radius_m"]
    current = source["current_a"]
    if radius_m < a:
        u = (radius_m / a) ** 2
        return current * (1 - (1 - u) ** 3)
    if radius_m <= b:
        return current
    if radius_m < c:
        u = (radius_m**2 - b**2) / (c**2 - b**2)
        return current * (1 - 3 * u**2 + 2 * u**3)
    return 0.0


def _mp_enclosed_current(contract: dict[str, Any], radius: mpmath.mpf) -> mpmath.mpf:
    source = contract["source"]
    a = mpmath.mpf(source["inner_conductor_radius_m"])
    b = mpmath.mpf(source["return_inner_radius_m"])
    c = mpmath.mpf(source["return_outer_radius_m"])
    current = mpmath.mpf(source["current_a"])
    if radius < a:
        u = (radius / a) ** 2
        return current * (1 - (1 - u) ** 3)
    if radius <= b:
        return current
    if radius < c:
        u = (radius**2 - b**2) / (c**2 - b**2)
        return current * (1 - 3 * u**2 + 2 * u**3)
    return mpmath.mpf("0")


def _mp_b_magnitude(contract: dict[str, Any], radius: mpmath.mpf) -> mpmath.mpf:
    if radius == 0:
        return mpmath.mpf("0")
    mu0 = mpmath.mpf(contract["physics"]["permeability_h_per_m"])
    return mu0 * _mp_enclosed_current(contract, radius) / (2 * mpmath.pi * radius)


def _integration_breaks(contract: dict[str, Any], start: float, end: float) -> list:
    radii = [
        contract["source"]["inner_conductor_radius_m"],
        contract["source"]["return_inner_radius_m"],
        contract["source"]["return_outer_radius_m"],
    ]
    return [
        mpmath.mpf(start),
        *[mpmath.mpf(r) for r in radii if start < r < end],
        mpmath.mpf(end),
    ]


def analytic_b_flux_wb(
    contract: dict[str, Any], x_interval_m: list[float], height_m: float
) -> float:
    """High-precision finite-radius B flux through a +y meridional patch."""
    start, end = x_interval_m
    if not 0 <= start < end or height_m <= 0:
        raise ValueError("B-flux patch bounds must be positive and ordered")
    digits = contract["dependency"]["oracle"]["decimal_digits"]
    with mpmath.workdps(digits):
        integral = mpmath.quad(
            lambda radius: _mp_b_magnitude(contract, radius),
            _integration_breaks(contract, start, end),
        )
        return float(mpmath.mpf(height_m) * integral)


def analytic_b_l2_norm_t_sqrt_m3(
    contract: dict[str, Any], radial_interval_m: tuple[float, float]
) -> float:
    """High-precision finite-radius B L2 norm over a periodic cylindrical band."""
    start, end = radial_interval_m
    if not 0 <= start < end:
        raise ValueError("B-volume radial bounds must be ordered")
    digits = contract["dependency"]["oracle"]["decimal_digits"]
    length = mpmath.mpf(contract["geometry"]["periodic_length_m"])
    with mpmath.workdps(digits):
        integral = mpmath.quad(
            lambda radius: _mp_b_magnitude(contract, radius) ** 2 * radius,
            _integration_breaks(contract, start, end),
        )
        return float(mpmath.sqrt(length * 2 * mpmath.pi * integral))


def preflight(path: Path = CONTRACT_PATH) -> dict[str, Any]:
    """Check only frozen source/schema/oracle semantics; never inspect Docker."""
    contract = load_contract(path)
    observer = ROOT / contract["dependency"]["observer"]["source"]
    source = observer.read_text(encoding="utf-8")
    required_tokens = (
        "VectorFEMassIntegrator",
        "DiscreteLinearOperator",
        "CurlInterpolator",
        "GetFaceElements",
        "VolumeNorms",
        "constexpr real_t inner_radius = 0.1;",
        "constexpr real_t return_inner_radius = 0.2;",
        "constexpr real_t return_outer_radius = 0.3;",
        "constexpr real_t periodic_length = 0.4;",
        "constexpr real_t shell_min = 0.12;",
        "constexpr real_t shell_max = 0.18;",
        '"point_sampling\\":false',
        '"line_sampling\\":false',
    )
    if any(token not in source for token in required_tokens):
        raise StraightConductorV1ContractError(
            "v1 observer is missing a compatible-observable seam"
        )
    if any(f'"{identifier}"' not in source for identifier in SURFACE_IDS):
        raise StraightConductorV1ContractError(
            "v1 observer is missing a frozen conformal surface"
        )
    forbidden_tokens = (
        "FindPoints",
        "FieldCrossSectionCurrent",
        "AmpereCurrent",
        "TeslaSolver",
        ".Solve(",
        "Mesh::Make",
    )
    if any(token in source for token in forbidden_tokens):
        raise StraightConductorV1ContractError(
            "v1 observer contains a solve, mesh, or point/line sampling seam"
        )
    gap_patch = contract["observations"]["b_flux_patches"][1]
    gap_flux = analytic_b_flux_wb(
        contract,
        gap_patch["x_interval_m"],
        gap_patch["z_interval_m"][1] - gap_patch["z_interval_m"][0],
    )
    mu0 = contract["physics"]["permeability_h_per_m"]
    expected_gap_flux = (
        0.1
        * mu0
        * contract["source"]["current_a"]
        / (2 * math.pi)
        * math.log(0.18 / 0.12)
    )
    if not math.isclose(gap_flux, expected_gap_flux, rel_tol=1e-14, abs_tol=0):
        raise StraightConductorV1ContractError(
            "finite-radius B-flux oracle failed the source-free closed form"
        )
    return {
        "status": "mesh-api-preflight-only-observer-successor-required",
        "benchmark_id": contract["id"],
        "benchmark_sha256": sha256_json(contract),
        "observer_source_sha256": _sha256_file(observer),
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


def _gate(
    identifier: str, observed: float, threshold: float, unit: str = "relative"
) -> dict[str, Any]:
    finite = math.isfinite(observed)
    return {
        "id": identifier,
        "observed": observed if finite and observed >= 0 else 1e308,
        "threshold": threshold,
        "comparison": "<=",
        "unit": unit,
        "passed": finite and 0 <= observed <= threshold,
    }


def validate_native(
    native: dict[str, Any],
    *,
    configuration_id: str,
    primary_linear_relative_residual: float,
) -> dict[str, Any]:
    """Recompute one future configuration's compatible-observable gates."""
    contract = load_contract()
    _schema_validate(native, NATIVE_SCHEMA_PATH, "straight-conductor v1 native")
    if OLD_ACCEPTANCE_KEYS & _walk_keys(native):
        raise StraightConductorV1ContractError(
            "native record contains an obsolete v0 point/line observable"
        )
    configurations = _unique_configurations(contract)
    if configuration_id not in configurations:
        raise StraightConductorV1ContractError("unknown v1 configuration")
    surfaces = native["mesh"]["conformal_surfaces"]
    if [surface["id"] for surface in surfaces] != SURFACE_IDS:
        raise StraightConductorV1ContractError(
            "conformal surface identity/order changed"
        )
    expected_owner_attributes = ([2], [1, 2], [1, 2, 3], [1, 2, 3], [2], [1], [3], [1])
    for surface, expected in zip(surfaces, expected_owner_attributes, strict=True):
        if surface["face_count"] != surface["unique_face_count"]:
            raise StraightConductorV1ContractError(
                "a conformal observation face was counted more than once"
            )
        if surface["owner_attributes"] != expected:
            raise StraightConductorV1ContractError(
                f"surface {surface['id']} has the wrong radial-region owners"
            )

    acceptance = contract["acceptance"]
    gates = [
        _gate(
            f"{configuration_id}:primary-linear-residual",
            primary_linear_relative_residual,
            acceptance["linear_relative_residual"],
        ),
        _gate(
            f"{configuration_id}:H-recovery-residual",
            native["h_recovery"]["relative_residual"],
            acceptance["h_recovery_relative_residual"],
        ),
        _gate(
            f"{configuration_id}:H-recovery-converged",
            0.0 if native["h_recovery"]["reported_converged"] else 1.0,
            0.0,
            "boolean-failure-count",
        ),
        _gate(
            f"{configuration_id}:H-recovery-not-exhausted",
            1.0 if native["h_recovery"]["exhausted"] else 0.0,
            0.0,
            "boolean-failure-count",
        ),
        _gate(
            f"{configuration_id}:div-B",
            native["div_b_relative_l2"],
            acceptance["div_b_relative_l2"],
        ),
    ]

    surface_by_id = {surface["id"]: surface for surface in surfaces}
    current_results = []
    for specification, observed in zip(
        contract["observations"]["current_disks"],
        native["current_disks"],
        strict=True,
    ):
        if observed["id"] != specification["id"]:
            raise StraightConductorV1ContractError("current-flux identity changed")
        expected = analytic_enclosed_current_a(contract, specification["radius_m"])
        current_scale = contract["source"]["current_a"]
        error = abs(observed["flux_a"] - expected) / current_scale
        repeat = abs(observed["repeat_flux_a"] - observed["flux_a"]) / current_scale
        surface = surface_by_id[specification["id"]]
        cad_area = math.pi * specification["radius_m"] ** 2
        area_error = abs(surface["area_m2"] - cad_area) / cad_area
        current_results.append(
            {
                "id": specification["id"],
                "field": "discrete-curl-H",
                "association": "internal-face-flux",
                "basis": "Raviart-Thomas H(div)",
                "unit": "A",
                "expected_a": expected,
                "observed_a": observed["flux_a"],
                "repeat_a": observed["repeat_flux_a"],
                "normalized_error": error,
                "quadrature_relative_change": repeat,
                "area_m2": surface["area_m2"],
                "cad_area_m2": cad_area,
                "area_relative_error": area_error,
                "rescaled": False,
            }
        )
        gates.extend(
            [
                _gate(
                    f"{configuration_id}:{specification['id']}:current-flux",
                    error,
                    acceptance["current_flux_relative_error"],
                ),
                _gate(
                    f"{configuration_id}:{specification['id']}:current-flux-repeat",
                    repeat,
                    acceptance["current_flux_quadrature_relative_change"],
                ),
                _gate(
                    f"{configuration_id}:{specification['id']}:area",
                    area_error,
                    acceptance["current_disk_area_relative_error"],
                ),
            ]
        )

    b_flux_results = []
    characteristic_flux = (
        contract["physics"]["permeability_h_per_m"]
        * contract["source"]["current_a"]
        * 0.1
        / (2 * math.pi)
    )
    for specification, observed in zip(
        contract["observations"]["b_flux_patches"],
        native["b_flux_patches"],
        strict=True,
    ):
        if observed["id"] != specification["id"]:
            raise StraightConductorV1ContractError("B-flux identity changed")
        height = specification["z_interval_m"][1] - specification["z_interval_m"][0]
        oracle = analytic_b_flux_wb(contract, specification["x_interval_m"], height)
        denominator = abs(oracle) if oracle != 0 else characteristic_flux
        error = abs(observed["flux_wb"] - oracle) / denominator
        repeat = abs(observed["repeat_flux_wb"] - observed["flux_wb"]) / denominator
        surface = surface_by_id[specification["id"]]
        cad_area = (
            specification["x_interval_m"][1] - specification["x_interval_m"][0]
        ) * height
        area_error = abs(surface["area_m2"] - cad_area) / cad_area
        b_flux_results.append(
            {
                "id": specification["id"],
                "field": "magnetic-flux-density",
                "association": "internal-face-flux",
                "basis": "Raviart-Thomas H(div)",
                "unit": "Wb",
                "oracle_wb": oracle,
                "observed_wb": observed["flux_wb"],
                "repeat_wb": observed["repeat_flux_wb"],
                "error_denominator_wb": denominator,
                "normalized_error": error,
                "quadrature_relative_change": repeat,
                "area_m2": surface["area_m2"],
                "cad_area_m2": cad_area,
                "area_relative_error": area_error,
                "rescaled": False,
            }
        )
        gates.extend(
            [
                _gate(
                    f"{configuration_id}:{specification['id']}:B-flux",
                    error,
                    acceptance["b_flux_relative_error"],
                ),
                _gate(
                    f"{configuration_id}:{specification['id']}:B-flux-repeat",
                    repeat,
                    acceptance["b_flux_quadrature_relative_change"],
                ),
                _gate(
                    f"{configuration_id}:{specification['id']}:area",
                    area_error,
                    acceptance["b_patch_area_relative_error"],
                ),
            ]
        )

    for surface in surfaces:
        gates.append(
            _gate(
                f"{configuration_id}:{surface['id']}:orientation",
                1.0 - surface["orientation_dot_min"],
                acceptance["surface_orientation_defect"],
            )
        )

    volume_results: dict[str, Any] = {}
    for key, interval, threshold_key in (
        (
            "full",
            (0.0, contract["source"]["return_outer_radius_m"]),
            "b_full_volume_relative_l2_error",
        ),
        ("shell", (0.12, 0.18), "b_gap_shell_relative_l2_error"),
    ):
        native_norms = native["b_volume"][key]
        oracle_norm = analytic_b_l2_norm_t_sqrt_m3(contract, interval)
        reference_error = (
            abs(native_norms["reference_l2_t_sqrt_m3"] - oracle_norm) / oracle_norm
        )
        relative_error = native_norms["error_l2_t_sqrt_m3"] / oracle_norm
        volume_results[key] = {
            **native_norms,
            "oracle_reference_l2_t_sqrt_m3": oracle_norm,
            "reference_quadrature_relative_error": reference_error,
            "relative_l2_error": relative_error,
        }
        gates.extend(
            [
                _gate(
                    f"{configuration_id}:B-{key}-reference-quadrature",
                    reference_error,
                    acceptance["analytic_reference_quadrature_relative_error"],
                ),
                _gate(
                    f"{configuration_id}:B-{key}-analytic-L2",
                    relative_error,
                    acceptance[threshold_key],
                ),
            ]
        )

    report = {
        "$schema": (
            "../../schemas/mfem-straight-conductor-v1-observation-report.schema.json"
        ),
        "schema_version": "mfem-straight-conductor-v1-observation-report/v0",
        "benchmark": {"id": contract["id"], "sha256": sha256_json(contract)},
        "configuration": configurations[configuration_id],
        "status": (
            "compatible-observables-pass-proceed-to-convergence"
            if all(gate["passed"] for gate in gates)
            else "rejected"
        ),
        "claim_level": "configuration-characterization-only",
        "h_recovery": native["h_recovery"],
        "current_disks": current_results,
        "b_flux_patches": b_flux_results,
        "b_volume": volume_results,
        "gates": gates,
        "operations": {
            "point_sampling": False,
            "line_sampling": False,
            "rescaling": False,
            "release_acceptance": False,
        },
    }
    _schema_validate(report, REPORT_SCHEMA_PATH, "straight-conductor v1 report")
    return report


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    preflight_parser = subparsers.add_parser("preflight")
    preflight_parser.add_argument("--benchmark", type=Path, required=True)
    return parser


def main(argv: list[str] | None = None) -> int:
    arguments = _parser().parse_args(argv)
    result = preflight(arguments.benchmark)
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
