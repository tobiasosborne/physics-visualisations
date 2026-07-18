"""No-solve contract and validators for the MFEM annular-loop v7 discriminator.

The module is deliberately separate from the rejected v6 producer.  Its
preflight performs only schema, hash, and semantic checks.  ``run-d0`` may
invoke the dedicated read-only MFEM postprocessor against already frozen v6
artifacts; it cannot mesh, project, rescale, or solve magnetostatics.  D1 is a
frozen contract until D0 is reviewed and the conformal Gmsh/MFEM API seam has
been built and audited.
"""

from __future__ import annotations

import argparse
import copy
import json
import math
import os
import subprocess
from collections.abc import Callable
from functools import lru_cache
from pathlib import Path, PurePosixPath
from typing import Any

import mpmath
from jsonschema import Draft202012Validator
from jsonschema.exceptions import ValidationError

from .io import load_json, sha256_bytes, sha256_json, write_json
from .magnetics_oracle import compact_analytic_bz_t

ROOT = Path(__file__).resolve().parents[2]
CONTRACT_PATH = ROOT / "benchmarks" / "mfem-annular-loop-v7-discriminator.json"
CONTRACT_SCHEMA_PATH = ROOT / "schemas" / "mfem-annular-v7-discriminator.schema.json"
D0_REPORT_SCHEMA_PATH = ROOT / "schemas" / "mfem-annular-v7-d0-report.schema.json"
D1_REPORT_SCHEMA_PATH = ROOT / "schemas" / "mfem-annular-v7-d1-report.schema.json"
NATIVE_SCHEMA_PATH = ROOT / "schemas" / "mfem-annular-v7-native.schema.json"
V6_BENCHMARK_PATH = ROOT / "benchmarks" / "mfem-annular-loop-v6.json"
ADAPTER_SOURCE_PATH = ROOT / "magnetics" / "annular_loop_v7_discriminator_adapter.cpp"

MFEM_COMMIT = "d9d6526cc1749980a2ba1da16e2c1ca1e07d82ec"
MFEM_IMAGE_ID = (
    "sha256:2255cb24d160aa61ade1e305a3ba1cba965a86c3ae044169e154c09d4130c5f5"
)
D0_IMAGE_TAG = "physics-visualisations-mfem-annular-v7-discriminator:contract-v0"
D0_IMAGE_ID = "sha256:2a903046af621bcbd41535e38119271d24869151f5f374223eaabf9f56453a82"
D0_CONTAINER_EXECUTABLE = "/opt/mfem-v4.9/bin/mfem-annular-v7-discriminator"
CONTAINER_REPOSITORY_ROOT = PurePosixPath("/repo")
CONTAINER_OUTPUT_ROOT = PurePosixPath("/output")
OLD_POINT_LINE_KEYS = {
    "probes",
    "A_t_m",
    "B_t",
    "H_a_per_m",
    "J_a_per_m2",
    "J_raw_a_per_m2",
    "axial_segment_length_m",
    "axial_segment_average_Bz_t",
}


class V7DiscriminatorError(ValueError):
    """The contract, source evidence, or a discriminator report is invalid."""


def _sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def _schema_validate(value: dict[str, Any], schema: Path, label: str) -> None:
    try:
        Draft202012Validator(load_json(schema)).validate(value)
    except ValidationError as error:
        location = "/".join(str(part) for part in error.absolute_path)
        raise V7DiscriminatorError(
            f"{label} schema violation at {location or '<root>'}: {error.message}"
        ) from error


def _resolve_reference(reference: dict[str, Any], label: str) -> Path:
    relative = Path(reference["path"])
    if relative.is_absolute() or ".." in relative.parts:
        raise V7DiscriminatorError(f"{label} path is not repository-relative")
    path = (ROOT / relative).resolve()
    try:
        path.relative_to(ROOT.resolve())
    except ValueError as error:
        raise V7DiscriminatorError(f"{label} path escapes the repository") from error
    if not path.is_file():
        raise V7DiscriminatorError(f"{label} is missing: {path}")
    if path.stat().st_size != reference["byte_length"]:
        raise V7DiscriminatorError(f"{label} byte length changed")
    if _sha256_file(path) != reference["sha256"]:
        raise V7DiscriminatorError(f"{label} SHA-256 changed")
    return path


def _walk_keys(value: Any) -> set[str]:
    if isinstance(value, dict):
        return set(value) | set().union(*(_walk_keys(item) for item in value.values()))
    if isinstance(value, list):
        return set().union(*(_walk_keys(item) for item in value))
    return set()


def load_contract(path: Path = CONTRACT_PATH) -> dict[str, Any]:
    """Load the frozen v7 contract and reopen every inherited identity."""
    contract = load_json(path)
    _schema_validate(contract, CONTRACT_SCHEMA_PATH, "v7 discriminator contract")

    inherited = contract["inherited_v6_contract"]
    v6_path = ROOT / inherited["benchmark"]
    if v6_path.resolve() != V6_BENCHMARK_PATH.resolve():
        raise V7DiscriminatorError("v7 must inherit the canonical v6 benchmark")
    v6 = load_json(v6_path)
    if sha256_json(v6) != inherited["benchmark_sha256"]:
        raise V7DiscriminatorError("inherited v6 benchmark semantic hash changed")
    if contract["acceptance"]["inherited_v6"] != v6["acceptance"]:
        raise V7DiscriminatorError("a v6 acceptance threshold was changed or omitted")
    if set(contract["acceptance"]) != {
        "inherited_v6",
        "h_recovery_relative_residual",
    }:
        raise V7DiscriminatorError("v7 may add only the H-recovery threshold")
    if contract["acceptance"]["h_recovery_relative_residual"] != 1e-10:
        raise V7DiscriminatorError("H-recovery residual threshold is not frozen")

    result = load_json(ROOT / inherited["result"])
    if result["benchmark"] != {
        "id": "mfem-annular-loop-v6",
        "sha256": inherited["benchmark_sha256"],
    }:
        raise V7DiscriminatorError("inherited v6 result benchmark identity changed")
    if result["validation"]["status"] != inherited["result_status"]:
        raise V7DiscriminatorError("inherited v6 rejection status changed")

    adapter = contract["execution"]["adapter_source"]
    if (ROOT / adapter["path"]).resolve() != ADAPTER_SOURCE_PATH.resolve():
        raise V7DiscriminatorError("v7 adapter path changed")
    _resolve_reference(adapter, "v7 adapter source")
    _resolve_reference(
        contract["execution"]["adapter_dockerfile"], "v7 adapter Dockerfile"
    )

    artifacts = contract["d0_existing_artifact_audit"]["artifacts"]
    if [item["id"] for item in artifacts] != ["fine", "air-large"]:
        raise V7DiscriminatorError("D0 artifact order/identity changed")
    for artifact in artifacts:
        for field in ("mesh", "h_grid_function", "b_grid_function", "metrics"):
            _resolve_reference(artifact[field], f"D0 {artifact['id']} {field}")
    for field in ("mesh", "h_grid_function", "b_grid_function", "metrics"):
        if artifacts[0][field]["sha256"] != artifacts[1][field]["sha256"]:
            raise V7DiscriminatorError(
                f"D0 fine/air-large {field} is not byte-identical"
            )

    expected_paths = ["axis-z-0", "axis-z-0p1", "axis-z-0p2", "ampere-xz"]
    paths = contract["d0_existing_artifact_audit"]["paths"]
    if [item["id"] for item in paths] != expected_paths:
        raise V7DiscriminatorError("D0 diagnostic paths changed")
    disks = contract["d1_conformal_flux_discriminator"]["observation_disks"]
    if [item["center_m"][2] for item in disks] != [0.0, 0.1, 0.2]:
        raise V7DiscriminatorError("D1 observation-disk centres changed")
    if len({item["id"] for item in disks}) != 3:
        raise V7DiscriminatorError("D1 observation-disk identifiers are not unique")
    if any(item["radius_m"] >= v6["source"]["inner_radius_m"] for item in disks):
        raise V7DiscriminatorError("D1 observation disk intersects the source")
    if OLD_POINT_LINE_KEYS & _walk_keys(contract["d1_conformal_flux_discriminator"]):
        raise V7DiscriminatorError("D1 contains an obsolete point/line field")

    if contract["execution"]["image_id"] != MFEM_IMAGE_ID:
        raise V7DiscriminatorError("MFEM image identity changed")
    if contract["execution"]["d0_image_tag"] != D0_IMAGE_TAG:
        raise V7DiscriminatorError("D0 adapter image tag changed")
    if contract["execution"]["d0_image_id"] != D0_IMAGE_ID:
        raise V7DiscriminatorError("D0 adapter image identity changed")
    if contract["execution"]["d0_container_executable"] != D0_CONTAINER_EXECUTABLE:
        raise V7DiscriminatorError("D0 in-container executable path changed")
    if contract["dependency"]["solver"]["commit"] != MFEM_COMMIT:
        raise V7DiscriminatorError("MFEM commit changed")
    return contract


def preflight(path: Path = CONTRACT_PATH) -> dict[str, Any]:
    """Check the contract and frozen evidence without Docker, Gmsh, or MFEM."""
    contract = load_contract(path)
    for schema in (
        CONTRACT_SCHEMA_PATH,
        D0_REPORT_SCHEMA_PATH,
        D1_REPORT_SCHEMA_PATH,
        NATIVE_SCHEMA_PATH,
    ):
        Draft202012Validator.check_schema(load_json(schema))
    return {
        "status": "ready-to-inspect-container-native-d0",
        "benchmark_id": contract["id"],
        "benchmark_sha256": sha256_json(contract),
        "inherited_v6_status": "rejected",
        "d0_status": "specified-not-executed",
        "d1_status": "specified-not-executed",
        "d2_status": "conditional-contract-only-not-executed",
        "artifact_count": 2,
        "fine_air_large_byte_identical": True,
        "solver_run": False,
        "mesh_generated": False,
        "docker_inspected": False,
    }


def validate_native(value: dict[str, Any]) -> None:
    """Validate native adapter output and reject old point/line field names."""
    _schema_validate(value, NATIVE_SCHEMA_PATH, "v7 native output")
    forbidden = OLD_POINT_LINE_KEYS & _walk_keys(value)
    if forbidden:
        raise V7DiscriminatorError(
            f"native output contains obsolete point/line fields: {sorted(forbidden)}"
        )


def validate_d0_report(value: dict[str, Any]) -> None:
    """Validate diagnostic-only D0 evidence; it has no acceptance state."""
    contract = load_contract()
    _schema_validate(value, D0_REPORT_SCHEMA_PATH, "v7 D0 report")
    if value["benchmark"] != {
        "id": contract["id"],
        "sha256": sha256_json(contract),
    }:
        raise V7DiscriminatorError("D0 report benchmark identity changed")
    if (
        value["producer"]["adapter_source_sha256"]
        != contract["execution"]["adapter_source"]["sha256"]
    ):
        raise V7DiscriminatorError("D0 report adapter source identity changed")
    expected_artifacts = [
        {
            "id": artifact["id"],
            "mesh_sha256": artifact["mesh"]["sha256"],
            "h_sha256": artifact["h_grid_function"]["sha256"],
            "b_sha256": artifact["b_grid_function"]["sha256"],
            "metrics_sha256": artifact["metrics"]["sha256"],
        }
        for artifact in contract["d0_existing_artifact_audit"]["artifacts"]
    ]
    if value["artifacts"] != expected_artifacts:
        raise V7DiscriminatorError("D0 report artifact identity changed")
    ids = [(item["artifact_id"], item["path_id"]) for item in value["path_diagnostics"]]
    expected = [
        (artifact, path)
        for artifact in ("fine", "air-large")
        for path in ("axis-z-0", "axis-z-0p1", "axis-z-0p2", "ampere-xz")
    ]
    if ids != expected:
        raise V7DiscriminatorError("D0 report paths are incomplete or reordered")
    for diagnostic in value["path_diagnostics"]:
        samples = diagnostic["samples"]
        contract_path = next(
            path
            for path in contract["d0_existing_artifact_audit"]["paths"]
            if path["id"] == diagnostic["path_id"]
        )
        expected_sample_count = contract_path["sample_count"] * (
            4 if diagnostic["path_id"] == "ampere-xz" else 1
        )
        if len(samples) != expected_sample_count:
            raise V7DiscriminatorError("D0 path sample cardinality changed")
        if [item["sample_index"] for item in samples] != list(range(len(samples))):
            raise V7DiscriminatorError("D0 sample indices are not contiguous")
        unique = len({item["containing_element_id"] for item in samples})
        if unique != diagnostic["unique_element_count"]:
            raise V7DiscriminatorError("D0 unique-element count is not recomputed")
        offset_pairs = [
            (item["offset_m"], item["direction"])
            for item in diagnostic["offset_sensitivity"]
        ]
        expected_offsets = [
            (offset, direction)
            for offset in (1e-8, 1e-6, 1e-4)
            for direction in ("+x", "-x", "+y", "-y")
        ]
        if offset_pairs != expected_offsets:
            raise V7DiscriminatorError("D0 transverse-offset audit changed")
    if not all(value["identity_audit"].values()):
        raise V7DiscriminatorError("D0 fine/air-large byte identity failed")


def validate_d1_report(value: dict[str, Any]) -> None:
    """Validate D1 compatible flux evidence and independently recompute status."""
    contract = load_contract()
    _schema_validate(value, D1_REPORT_SCHEMA_PATH, "v7 D1 report")
    if value["benchmark"] != {
        "id": contract["id"],
        "sha256": sha256_json(contract),
    }:
        raise V7DiscriminatorError("D1 report benchmark identity changed")
    producer = value["producer"]
    if producer["solver_image_id"] != MFEM_IMAGE_ID:
        raise V7DiscriminatorError("D1 solver image identity changed")
    if (
        producer["adapter_source_sha256"]
        != contract["execution"]["adapter_source"]["sha256"]
    ):
        raise V7DiscriminatorError("D1 adapter source identity changed")
    if OLD_POINT_LINE_KEYS & _walk_keys(value):
        raise V7DiscriminatorError("D1 report contains an obsolete point/line field")
    surfaces = value["mesh"]["conformal_surfaces"]
    if [surface["id"] for surface in surfaces] != [
        "source-cross-section",
        "disk-axis-z-0",
        "disk-axis-z-0p1",
        "disk-axis-z-0p2",
    ]:
        raise V7DiscriminatorError("D1 conformal surface identity/order changed")
    for surface in surfaces:
        if surface["face_count"] != surface["unique_face_count"]:
            raise V7DiscriminatorError("D1 conformal face was counted more than once")
        expected_region = (
            "source-on-both-sides"
            if surface["id"] == "source-cross-section"
            else "air-on-both-sides"
        )
        if surface["adjacent_region"] != expected_region:
            raise V7DiscriminatorError("D1 conformal face has the wrong owners")
    source = value["source_section"]
    expected_source_area = 0.01
    if source["cad_area_m2"] != expected_source_area:
        raise V7DiscriminatorError("D1 source-section CAD area changed")
    expected_source_area_error = (
        abs(source["area_m2"] - source["cad_area_m2"]) / source["cad_area_m2"]
    )
    if not math.isclose(
        source["area_relative_error"],
        expected_source_area_error,
        rel_tol=1e-14,
        abs_tol=1e-15,
    ):
        raise V7DiscriminatorError("D1 source-section area error was not recomputed")
    if not math.isclose(
        source["relative_error"],
        abs(source["flux_a"] - source["expected_a"]) / abs(source["expected_a"]),
        rel_tol=1e-14,
        abs_tol=1e-15,
    ):
        raise V7DiscriminatorError("D1 Ampere relative error was not recomputed")
    expected_repeat = abs(source["quadrature_repeat_flux_a"] - source["flux_a"]) / max(
        abs(source["flux_a"]), float.fromhex("0x0.0000000000001p-1022")
    )
    if not math.isclose(
        source["quadrature_repeat_relative_change"],
        expected_repeat,
        rel_tol=1e-14,
        abs_tol=1e-15,
    ):
        raise V7DiscriminatorError("D1 Ampere quadrature change was not recomputed")
    disk_contracts = contract["d1_conformal_flux_discriminator"]["observation_disks"]
    for disk, disk_contract in zip(
        value["observation_disks"], disk_contracts, strict=True
    ):
        if disk["id"] != disk_contract["id"]:
            raise V7DiscriminatorError("D1 observation-disk identity/order changed")
        if disk["center_m"] != disk_contract["center_m"]:
            raise V7DiscriminatorError("D1 observation-disk centre changed")
        expected_area = math.pi * disk["radius_m"] ** 2
        expected_area_error = abs(disk["area_m2"] - expected_area) / expected_area
        if not math.isclose(
            disk["area_relative_error"],
            expected_area_error,
            rel_tol=1e-14,
            abs_tol=1e-15,
        ):
            raise V7DiscriminatorError("D1 disk area error was not recomputed")
        if not math.isclose(
            disk["average_bz_t"],
            disk["flux_wb"] / disk["area_m2"],
            rel_tol=1e-14,
            abs_tol=1e-18,
        ):
            raise V7DiscriminatorError("D1 disk average was not recomputed")
        expected_error = abs(disk["average_bz_t"] - disk["oracle_average_bz_t"]) / abs(
            disk["oracle_average_bz_t"]
        )
        if not math.isclose(
            disk["relative_error"], expected_error, rel_tol=1e-14, abs_tol=1e-15
        ):
            raise V7DiscriminatorError("D1 disk oracle error was not recomputed")
        independent_oracle = disk_averaged_biot_savart_bz_t(
            contract,
            center_z_m=disk["center_m"][2],
            disk_radius_m=disk["radius_m"],
        )
        if not math.isclose(
            disk["oracle_average_bz_t"],
            independent_oracle,
            rel_tol=1e-14,
            abs_tol=1e-18,
        ):
            raise V7DiscriminatorError("D1 disk oracle value changed")

    thresholds = contract["acceptance"]["inherited_v6"]
    solver = value["solver"]
    recovery = value["h_recovery"]
    expected_gates: list[tuple[str, float, str, float]] = [
        (
            "source-analytic-integral",
            solver["source_integral_relative_error"],
            "<=",
            thresholds["source_integral_relative_error"],
        ),
        (
            "source-callback",
            solver["source_callback_relative_error"],
            "<=",
            thresholds["source_callback_relative_error"],
        ),
        (
            "mesh-source-volume",
            solver["mesh_source_volume_relative_error"],
            "<=",
            thresholds["mesh_source_volume_relative_error"],
        ),
        (
            "mesh-interface-count",
            float(value["mesh"]["source_interface_surface_count"]),
            "==",
            float(thresholds["mesh_interface_surface_count"]),
        ),
        (
            "mesh-outer-boundary-count",
            float(value["mesh"]["outer_boundary_surface_count"]),
            "==",
            float(thresholds["mesh_outer_boundary_surface_count"]),
        ),
        ("primary-reported-converged", float(solver["reported_converged"]), "==", 1.0),
        ("primary-iteration-limit", float(solver["iterations"]), "<=", 50.0),
        (
            "linear-residual",
            solver["final_relative_residual"],
            "<=",
            thresholds["linear_relative_residual"],
        ),
        (
            "source-rhs-gradient-compatibility",
            solver["source_rhs_gradient_compatibility"],
            "<=",
            thresholds["source_rhs_gradient_compatibility"],
        ),
        (
            "mass-riesz-residual",
            solver["mass_riesz_relative_residual"],
            "<=",
            thresholds["mass_riesz_relative_residual"],
        ),
        (
            "weak-divergence-J",
            solver["clean_weak_divergence_relative_residual"],
            "<=",
            thresholds["clean_weak_divergence_relative_residual"],
        ),
        (
            "div-B",
            solver["div_b_relative_l2"],
            "<=",
            thresholds["div_b_relative_l2"],
        ),
        (
            "H-recovery-reported-converged",
            float(recovery["reported_converged"]),
            "==",
            1.0,
        ),
        ("H-recovery-not-exhausted", float(recovery["exhausted"]), "==", 0.0),
        (
            "H-recovery-residual",
            recovery["relative_residual"],
            "<=",
            contract["acceptance"]["h_recovery_relative_residual"],
        ),
        (
            "ampere-conformal-flux",
            source["relative_error"],
            "<=",
            thresholds["ampere_current_relative_error"],
        ),
        (
            "ampere-flux-quadrature-repeat",
            source["quadrature_repeat_relative_change"],
            "<=",
            thresholds["ampere_quadrature_relative_change"],
        ),
        (
            "source-cross-section:cad-area",
            source["area_relative_error"],
            "<=",
            thresholds["mesh_source_volume_relative_error"],
        ),
    ]
    expected_gates.extend(
        (
            f"{disk['id']}:cad-area",
            disk["area_relative_error"],
            "<=",
            thresholds["mesh_source_volume_relative_error"],
        )
        for disk in value["observation_disks"]
    )
    expected_gates.extend(
        (
            f"{disk['id']}:disk-average-Bz",
            disk["relative_error"],
            "<=",
            thresholds["analytic_bz_relative_error"],
        )
        for disk in value["observation_disks"]
    )
    if [gate["id"] for gate in value["gates"]] != [item[0] for item in expected_gates]:
        raise V7DiscriminatorError("D1 gate set/order changed")
    for gate, (identifier, observed, comparison, threshold) in zip(
        value["gates"], expected_gates, strict=True
    ):
        if gate["comparison"] != comparison or gate["threshold"] != threshold:
            raise V7DiscriminatorError(f"D1 gate policy changed: {identifier}")
        if not math.isclose(gate["observed"], observed, rel_tol=1e-14, abs_tol=1e-15):
            raise V7DiscriminatorError(f"D1 gate observation changed: {identifier}")
        expected_pass = (
            observed <= threshold if comparison == "<=" else observed == threshold
        )
        if gate["passed"] != expected_pass:
            raise V7DiscriminatorError(f"D1 gate pass flag changed: {identifier}")
    gate_pass = all(gate["passed"] for gate in value["gates"])
    expected_status = "d1-pass-proceed-to-convergence" if gate_pass else "d1-rejected"
    if value["status"] != expected_status:
        raise V7DiscriminatorError("D1 status disagrees with its gates")


def _mp(value: float) -> mpmath.mpf:
    return mpmath.mpf(str(value))


@lru_cache(maxsize=32)
def _disk_average_bz(
    inner_radius_m: float,
    outer_radius_m: float,
    axial_min_m: float,
    axial_max_m: float,
    current_a: float,
    normalization_coefficient: float,
    permeability_h_per_m: float,
    center_z_m: float,
    disk_radius_m: float,
    decimal_digits: int,
) -> mpmath.mpf:
    with mpmath.workdps(decimal_digits):
        inner = _mp(inner_radius_m)
        outer = _mp(outer_radius_m)
        axial_min = _mp(axial_min_m)
        axial_max = _mp(axial_max_m)
        current = _mp(current_a)
        coefficient = _mp(normalization_coefficient)
        permeability = _mp(permeability_h_per_m)
        center_z = _mp(center_z_m)
        disk_radius = _mp(disk_radius_m)
        radial_width = outer - inner
        axial_width = axial_max - axial_min
        scale = coefficient * current / (radial_width**3 * axial_width**3)

        def current_density(radius: mpmath.mpf, axial: mpmath.mpf) -> mpmath.mpf:
            return (
                scale
                * (radius - inner)
                * (outer - radius)
                * (axial - axial_min)
                * (axial_max - axial)
            )

        def ring_bz(
            observation_radius: mpmath.mpf,
            source_radius: mpmath.mpf,
            source_axial: mpmath.mpf,
        ) -> mpmath.mpf:
            axial_delta = center_z - source_axial
            common = (source_radius + observation_radius) ** 2 + axial_delta**2
            difference = (source_radius - observation_radius) ** 2 + axial_delta**2
            parameter = 4 * source_radius * observation_radius / common
            bracket = mpmath.ellipk(parameter) + (
                source_radius**2 - observation_radius**2 - axial_delta**2
            ) / difference * mpmath.ellipe(parameter)
            return permeability * bracket / (2 * mpmath.pi * mpmath.sqrt(common))

        def bz_at_radius(observation_radius: mpmath.mpf) -> mpmath.mpf:
            return mpmath.quadgl(
                lambda axial: mpmath.quadgl(
                    lambda radius: (
                        current_density(radius, axial)
                        * ring_bz(observation_radius, radius, axial)
                    ),
                    [inner, outer],
                ),
                [axial_min, axial_max],
            )

        average = (
            2
            / disk_radius**2
            * mpmath.quadgl(
                lambda radius: bz_at_radius(radius) * radius,
                [mpmath.mpf("0"), disk_radius],
            )
        )
        return +average


def disk_averaged_biot_savart_bz_t(
    contract: dict[str, Any], *, center_z_m: float, disk_radius_m: float
) -> float:
    """Independent elliptic-integral disk average; zero radius is the v6 oracle."""
    v6 = load_json(ROOT / contract["inherited_v6_contract"]["benchmark"])
    source = v6["source"]
    permeability = v6["physics"]["permeability_h_per_m"]
    digits = contract["d1_conformal_flux_discriminator"]["oracle"]["decimal_digits"]
    if disk_radius_m < 0.0:
        raise V7DiscriminatorError("observation-disk radius must be nonnegative")
    if disk_radius_m == 0.0:
        return compact_analytic_bz_t(
            source,
            permeability_h_per_m=permeability,
            z_m=center_z_m,
            decimal_digits=digits,
        )
    if disk_radius_m >= source["inner_radius_m"]:
        raise V7DiscriminatorError("observation disk reaches the current source")
    return float(
        _disk_average_bz(
            source["inner_radius_m"],
            source["outer_radius_m"],
            source["axial_min_m"],
            source["axial_max_m"],
            source["current_a"],
            source["normalization_coefficient"],
            permeability,
            center_z_m,
            disk_radius_m,
            digits,
        )
    )


def _validate_description(stdout: str) -> dict[str, Any]:
    try:
        description = json.loads(stdout)
    except json.JSONDecodeError as error:
        raise V7DiscriminatorError("v7 adapter description is invalid JSON") from error
    expected = {
        "adapter_contract": "mfem-annular-v7-read-only/v0",
        "mfem_version": "4.9.0",
        "scalar": "float64",
        "solve_capability": False,
        "mesh_generation_capability": False,
        "rescaling_capability": False,
    }
    if description != expected:
        raise V7DiscriminatorError("v7 adapter capability description changed")
    return description


def _describe_host_executable(executable: Path) -> dict[str, Any]:
    completed = subprocess.run(
        [str(executable), "--mode", "describe"],
        check=False,
        capture_output=True,
        text=True,
        timeout=30,
    )
    if completed.returncode != 0:
        raise V7DiscriminatorError("v7 read-only adapter --describe failed")
    return _validate_description(completed.stdout)


def _docker_mount(path: Path, destination: PurePosixPath, *, readonly: bool) -> str:
    source = str(path.resolve())
    if any(character in source for character in (",", "\n", "\r")):
        raise V7DiscriminatorError("Docker bind source has an unsafe character")
    suffix = ",readonly" if readonly else ""
    return f"type=bind,src={source},dst={destination}{suffix}"


def _container_command(
    image_id: str,
    entrypoint: str,
    arguments: list[str],
    output_dir: Path,
) -> list[str]:
    return [
        "docker",
        "run",
        "--rm",
        "--network",
        "none",
        "--read-only",
        "--user",
        f"{os.getuid()}:{os.getgid()}",
        "--mount",
        _docker_mount(ROOT, CONTAINER_REPOSITORY_ROOT, readonly=True),
        "--mount",
        _docker_mount(output_dir, CONTAINER_OUTPUT_ROOT, readonly=False),
        "--workdir",
        str(CONTAINER_REPOSITORY_ROOT),
        "--entrypoint",
        entrypoint,
        image_id,
        *arguments,
    ]


def _container_repository_path(path: Path) -> str:
    resolved = path.resolve()
    try:
        relative = resolved.relative_to(ROOT.resolve())
    except ValueError as error:
        raise V7DiscriminatorError(
            "D0 input cannot be translated into the read-only repository mount"
        ) from error
    return str(CONTAINER_REPOSITORY_ROOT.joinpath(*relative.parts))


def _inspect_container_image(image_tag: str, expected_image_id: str) -> None:
    completed = subprocess.run(
        ["docker", "image", "inspect", image_tag],
        check=False,
        capture_output=True,
        text=True,
        timeout=30,
    )
    if completed.returncode != 0:
        raise V7DiscriminatorError("D0 adapter image inspection failed")
    try:
        inspected = json.loads(completed.stdout)
    except json.JSONDecodeError as error:
        raise V7DiscriminatorError(
            "D0 adapter image inspection is invalid JSON"
        ) from error
    if not isinstance(inspected, list) or len(inspected) != 1:
        raise V7DiscriminatorError("D0 adapter image inspection is ambiguous")
    if inspected[0].get("Id") != expected_image_id:
        raise V7DiscriminatorError("D0 adapter image ID does not match the contract")


def _hash_container_executable(
    image_id: str, container_executable: str, output_dir: Path
) -> str:
    command = _container_command(
        image_id,
        "/bin/cat",
        ["--", container_executable],
        output_dir,
    )
    completed = subprocess.run(
        command,
        check=False,
        capture_output=True,
        timeout=30,
    )
    if completed.returncode != 0:
        raise V7DiscriminatorError("could not obtain the in-container D0 executable")
    if not isinstance(completed.stdout, bytes) or not completed.stdout:
        raise V7DiscriminatorError("in-container D0 executable bytes are empty")
    return sha256_bytes(completed.stdout)


def _describe_container_executable(
    image_id: str, container_executable: str, output_dir: Path
) -> dict[str, Any]:
    completed = subprocess.run(
        _container_command(
            image_id,
            container_executable,
            ["--mode", "describe"],
            output_dir,
        ),
        check=False,
        capture_output=True,
        text=True,
        timeout=30,
    )
    if completed.returncode != 0:
        raise V7DiscriminatorError("container-native v7 adapter --describe failed")
    return _validate_description(completed.stdout)


def _run_d0_artifacts(
    contract: dict[str, Any],
    output_dir: Path,
    run_artifact: Callable[[dict[str, Any], Path], subprocess.CompletedProcess[str]],
) -> list[dict[str, Any]]:
    native_values: list[dict[str, Any]] = []
    for artifact in contract["d0_existing_artifact_audit"]["artifacts"]:
        native_path = output_dir / f"native-{artifact['id']}.json"
        completed = run_artifact(artifact, native_path)
        (output_dir / f"native-{artifact['id']}.log").write_text(
            completed.stdout + completed.stderr, encoding="utf-8"
        )
        if completed.returncode != 0 or not native_path.is_file():
            raise V7DiscriminatorError(
                f"D0 {artifact['id']} read-only postprocessor failed"
            )
        native = load_json(native_path)
        validate_native(native)
        if native["mode"] != "d0-read-only" or native["artifact_id"] != artifact["id"]:
            raise V7DiscriminatorError("D0 native artifact identity changed")
        native_values.append(native)
    return native_values


def _write_d0_report(
    contract: dict[str, Any],
    output_dir: Path,
    native_values: list[dict[str, Any]],
    producer: dict[str, Any],
) -> Path:
    artifacts = contract["d0_existing_artifact_audit"]["artifacts"]
    identity = {
        "mesh_byte_identical": artifacts[0]["mesh"]["sha256"]
        == artifacts[1]["mesh"]["sha256"],
        "h_byte_identical": artifacts[0]["h_grid_function"]["sha256"]
        == artifacts[1]["h_grid_function"]["sha256"],
        "b_byte_identical": artifacts[0]["b_grid_function"]["sha256"]
        == artifacts[1]["b_grid_function"]["sha256"],
        "metrics_byte_identical": artifacts[0]["metrics"]["sha256"]
        == artifacts[1]["metrics"]["sha256"],
    }
    report = {
        "$schema": "../../schemas/mfem-annular-v7-d0-report.schema.json",
        "schema_version": "mfem-annular-v7-d0-report/v1",
        "benchmark": {"id": contract["id"], "sha256": sha256_json(contract)},
        "producer": producer,
        "status": "diagnostic-only-no-acceptance",
        "artifacts": [
            {
                "id": artifact["id"],
                "mesh_sha256": artifact["mesh"]["sha256"],
                "h_sha256": artifact["h_grid_function"]["sha256"],
                "b_sha256": artifact["b_grid_function"]["sha256"],
                "metrics_sha256": artifact["metrics"]["sha256"],
            }
            for artifact in artifacts
        ],
        "path_diagnostics": [
            {"artifact_id": native["artifact_id"], **copy.deepcopy(path)}
            for native in native_values
            for path in native["path_diagnostics"]
        ],
        "h_recovery": copy.deepcopy(native_values[0]["h_recovery"]),
        "identity_audit": identity,
        "operations": {
            "solve": False,
            "mesh_generation": False,
            "projection": False,
            "rescaling": False,
            "acceptance": False,
        },
    }
    if native_values[0]["h_recovery"] != native_values[1]["h_recovery"]:
        raise V7DiscriminatorError("byte-identical D0 inputs changed H-recovery audit")
    validate_d0_report(report)
    report_path = output_dir / "d0-report.json"
    write_json(report_path, report)
    return report_path


def run_d0(contract_path: Path, executable: Path, output_dir: Path) -> Path:
    """Run D0 from a host file and record only that invoked file's provenance."""
    contract = load_contract(contract_path)
    try:
        resolved_executable = executable.resolve(strict=True)
    except FileNotFoundError as error:
        raise V7DiscriminatorError(
            "v7 read-only adapter executable is missing"
        ) from error
    if not resolved_executable.is_file() or not os.access(resolved_executable, os.X_OK):
        raise V7DiscriminatorError("v7 read-only adapter is not an executable file")
    executable_sha256 = _sha256_file(resolved_executable)
    description = _describe_host_executable(resolved_executable)
    output_dir.mkdir(parents=True, exist_ok=False)

    def run_artifact(
        artifact: dict[str, Any], native_path: Path
    ) -> subprocess.CompletedProcess[str]:
        command = [
            str(resolved_executable),
            "--mode",
            "d0",
            "--artifact-id",
            artifact["id"],
            "--mesh",
            str(_resolve_reference(artifact["mesh"], "D0 mesh")),
            "--h-grid-function",
            str(_resolve_reference(artifact["h_grid_function"], "D0 H")),
            "--b-grid-function",
            str(_resolve_reference(artifact["b_grid_function"], "D0 B")),
            "--output",
            str(native_path),
        ]
        return subprocess.run(
            command,
            check=False,
            capture_output=True,
            text=True,
            timeout=contract["execution"]["run_timeout_s"],
        )

    native_values = _run_d0_artifacts(contract, output_dir, run_artifact)
    if _sha256_file(resolved_executable) != executable_sha256:
        raise V7DiscriminatorError("host D0 executable changed during execution")
    return _write_d0_report(
        contract,
        output_dir,
        native_values,
        {
            "adapter_source_sha256": contract["execution"]["adapter_source"]["sha256"],
            "execution_mode": "host-executable",
            "image_tag": None,
            "image_id": None,
            "executable_path": str(resolved_executable),
            "executable_sha256": executable_sha256,
            "mfem_version": description["mfem_version"],
            "capability": "read-only-no-magnetostatic-solve",
        },
    )


def run_d0_container(
    contract_path: Path,
    image_tag: str,
    expected_image_id: str,
    container_executable: str,
    output_dir: Path,
) -> Path:
    """Run D0 in the exact frozen adapter image with read-only inputs."""
    contract = load_contract(contract_path)
    execution = contract["execution"]
    if image_tag != execution["d0_image_tag"]:
        raise V7DiscriminatorError("D0 image tag does not match the contract")
    if expected_image_id != execution["d0_image_id"]:
        raise V7DiscriminatorError("expected D0 image ID does not match the contract")
    if container_executable != execution["d0_container_executable"]:
        raise V7DiscriminatorError(
            "in-container D0 executable path does not match the contract"
        )
    executable_path = PurePosixPath(container_executable)
    if (
        not executable_path.is_absolute()
        or ".." in executable_path.parts
        or str(executable_path) != container_executable
    ):
        raise V7DiscriminatorError("in-container D0 executable path is unsafe")

    _inspect_container_image(image_tag, expected_image_id)
    output_dir.mkdir(parents=True, exist_ok=False)
    executable_sha256 = _hash_container_executable(
        expected_image_id, container_executable, output_dir
    )
    description = _describe_container_executable(
        expected_image_id, container_executable, output_dir
    )

    def run_artifact(
        artifact: dict[str, Any], native_path: Path
    ) -> subprocess.CompletedProcess[str]:
        arguments = [
            "--mode",
            "d0",
            "--artifact-id",
            artifact["id"],
            "--mesh",
            _container_repository_path(_resolve_reference(artifact["mesh"], "D0 mesh")),
            "--h-grid-function",
            _container_repository_path(
                _resolve_reference(artifact["h_grid_function"], "D0 H")
            ),
            "--b-grid-function",
            _container_repository_path(
                _resolve_reference(artifact["b_grid_function"], "D0 B")
            ),
            "--output",
            str(CONTAINER_OUTPUT_ROOT / native_path.name),
        ]
        return subprocess.run(
            _container_command(
                expected_image_id, container_executable, arguments, output_dir
            ),
            check=False,
            capture_output=True,
            text=True,
            timeout=execution["run_timeout_s"],
        )

    native_values = _run_d0_artifacts(contract, output_dir, run_artifact)
    return _write_d0_report(
        contract,
        output_dir,
        native_values,
        {
            "adapter_source_sha256": execution["adapter_source"]["sha256"],
            "execution_mode": "container-image",
            "image_tag": image_tag,
            "image_id": expected_image_id,
            "executable_path": container_executable,
            "executable_sha256": executable_sha256,
            "mfem_version": description["mfem_version"],
            "capability": "read-only-no-magnetostatic-solve",
        },
    )


def _parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    preflight_parser = subparsers.add_parser("preflight")
    preflight_parser.add_argument("--benchmark", type=Path, default=CONTRACT_PATH)
    d0_parser = subparsers.add_parser("run-d0")
    d0_parser.add_argument("--benchmark", type=Path, default=CONTRACT_PATH)
    d0_parser.add_argument("--executable", type=Path, required=True)
    d0_parser.add_argument("--output-dir", type=Path, required=True)
    d0_container_parser = subparsers.add_parser("run-d0-container")
    d0_container_parser.add_argument("--benchmark", type=Path, default=CONTRACT_PATH)
    d0_container_parser.add_argument("--image-tag", required=True)
    d0_container_parser.add_argument("--expected-image-id", required=True)
    d0_container_parser.add_argument("--container-executable", required=True)
    d0_container_parser.add_argument("--output-dir", type=Path, required=True)
    validate_d0_parser = subparsers.add_parser("validate-d0")
    validate_d0_parser.add_argument("--report", type=Path, required=True)
    validate_d1_parser = subparsers.add_parser("validate-d1")
    validate_d1_parser.add_argument("--report", type=Path, required=True)
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = _parse_args(argv)
    if args.command == "preflight":
        print(json.dumps(preflight(args.benchmark), indent=2, sort_keys=True))
        return 0
    if args.command == "run-d0":
        print(run_d0(args.benchmark, args.executable, args.output_dir))
        return 0
    if args.command == "run-d0-container":
        print(
            run_d0_container(
                args.benchmark,
                args.image_tag,
                args.expected_image_id,
                args.container_executable,
                args.output_dir,
            )
        )
        return 0
    if args.command == "validate-d0":
        validate_d0_report(load_json(args.report))
        print("D0 report valid: diagnostic only; no acceptance")
        return 0
    if args.command == "validate-d1":
        validate_d1_report(load_json(args.report))
        print("D1 report valid")
        return 0
    raise AssertionError(args.command)


if __name__ == "__main__":
    raise SystemExit(main())
