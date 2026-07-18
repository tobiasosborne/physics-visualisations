"""Closed-circuit current-transfer contract and admission checks.

This module does not discretise or solve a current field.  It validates the frozen
geometry and evidence boundary, derives the one scalar through-current permitted by
the full-face 3D symmetry benchmark, and checks independently reported interface
fluxes.  Gmsh and MFEM own the future mesh and H(div) current extension.
"""

from __future__ import annotations

import hashlib
import math
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator

from .io import load_json

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONTRACT_PATH = (
    ROOT / "benchmarks" / "pn-junction-closed-circuit-transfer-v0.json"
)
CONTRACT_SCHEMA_PATH = ROOT / "schemas" / "closed-circuit-current-transfer.schema.json"
CONTROL_SCHEMA_PATH = ROOT / "schemas" / "current-transfer-control.schema.json"
REPORT_SCHEMA_PATH = ROOT / "schemas" / "current-transfer-report.schema.json"
_SHA256_RE = re.compile(r"^[a-f0-9]{64}$")
_NON_EQUILIBRIUM_STATES = [
    "reverse-0p5V",
    "reverse-0p4V",
    "reverse-0p3V",
    "reverse-0p2V",
    "reverse-0p1V",
    "forward-0p1V",
    "forward-0p2V",
    "forward-0p3V",
    "forward-0p4V",
    "forward-0p5V",
]
_FROZEN_ACCEPTANCE = {
    "source_terminal_balance_relative": 1e-6,
    "source_current_uniformity_relative": 1e-6,
    "source_transverse_component_relative": 1e-8,
    "interface_current_relative_error": 1e-6,
    "exterior_flux_relative_error": 1e-10,
    "weak_divergence_relative_error": 1e-10,
    "mixed_linear_relative_residual": 1e-12,
    "minimum_nonzero_current_a": 1e-30,
}


class CurrentTransferContractError(ValueError):
    """A current source, geometry, or transfer diagnostic violates the contract."""


@dataclass(frozen=True)
class Direct3DAdmission:
    """Accepted scalar input for the bounded full-face symmetry transfer."""

    index_path: Path
    index_sha256: str
    state_id: str
    anode_contact_current_density_a_per_m2: float
    cathode_contact_current_density_a_per_m2: float
    axis_current_density_a_per_m2: float
    cycle_current_a: float
    terminal_balance_relative: float
    current_uniformity_relative: float
    transverse_component_relative: float
    state_analysis_chunk_path: str
    state_analysis_chunk_sha256: str


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_current_transfer_contract(
    path: Path = DEFAULT_CONTRACT_PATH,
) -> dict[str, Any]:
    """Load and independently validate the frozen pre-solve transfer contract."""
    contract = load_json(path)
    Draft202012Validator(load_json(CONTRACT_SCHEMA_PATH)).validate(contract)
    validate_current_transfer_contract(contract)
    return contract


def _finite(value: Any, label: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise CurrentTransferContractError(f"{label} must be numeric")
    result = float(value)
    if not math.isfinite(result):
        raise CurrentTransferContractError(f"{label} must be finite")
    return result


def _unit_axis(vector: list[float], label: str) -> tuple[float, float, float]:
    values = tuple(_finite(value, label) for value in vector)
    if sum(value != 0.0 for value in values) != 1 or not math.isclose(
        sum(value * value for value in values), 1.0, rel_tol=0.0, abs_tol=1e-15
    ):
        raise CurrentTransferContractError(
            f"{label} must be an axis-aligned unit vector"
        )
    return values


def _check_box(box: dict[str, Any], label: str) -> None:
    low = [_finite(value, f"{label}.min_m") for value in box["min_m"]]
    high = [_finite(value, f"{label}.max_m") for value in box["max_m"]]
    if any(first >= second for first, second in zip(low, high, strict=True)):
        raise CurrentTransferContractError(f"{label} has non-positive extent")


def _face_area_and_alignment(
    first: dict[str, Any], second: dict[str, Any], normal: tuple[float, float, float]
) -> tuple[float, bool]:
    axis = next(index for index, value in enumerate(normal) if value)
    sign = normal[axis]
    first_face = first["max_m"][axis] if sign > 0 else first["min_m"][axis]
    second_face = second["min_m"][axis] if sign > 0 else second["max_m"][axis]
    scale = max(abs(first_face), abs(second_face), 1e-12)
    aligned = math.isclose(first_face, second_face, rel_tol=0.0, abs_tol=scale * 1e-12)
    area = 1.0
    for other in range(3):
        if other == axis:
            continue
        overlap = min(first["max_m"][other], second["max_m"][other]) - max(
            first["min_m"][other], second["min_m"][other]
        )
        if overlap <= 0.0:
            return 0.0, False
        area *= overlap
    return area, aligned


def validate_current_transfer_contract(contract: dict[str, Any]) -> None:
    """Check topology, physical face matching, boxes, and source semantics."""
    geometry = contract["geometry"]
    regions = geometry["regions"]
    region_by_id = {region["id"]: region for region in regions}
    if len(region_by_id) != len(regions):
        raise CurrentTransferContractError("conductor region ids must be unique")
    for region in regions:
        _check_box(region, f"region {region['id']}")
        _unit_axis(region["current_direction"], f"region {region['id']} direction")

    cycle = contract["topology"]["ordered_region_cycle"]
    if len(cycle) != len(regions) or set(cycle) != set(region_by_id):
        raise CurrentTransferContractError(
            "ordered region cycle must contain every conductor region exactly once"
        )
    interfaces = contract["topology"]["interfaces"]
    if len(interfaces) != len(cycle):
        raise CurrentTransferContractError(
            "a single closed cycle requires one interface per region"
        )
    if len({interface["id"] for interface in interfaces}) != len(interfaces):
        raise CurrentTransferContractError("interface ids must be unique")

    area_m2 = _finite(
        geometry["conductor_cross_section"]["area_m2"], "cross-section area"
    )
    for index, interface in enumerate(interfaces):
        expected_from = cycle[index]
        expected_to = cycle[(index + 1) % len(cycle)]
        if (interface["from_region"], interface["to_region"]) != (
            expected_from,
            expected_to,
        ):
            raise CurrentTransferContractError(
                f"interface {interface['id']} breaks the declared oriented cycle"
            )
        normal = _unit_axis(
            interface["forward_normal"], f"interface {interface['id']} normal"
        )
        observed_area, aligned = _face_area_and_alignment(
            region_by_id[expected_from], region_by_id[expected_to], normal
        )
        declared_area = _finite(interface["area_m2"], "interface area")
        if not aligned or not math.isclose(
            observed_area, declared_area, rel_tol=1e-12, abs_tol=1e-30
        ):
            raise CurrentTransferContractError(
                f"interface {interface['id']} is not the declared shared full face"
            )
        if not math.isclose(declared_area, area_m2, rel_tol=1e-12, abs_tol=1e-30):
            raise CurrentTransferContractError(
                f"interface {interface['id']} changes the frozen current area"
            )

    for air in geometry["air_domains"]:
        _check_box(air, f"air domain {air['id']}")
        for region in regions:
            if any(
                air["min_m"][axis] > region["min_m"][axis]
                or air["max_m"][axis] < region["max_m"][axis]
                for axis in range(3)
            ):
                raise CurrentTransferContractError(
                    f"air domain {air['id']} does not contain region {region['id']}"
                )

    source = contract["source_policy"]
    field = source["required_field"]
    expected = {
        "key": "total_current_density",
        "meaning": "total conventional current density Jn+Jp",
        "association": "element-edge",
        "topology_reference": "mesh.arrays.element_edges",
        "component_names": ["x", "y", "z"],
        "unit": "A/m^2",
        "basis_order": 0,
        "analysis_dtype": "float64-le",
        "source": "authoritative-analysis-chunk",
    }
    if field != expected:
        raise CurrentTransferContractError(
            "direct-3D total conventional-current field contract changed"
        )
    if source["allowed_state_ids"] != _NON_EQUILIBRIUM_STATES:
        raise CurrentTransferContractError("the admitted direct-3D state set changed")
    expected_terminals = {
        "ids": ["anode", "cathode"],
        "field": "total_current_density_a_per_m2",
        "component_sum": (
            "electron_current_density_a_per_m2+hole_current_density_a_per_m2"
        ),
        "anode_outward_normal_sign": -1,
        "cathode_outward_normal_sign": 1,
        "axis_conversion_signs": {"anode": 1, "cathode": -1},
        "meaning": (
            "DEVSIM contact-current convention converted to an oriented +x "
            "through-current density; the two terminal values are equal and "
            "opposite"
        ),
    }
    if source["required_terminals"] != expected_terminals:
        raise CurrentTransferContractError("terminal current conventions changed")
    if contract["mapping"]["scope"] != "accepted-full-face-3d-symmetry-only":
        raise CurrentTransferContractError("the scalar mapping scope was broadened")
    if contract["integrations"]["current_transfer"][
        "project_owned_pde_or_linear_solver"
    ]:
        raise CurrentTransferContractError(
            "project-owned transfer numerics are forbidden"
        )
    for key, expected_value in _FROZEN_ACCEPTANCE.items():
        if contract["acceptance"].get(key) != expected_value:
            raise CurrentTransferContractError(
                f"frozen current-transfer threshold {key} changed"
            )
    if contract["integrations"]["geometry_mesh"]["required_version"] != "4.15.2":
        raise CurrentTransferContractError("the frozen Gmsh version changed")
    if contract["integrations"]["current_transfer"]["required_version"] != "4.9":
        raise CurrentTransferContractError("the frozen MFEM version changed")


def validate_interface_flux_evidence(
    contract: dict[str, Any],
    *,
    interface_fluxes_a: dict[str, float],
    cycle_current_a: float,
    exterior_normal_flux_a: float,
    integrated_volume_divergence_a: float,
    net_compatibility_residual_a: float,
    unit: str,
) -> dict[str, float]:
    """Validate SI flux and compatibility diagnostics without constructing a field."""
    if unit != "A":
        raise CurrentTransferContractError("integrated current evidence must use A")
    current = _finite(cycle_current_a, "cycle current")
    if abs(current) < contract["acceptance"]["minimum_nonzero_current_a"]:
        raise CurrentTransferContractError("cycle current is below the nonzero floor")
    expected_ids = {interface["id"] for interface in contract["topology"]["interfaces"]}
    if set(interface_fluxes_a) != expected_ids:
        missing = expected_ids - set(interface_fluxes_a)
        extra = set(interface_fluxes_a) - expected_ids
        raise CurrentTransferContractError(
            "interface flux identity mismatch; "
            f"missing={sorted(missing)}, extra={sorted(extra)}"
        )
    denominator = max(abs(current), contract["acceptance"]["minimum_nonzero_current_a"])
    errors = {
        interface_id: abs(_finite(value, interface_id) - current) / denominator
        for interface_id, value in interface_fluxes_a.items()
    }
    maximum_interface_error = max(errors.values())
    if (
        maximum_interface_error
        > contract["acceptance"]["interface_current_relative_error"]
    ):
        worst = max(errors, key=errors.__getitem__)
        raise CurrentTransferContractError(
            f"interface {worst} current error {errors[worst]} exceeds the frozen bound"
        )

    exterior_error = abs(_finite(exterior_normal_flux_a, "exterior flux")) / denominator
    divergence_error = (
        abs(_finite(integrated_volume_divergence_a, "integrated volume divergence"))
        / denominator
    )
    compatibility_error = (
        abs(_finite(net_compatibility_residual_a, "compatibility residual"))
        / denominator
    )
    if exterior_error > contract["acceptance"]["exterior_flux_relative_error"]:
        raise CurrentTransferContractError("exterior current flux exceeds its bound")
    if divergence_error > contract["acceptance"]["weak_divergence_relative_error"]:
        raise CurrentTransferContractError(
            "integrated current divergence exceeds its bound"
        )
    if compatibility_error > contract["acceptance"]["weak_divergence_relative_error"]:
        raise CurrentTransferContractError(
            "source compatibility residual exceeds its bound"
        )
    return {
        "maximum_interface_current_relative_error": maximum_interface_error,
        "exterior_flux_relative_error": exterior_error,
        "integrated_divergence_relative_error": divergence_error,
        "compatibility_relative_error": compatibility_error,
    }


def validate_synthetic_control_fixture(
    contract: dict[str, Any], *, root: Path = ROOT
) -> dict[str, float]:
    """Validate the content-addressed non-physics 1 A wiring control."""
    reference = contract["control_fixture"]
    path = (root / reference["path"]).resolve()
    try:
        path.relative_to(root.resolve())
    except ValueError as error:
        raise CurrentTransferContractError(
            "control fixture escapes the project root"
        ) from error
    if not path.is_file():
        raise CurrentTransferContractError("synthetic control fixture is absent")
    if _sha256_file(path) != reference["sha256"]:
        raise CurrentTransferContractError("synthetic control fixture hash mismatch")
    fixture = load_json(path)
    Draft202012Validator(load_json(CONTROL_SCHEMA_PATH)).validate(fixture)
    fluxes = {
        entry["interface_id"]: entry["forward_integrated_current_a"]
        for entry in fixture["interface_fluxes"]
    }
    if len(fluxes) != len(fixture["interface_fluxes"]):
        raise CurrentTransferContractError("synthetic interface ids must be unique")
    compatibility = fixture["compatibility"]
    return validate_interface_flux_evidence(
        contract,
        interface_fluxes_a=fluxes,
        cycle_current_a=fixture["nominal_current_a"],
        exterior_normal_flux_a=compatibility["exterior_normal_flux_a"],
        integrated_volume_divergence_a=compatibility["integrated_volume_divergence_a"],
        net_compatibility_residual_a=compatibility["net_compatibility_residual_a"],
        unit=compatibility["units"],
    )


def validate_current_transfer_report(
    contract: dict[str, Any],
    report: dict[str, Any],
    *,
    source_admission: Direct3DAdmission | None = None,
) -> dict[str, float]:
    """Validate a future physical report without performing its MFEM solve."""
    Draft202012Validator(load_json(REPORT_SCHEMA_PATH)).validate(report)
    if report["benchmark"]["sha256"] != _sha256_file(DEFAULT_CONTRACT_PATH):
        raise CurrentTransferContractError("physical report benchmark hash mismatch")
    source = report["source"]
    terminals = source["terminal_current_density_a_per_m2"]
    anode = _finite(terminals["anode"], "reported anode current density")
    cathode = _finite(terminals["cathode"], "reported cathode current density")
    axis = (anode - cathode) / 2.0
    if not math.isclose(
        source["axis_current_density_a_per_m2"],
        axis,
        rel_tol=1e-12,
        abs_tol=1e-30,
    ):
        raise CurrentTransferContractError("reported axis-current formula is wrong")
    cycle_current = axis * contract["geometry"]["conductor_cross_section"]["area_m2"]
    if not math.isclose(
        source["cycle_current_a"],
        cycle_current,
        rel_tol=1e-12,
        abs_tol=1e-30,
    ):
        raise CurrentTransferContractError("reported SI cycle-current formula is wrong")
    if source_admission is not None:
        if source["selected_state_id"] != source_admission.state_id:
            raise CurrentTransferContractError(
                "physical report selected state differs from the admitted source"
            )
        admitted_values = {
            "anode terminal current": (
                anode,
                source_admission.anode_contact_current_density_a_per_m2,
            ),
            "cathode terminal current": (
                cathode,
                source_admission.cathode_contact_current_density_a_per_m2,
            ),
            "axis current density": (
                _finite(
                    source["axis_current_density_a_per_m2"],
                    "reported axis current density",
                ),
                source_admission.axis_current_density_a_per_m2,
            ),
            "cycle current": (
                _finite(source["cycle_current_a"], "reported cycle current"),
                source_admission.cycle_current_a,
            ),
            "terminal balance": (
                _finite(
                    source["diagnostics"]["terminal_balance_relative"],
                    "reported terminal balance",
                ),
                source_admission.terminal_balance_relative,
            ),
            "current uniformity": (
                _finite(
                    source["diagnostics"]["current_uniformity_relative"],
                    "reported current uniformity",
                ),
                source_admission.current_uniformity_relative,
            ),
            "transverse current component": (
                _finite(
                    source["diagnostics"]["transverse_component_relative"],
                    "reported transverse current component",
                ),
                source_admission.transverse_component_relative,
            ),
        }
        for label, (reported, admitted) in admitted_values.items():
            if reported != admitted:
                raise CurrentTransferContractError(
                    f"physical report {label} differs from the admitted source state"
                )
        if (
            source["state_analysis_chunk"]["sha256"]
            != source_admission.state_analysis_chunk_sha256
        ):
            raise CurrentTransferContractError(
                "physical report analysis chunk differs from the admitted source state"
            )

    interface_values = {
        item["interface_id"]: item["forward_integrated_current_a"]
        for item in report["interface_fluxes"]
    }
    if len(interface_values) != len(report["interface_fluxes"]):
        raise CurrentTransferContractError("physical report repeats an interface id")
    compatibility = report["compatibility"]
    metrics = validate_interface_flux_evidence(
        contract,
        interface_fluxes_a=interface_values,
        cycle_current_a=source["cycle_current_a"],
        exterior_normal_flux_a=compatibility["exterior_normal_flux_a"],
        integrated_volume_divergence_a=compatibility["integrated_volume_divergence_a"],
        net_compatibility_residual_a=compatibility["net_compatibility_residual_a"],
        unit=compatibility["unit"],
    )
    denominator = max(
        abs(source["cycle_current_a"]),
        contract["acceptance"]["minimum_nonzero_current_a"],
    )
    for item in report["interface_fluxes"]:
        recomputed = (
            abs(item["forward_integrated_current_a"] - source["cycle_current_a"])
            / denominator
        )
        if not math.isclose(
            item["relative_error"], recomputed, rel_tol=1e-12, abs_tol=1e-30
        ):
            raise CurrentTransferContractError(
                f"interface {item['interface_id']} reports a stale relative error"
            )

    tags = (
        (report["mesh"]["region_physical_tags"], contract["geometry"]["regions"]),
        (
            report["mesh"]["interface_physical_tags"],
            contract["topology"]["interfaces"],
        ),
    )
    for tag_map, entities in tags:
        expected_ids = {entity["id"] for entity in entities}
        if set(tag_map) != expected_ids:
            raise CurrentTransferContractError("Gmsh physical-tag identity mismatch")
        values = list(tag_map.values())
        if any(
            isinstance(value, bool) or not isinstance(value, int) or value <= 0
            for value in values
        ):
            raise CurrentTransferContractError(
                "Gmsh physical tags must be positive integers"
            )
        if len(set(values)) != len(values):
            raise CurrentTransferContractError("Gmsh physical tags must be unique")

    gate_by_id = {gate["id"]: gate for gate in report["gates"]}
    if len(gate_by_id) != len(report["gates"]):
        raise CurrentTransferContractError("physical report gate ids must be unique")
    diagnostics = source["diagnostics"]
    required_gates = {
        "source-terminal-balance-relative": (
            diagnostics["terminal_balance_relative"],
            "source_terminal_balance_relative",
        ),
        "source-current-uniformity-relative": (
            diagnostics["current_uniformity_relative"],
            "source_current_uniformity_relative",
        ),
        "source-transverse-component-relative": (
            diagnostics["transverse_component_relative"],
            "source_transverse_component_relative",
        ),
        "interface-current-max-relative-error": (
            metrics["maximum_interface_current_relative_error"],
            "interface_current_relative_error",
        ),
        "exterior-flux-relative-error": (
            metrics["exterior_flux_relative_error"],
            "exterior_flux_relative_error",
        ),
        "weak-divergence-relative-error": (
            compatibility["weak_divergence_relative_error"],
            "weak_divergence_relative_error",
        ),
        "mixed-linear-relative-residual": (
            report["transfer"]["relative_residual"],
            "mixed_linear_relative_residual",
        ),
    }
    for gate_id, (observed, threshold_key) in required_gates.items():
        gate = gate_by_id.get(gate_id)
        if gate is None:
            raise CurrentTransferContractError(f"physical report lacks gate {gate_id}")
        if gate["comparison"] != "<=":
            raise CurrentTransferContractError(
                f"physical report gate {gate_id} changed"
            )
        threshold = contract["acceptance"][threshold_key]
        if gate["threshold"] != threshold or not math.isclose(
            gate["observed"], observed, rel_tol=1e-12, abs_tol=1e-30
        ):
            raise CurrentTransferContractError(
                f"physical report gate {gate_id} does not reproduce its diagnostic"
            )
        if gate["passed"] != (observed <= threshold):
            raise CurrentTransferContractError(
                f"physical report gate {gate_id} has an inconsistent status"
            )
    if report["current_field"]["basis_order"] != report["transfer"]["order"]:
        raise CurrentTransferContractError("current-field and MFEM basis orders differ")
    if (
        report["current_field"]["topology_reference"] != "mesh.artifact"
        or report["current_field"]["topology_sha256"]
        != report["mesh"]["artifact"]["sha256"]
    ):
        raise CurrentTransferContractError(
            "current-field topology is not bound to the exact accepted transfer mesh"
        )
    return metrics


def _require_source_identity(contract: dict[str, Any], index: dict[str, Any]) -> None:
    policy = contract["source_policy"]
    if index.get("schema_version") != policy["schema_version"]:
        raise CurrentTransferContractError(
            "direct-3D source schema version is not admitted"
        )
    if index.get("benchmark", {}).get("id") != policy["benchmark_id"]:
        raise CurrentTransferContractError("wrong semiconductor benchmark source")
    validation = index.get("validation", {})
    if validation.get("status") != policy["validation_status"]:
        raise CurrentTransferContractError("direct-3D source is not accepted")
    if validation.get("claim_level") != policy["claim_level"]:
        raise CurrentTransferContractError("direct-3D source has the wrong claim level")
    if not validation.get("report_path") or not _SHA256_RE.fullmatch(
        str(validation.get("report_sha256", ""))
    ):
        raise CurrentTransferContractError(
            "accepted direct-3D source lacks a content-addressed validation report"
        )
    gates = validation.get("gates", [])
    if not gates or any(gate.get("passed") is not True for gate in gates):
        raise CurrentTransferContractError(
            "accepted direct-3D source does not carry an all-passing gate list"
        )
    mesh = index.get("mesh", {})
    if mesh.get("dimension") != policy["dimension"]:
        raise CurrentTransferContractError(
            "semiconductor source is not a direct 3D mesh"
        )
    if mesh.get("coordinate_unit") != policy["coordinate_unit"]:
        raise CurrentTransferContractError(
            "semiconductor source coordinates are not SI metres"
        )
    if not mesh.get("render_geometry", {}).get("analysis_values_authoritative", False):
        raise CurrentTransferContractError("render values cannot be a transfer source")


def _verify_source_report(index_path: Path, index: dict[str, Any]) -> None:
    validation = index["validation"]
    relative = Path(validation["report_path"])
    if relative.is_absolute():
        raise CurrentTransferContractError("validation report path must be relative")
    report_path = (index_path.parent / relative).resolve()
    artifact_root = index_path.parent.parent.resolve()
    try:
        report_path.relative_to(artifact_root)
    except ValueError as error:
        raise CurrentTransferContractError(
            "validation report escapes the source artifact root"
        ) from error
    if not report_path.is_file():
        raise CurrentTransferContractError("direct-3D validation report is absent")
    if _sha256_file(report_path) != validation["report_sha256"]:
        raise CurrentTransferContractError("direct-3D validation report hash mismatch")
    report = load_json(report_path)
    if report.get("status") != "accepted" or report.get("claim_level") != (
        "mesh-refined-3d-symmetry"
    ):
        raise CurrentTransferContractError(
            "direct-3D validation report does not carry the accepted claim"
        )


def _derive_admission(
    contract: dict[str, Any],
    index: dict[str, Any],
    index_path: Path,
    digest: str,
    state_id: str,
) -> Direct3DAdmission:
    policy = contract["source_policy"]
    if state_id not in policy["allowed_state_ids"] or state_id == "equilibrium":
        raise CurrentTransferContractError(
            "state is outside the admitted non-equilibrium set"
        )
    state = next((item for item in index["states"] if item.get("id") == state_id), None)
    if state is None:
        raise CurrentTransferContractError("selected direct-3D state is absent")
    field = state.get("fields", {}).get(policy["required_field"]["key"], {})
    required_field = policy["required_field"]
    observed_field = {
        "association": field.get("association"),
        "topology_reference": field.get("topology_reference"),
        "component_names": field.get("component_names"),
        "unit": field.get("unit"),
        "basis_order": field.get("basis_order"),
        "analysis_dtype": field.get("analysis", {}).get("dtype"),
    }
    expected_field = {
        key: required_field[key]
        for key in (
            "association",
            "topology_reference",
            "component_names",
            "unit",
            "basis_order",
            "analysis_dtype",
        )
    }
    if observed_field != expected_field:
        raise CurrentTransferContractError(
            "direct-3D total conventional-current metadata does not match the "
            "SI contract"
        )

    terminals = state.get("terminals", {})
    try:
        anode = terminals["anode"]
        cathode = terminals["cathode"]
    except KeyError as error:
        raise CurrentTransferContractError(
            "direct-3D terminal current is incomplete"
        ) from error
    if (
        anode.get("outward_normal_sign") != -1
        or cathode.get("outward_normal_sign") != 1
    ):
        raise CurrentTransferContractError("terminal face orientation changed")
    for name, terminal in (("anode", anode), ("cathode", cathode)):
        electron = _finite(
            terminal.get("electron_current_density_a_per_m2"),
            f"{name} electron current density",
        )
        hole = _finite(
            terminal.get("hole_current_density_a_per_m2"),
            f"{name} hole current density",
        )
        total = _finite(
            terminal.get("total_current_density_a_per_m2"),
            f"{name} total current density",
        )
        if not math.isclose(total, electron + hole, rel_tol=1e-12, abs_tol=1e-30):
            raise CurrentTransferContractError(
                f"{name} total conventional current is not Jn+Jp"
            )

    anode_total = float(anode["total_current_density_a_per_m2"])
    cathode_total = float(cathode["total_current_density_a_per_m2"])
    diagnostics = state.get("diagnostics", {})
    admitted_diagnostics: dict[str, float] = {}
    threshold_pairs = (
        (
            policy["required_diagnostics"]["terminal_balance_key"],
            "source_terminal_balance_relative",
        ),
        (
            policy["required_diagnostics"]["current_uniformity_key"],
            "source_current_uniformity_relative",
        ),
        (
            policy["required_diagnostics"]["transverse_component_key"],
            "source_transverse_component_relative",
        ),
    )
    for diagnostic_key, threshold_key in threshold_pairs:
        observed = _finite(diagnostics.get(diagnostic_key), diagnostic_key)
        if observed > contract["acceptance"][threshold_key]:
            raise CurrentTransferContractError(
                f"direct-3D diagnostic {diagnostic_key} exceeds the transfer bound"
            )
        admitted_diagnostics[diagnostic_key] = observed

    area = contract["geometry"]["conductor_cross_section"]["area_m2"]
    axis_current_density = (anode_total - cathode_total) / 2.0
    cycle_current = axis_current_density * area
    if abs(cycle_current) < contract["acceptance"]["minimum_nonzero_current_a"]:
        raise CurrentTransferContractError(
            "selected direct-3D current is numerically zero"
        )
    analysis_chunk = state["analysis_chunk"]
    return Direct3DAdmission(
        index_path=index_path,
        index_sha256=digest,
        state_id=state_id,
        anode_contact_current_density_a_per_m2=anode_total,
        cathode_contact_current_density_a_per_m2=cathode_total,
        axis_current_density_a_per_m2=axis_current_density,
        cycle_current_a=cycle_current,
        terminal_balance_relative=admitted_diagnostics["terminal_balance_relative"],
        current_uniformity_relative=admitted_diagnostics["current_uniformity"],
        transverse_component_relative=admitted_diagnostics[
            "transverse_vector_component_relative"
        ],
        state_analysis_chunk_path=analysis_chunk["path"],
        state_analysis_chunk_sha256=analysis_chunk["sha256"],
    )


def admit_direct_3d_state(
    contract: dict[str, Any],
    *,
    validated_index: dict[str, Any],
    index_path: Path,
    index_sha256: str,
    state_id: str,
) -> Direct3DAdmission:
    """Derive the transfer source from an already fully validated 3D index.

    This is the shared state-binding seam for downstream composition.  The caller
    remains responsible for full chunk/hash validation before invoking it; source
    identity, accepted status, field metadata, terminal signs, diagnostics, and the
    SI current mapping are rechecked here.
    """
    if not _SHA256_RE.fullmatch(index_sha256):
        raise CurrentTransferContractError("a lowercase runtime sha256 is required")
    _require_source_identity(contract, validated_index)
    return _derive_admission(
        contract,
        validated_index,
        index_path,
        index_sha256,
        state_id,
    )


def admit_direct_3d_source(
    contract: dict[str, Any],
    *,
    index_path: Path,
    expected_sha256: str,
    state_id: str,
) -> Direct3DAdmission:
    """Admit a fully validated, content-addressed direct-3D source artifact.

    No fallback to the 1D/2D bundles or the synthetic control is permitted here.
    The complete scalable bundle validator rechecks schema, chunks, ranges, hashes,
    finite values, and field cardinalities before the scalar symmetry mapping is
    derived.
    """
    if not _SHA256_RE.fullmatch(expected_sha256):
        raise CurrentTransferContractError("a lowercase runtime sha256 is required")
    if not index_path.is_file():
        raise CurrentTransferContractError(
            "accepted direct-3D source artifact is absent"
        )
    digest = _sha256_file(index_path)
    if digest != expected_sha256:
        raise CurrentTransferContractError("direct-3D source index hash mismatch")
    index = load_json(index_path)
    _require_source_identity(contract, index)
    _verify_source_report(index_path, index)

    # Import here to keep this evidence validator independent of bundle generation.
    from .scalable_bundle import validate_bundle_index

    try:
        validated = validate_bundle_index(index_path, require_accepted=True)
    except Exception as error:
        raise CurrentTransferContractError(
            "direct-3D source failed full schema/chunk validation"
        ) from error
    _require_source_identity(contract, validated)
    _verify_source_report(index_path, validated)
    return admit_direct_3d_state(
        contract,
        validated_index=validated,
        index_path=index_path,
        index_sha256=digest,
        state_id=state_id,
    )
