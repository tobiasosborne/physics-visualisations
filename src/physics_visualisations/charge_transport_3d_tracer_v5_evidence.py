"""Seal and independently validate the bounded ChargeTransport direct-3D v5 tracer."""

from __future__ import annotations

import argparse
import math
import re
import shutil
import sys
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator

from .charge_transport_3d_equilibrium_v4_evidence import (
    validate_screen as validate_v4_screen,
)
from .io import json_bytes, load_json, sha256_bytes

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_BENCHMARK = (
    ROOT / "benchmarks" / "pn-junction-charge-transport-3d-tracer-v5.json"
)
DEFAULT_RUN_DIR = ROOT / "runs" / "2026-07-18-charge-transport-3d-tracer-v5-screen"
DEFAULT_REPORT = DEFAULT_RUN_DIR / "report.json"
BENCHMARK_SCHEMA = (
    ROOT / "schemas" / "benchmark-charge-transport-3d-tracer-v5.schema.json"
)
RESULT_SCHEMA = ROOT / "schemas" / "result-charge-transport-3d-tracer-v5.schema.json"
REPORT_SCHEMA = ROOT / "schemas" / "report-charge-transport-3d-tracer-v5.schema.json"
FLOAT64_MIN_NORMAL = sys.float_info.min


class ChargeTransport3DV5EvidenceError(RuntimeError):
    """Raised when v5 evidence violates its preregistered contract."""


def _sha256(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def _safe_path(root: Path, relative: str) -> Path:
    path = (root / relative).resolve()
    if not path.is_relative_to(root.resolve()):
        raise ChargeTransport3DV5EvidenceError(f"path escapes root: {relative}")
    return path


def _path_hash(
    path: Path, root: Path, *, include_length: bool = False
) -> dict[str, Any]:
    evidence: dict[str, Any] = {
        "path": str(path.relative_to(root)),
        "sha256": _sha256(path),
    }
    if include_length:
        evidence["byte_length"] = path.stat().st_size
    return evidence


def _validate_schema(value: dict[str, Any], schema_path: Path) -> None:
    schema = load_json(schema_path)
    Draft202012Validator.check_schema(schema)
    errors = sorted(
        Draft202012Validator(schema).iter_errors(value),
        key=lambda error: list(error.absolute_path),
    )
    if errors:
        error = errors[0]
        location = ".".join(str(item) for item in error.absolute_path) or "<root>"
        raise ChargeTransport3DV5EvidenceError(
            f"schema violation at {location}: {error.message}"
        )


def _verify_repo_hash(evidence: dict[str, Any]) -> Path:
    path = _safe_path(ROOT, evidence["path"])
    if not path.is_file() or _sha256(path) != evidence["sha256"]:
        raise ChargeTransport3DV5EvidenceError(
            f"repository hash mismatch: {evidence['path']}"
        )
    if "byte_length" in evidence and path.stat().st_size != evidence["byte_length"]:
        raise ChargeTransport3DV5EvidenceError(
            f"repository byte length mismatch: {evidence['path']}"
        )
    return path


def _copy_fresh(source: Path, destination: Path) -> None:
    if destination.exists():
        raise ChargeTransport3DV5EvidenceError(
            f"refusing to overwrite sealed input: {destination}"
        )
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(f".{destination.name}.seal-tmp")
    if temporary.exists():
        raise ChargeTransport3DV5EvidenceError(
            f"stale seal temporary exists: {temporary}"
        )
    shutil.copyfile(source, temporary)
    temporary.replace(destination)


def _write_fresh(path: Path, value: Any) -> None:
    if path.exists():
        raise ChargeTransport3DV5EvidenceError(
            f"refusing to overwrite sealed output: {path}"
        )
    temporary = path.with_name(f".{path.name}.seal-tmp")
    if temporary.exists():
        raise ChargeTransport3DV5EvidenceError(
            f"stale seal temporary exists: {temporary}"
        )
    temporary.write_bytes(json_bytes(value))
    temporary.replace(path)


def _parse_time_log(stderr_text: str) -> tuple[int, float, int | None]:
    exit_matches = re.findall(r"^\s*Exit status:\s*(\d+)\s*$", stderr_text, re.M)
    elapsed_matches = re.findall(
        r"^\s*Elapsed \(wall clock\) time \(h:mm:ss or m:ss\):\s*([^\s]+)\s*$",
        stderr_text,
        re.M,
    )
    rss_matches = re.findall(
        r"^\s*Maximum resident set size \(kbytes\):\s*(\d+)\s*$",
        stderr_text,
        re.M,
    )
    if len(exit_matches) != 1 or len(elapsed_matches) != 1:
        raise ChargeTransport3DV5EvidenceError(
            "solver stderr must contain exactly one GNU time exit and elapsed record"
        )
    fields = elapsed_matches[0].split(":")
    if len(fields) == 2:
        elapsed = 60.0 * int(fields[0]) + float(fields[1])
    elif len(fields) == 3:
        elapsed = 3600.0 * int(fields[0]) + 60.0 * int(fields[1]) + float(fields[2])
    else:
        raise ChargeTransport3DV5EvidenceError("unrecognised GNU time elapsed value")
    rss_kib = int(rss_matches[0]) if len(rss_matches) == 1 else None
    return int(exit_matches[0]), elapsed, rss_kib


def _validate_contract(contract: dict[str, Any]) -> None:
    _validate_schema(contract, BENCHMARK_SCHEMA)
    _verify_repo_hash(contract["base_benchmark"])
    predecessor = contract["predecessor_v4"]
    predecessor_benchmark = _verify_repo_hash(predecessor["benchmark"])
    predecessor_report = _verify_repo_hash(predecessor["report"])
    _verify_repo_hash(predecessor["checksums"])
    retained = validate_v4_screen(predecessor_benchmark, predecessor_report)
    if retained["status"] != predecessor["required_status"]:
        raise ChargeTransport3DV5EvidenceError("v4 predecessor status changed")

    environment = contract["environment"]
    _verify_repo_hash(
        {"path": environment["project_path"], "sha256": environment["project_sha256"]}
    )
    _verify_repo_hash(
        {
            "path": environment["manifest_path"],
            "sha256": environment["manifest_sha256"],
        }
    )
    for evidence in contract["source_evidence"].values():
        _verify_repo_hash(evidence)
    for evidence in contract["schemas"].values():
        _verify_repo_hash(evidence)
    for name in ("inherited_support", "support", "runner", "validator"):
        _verify_repo_hash(contract["integration_mechanics"][name])

    v4 = load_json(predecessor_benchmark)
    if (
        contract["geometry"] != v4["geometry"]
        or contract["mesh"] != v4["mesh"]
        or contract["environment"] != v4["environment"]
    ):
        raise ChargeTransport3DV5EvidenceError("v4 physical or mesh policy changed")
    v5_control = dict(contract["solver_control"])
    if v5_control.pop("forward_continuation_step_v") != 0.1:
        raise ChargeTransport3DV5EvidenceError("forward continuation changed")
    if v5_control != v4["solver_control"]:
        raise ChargeTransport3DV5EvidenceError("v4 solver control changed")

    sampling = contract["oracles"]["sampling"]
    if sampling != {
        "states": ["equilibrium", "forward-0p1V"],
        "direct3d_samples": (
            "all 68 raw transverse nodes at the 17 exact direct-3D x coordinates"
        ),
        "oracle_interpolation": (
            "piecewise-linear potential and piecewise-linear log10 carrier density in x"
        ),
        "potential_gauge": "native shared ohmic-contact gauge; no fitted offset",
        "carrier_comparison": (
            "maximum absolute log10 density difference over electrons and holes"
        ),
        "current_comparison": (
            "symmetric relative error of signed forward terminal current density"
        ),
        "denominator": "max(abs(direct3d),abs(oracle),floatmin(Float64))",
    }:
        raise ChargeTransport3DV5EvidenceError("oracle sampling policy changed")
    _verify_repo_hash(contract["oracles"]["devsim_1d"]["field_bundle"])
    two_d = contract["oracles"]["devsim_2d"]
    source_bundle = _verify_repo_hash(two_d["source_bundle"])
    fixture_path = _verify_repo_hash(two_d["fixture"])
    _verify_repo_hash(two_d["derivation_script"])
    validation_path = _verify_repo_hash(two_d["validation_report"])
    validation = load_json(validation_path)
    if validation["status"] != two_d["required_status"]:
        raise ChargeTransport3DV5EvidenceError("DEVSIM 2D status changed")
    required_gates = set(two_d["required_bridge_gates"])
    bridge = {
        gate["id"]: gate for gate in validation["gates"] if gate["id"] in required_gates
    }
    if set(bridge) != required_gates or not all(
        gate["passed"] for gate in bridge.values()
    ):
        raise ChargeTransport3DV5EvidenceError("DEVSIM 2D bridge gates changed")
    fixture = load_json(fixture_path)
    if fixture["source_bundle"] != two_d[
        "source_bundle"
    ] or source_bundle != _safe_path(ROOT, fixture["source_bundle"]["path"]):
        raise ChargeTransport3DV5EvidenceError("DEVSIM 2D fixture provenance changed")


def _validate_boundary(contract: dict[str, Any], audit: dict[str, Any]) -> None:
    mesh = contract["mesh"]
    if (
        not audit["passed"]
        or audit["node_count"] != mesh["expected_node_count"]
        or audit["cell_count"] != mesh["expected_cell_count"]
        or audit["boundary_region_inventory"]
        != mesh["expected_boundary_region_inventory"]
        or audit["zero_region_face_count"] != 0
        or audit["sidewall_region"] != mesh["sidewall_region"]
        or audit["sidewall_face_count"] != mesh["expected_sidewall_face_count"]
    ):
        raise ChargeTransport3DV5EvidenceError("3D boundary audit changed")
    for name, region in (("anode", 1), ("cathode", 2)):
        contact = audit["contacts"][name]
        if (
            not contact["passed"]
            or contact["region"] != region
            or contact["face_count"] != mesh["expected_contact_face_count_each"]
            or contact["node_count"] != mesh["expected_contact_node_count_each"]
            or contact["maximum_x_error_m"] != 0.0
        ):
            raise ChargeTransport3DV5EvidenceError(f"{name} contact audit changed")


def _validate_system_checkpoint(
    contract: dict[str, Any], checkpoint: dict[str, Any], benchmark_sha256: str
) -> None:
    if (
        checkpoint.get("schema_version") != "charge-transport-direct3d-checkpoint/v5"
        or checkpoint.get("stage") != "system-built"
        or checkpoint.get("benchmark_sha256") != benchmark_sha256
        or checkpoint.get("base_benchmark_sha256")
        != contract["base_benchmark"]["sha256"]
        or checkpoint.get("mesh_owner") != contract["mesh"]["owner"]
        or checkpoint.get("custom_connectivity")
        or not checkpoint.get("equation_system_created")
        or checkpoint.get("pde_solve_started")
        or checkpoint.get("boundary_type_inventory")
        != ["OhmicContact", "OhmicContact", "InterfaceNone"]
    ):
        raise ChargeTransport3DV5EvidenceError("system checkpoint changed")
    _validate_boundary(contract, checkpoint["boundary_audit"])


def _close(left: float, right: float, tolerance: float = 1.0e-13) -> bool:
    return math.isclose(left, right, rel_tol=tolerance, abs_tol=1.0e-300)


def _validate_result(
    contract: dict[str, Any], result_path: Path, benchmark_sha256: str
) -> dict[str, Any]:
    result = load_json(result_path)
    _validate_schema(result, RESULT_SCHEMA)
    if (
        result["benchmark_sha256"] != benchmark_sha256
        or result["base_benchmark_sha256"] != contract["base_benchmark"]["sha256"]
        or result["mesh_owner"] != contract["mesh"]["owner"]
    ):
        raise ChargeTransport3DV5EvidenceError("raw result identity changed")
    _validate_boundary(contract, result["boundary_audit"])
    area = contract["geometry"]["width_m"] * contract["geometry"]["depth_m"]
    base = load_json(_verify_repo_hash(contract["base_benchmark"]))
    intrinsic_density = base["material"]["intrinsic_carrier_density_per_m3"]
    if result["current_unit_policy"]["area_m2"] != area:
        raise ChargeTransport3DV5EvidenceError("cross-section area changed")
    expected_x = [contract["geometry"]["length_m"] * index / 16 for index in range(17)]
    expected_cuts = [
        0.5 * (expected_x[index] + expected_x[index + 1]) for index in range(16)
    ]
    for state in result["states"]:
        fields = state["fields"]
        raw = state["raw_nodes"]
        if not all(
            _close(left, right)
            for left, right in zip(fields["x_m"], expected_x, strict=True)
        ):
            raise ChargeTransport3DV5EvidenceError("direct-3D x samples changed")
        if not all(
            _close(left, right)
            for left, right in zip(
                state["sections"]["cut_x_m"], expected_cuts, strict=True
            )
        ):
            raise ChargeTransport3DV5EvidenceError("direct-3D cut samples changed")
        numeric_values = [
            state["terminal"]["current_a"],
            state["terminal"]["current_density_a_per_m2"],
            *fields["potential_v"],
            *fields["electron_density_per_m3"],
            *fields["hole_density_per_m3"],
            *raw["potential_v"],
            *raw["electron_density_per_m3"],
            *raw["hole_density_per_m3"],
        ]
        for values in state["sections"].values():
            numeric_values.extend(values)
        if not all(math.isfinite(value) for value in numeric_values):
            raise ChargeTransport3DV5EvidenceError("non-finite raw result value")
        coordinate_inventory = {
            (x, y, z)
            for x in expected_x
            for y in (0.0, contract["geometry"]["width_m"])
            for z in (0.0, contract["geometry"]["depth_m"])
        }
        if {
            tuple(coordinate) for coordinate in raw["coordinates_m"]
        } != coordinate_inventory:
            raise ChargeTransport3DV5EvidenceError(
                "raw node coordinate inventory changed"
            )
        by_x: dict[float, list[int]] = {x: [] for x in expected_x}
        for index, coordinate in enumerate(raw["coordinates_m"]):
            by_x[coordinate[0]].append(index)
        for name in ("potential_v", "electron_density_per_m3", "hole_density_per_m3"):
            recomputed = [
                sum(raw[name][index] for index in by_x[x]) / len(by_x[x])
                for x in expected_x
            ]
            if not all(
                _close(left, right)
                for left, right in zip(recomputed, fields[name], strict=True)
            ):
                raise ChargeTransport3DV5EvidenceError(
                    f"arithmetic plane profile changed: {name}"
                )
        sections = state["sections"]
        for electron, hole, total in zip(
            sections["electron_current_a"],
            sections["hole_current_a"],
            sections["total_current_a"],
            strict=True,
        ):
            if not _close(electron + hole, total):
                raise ChargeTransport3DV5EvidenceError("section carrier sum changed")
        for raw_name, density_name in (
            ("electron_current_a", "electron_current_density_a_per_m2"),
            ("hole_current_a", "hole_current_density_a_per_m2"),
            ("total_current_a", "total_current_density_a_per_m2"),
        ):
            if not all(
                _close(raw / area, density)
                for raw, density in zip(
                    sections[raw_name], sections[density_name], strict=True
                )
            ):
                raise ChargeTransport3DV5EvidenceError(
                    "section area conversion changed"
                )
        if not _close(
            state["terminal"]["current_a"] / area,
            state["terminal"]["current_density_a_per_m2"],
        ):
            raise ChargeTransport3DV5EvidenceError("terminal area conversion changed")
        scale = max(
            max(abs(value) for value in sections["total_current_a"]),
            abs(state["terminal"]["current_a"]),
            FLOAT64_MIN_NORMAL,
        )
        residual = state["diagnostics"]["assembled_total_carrier_residual"]
        expected_interior = [
            index + 1
            for index, coordinate in enumerate(raw["coordinates_m"])
            if 0.0 < coordinate[0] < contract["geometry"]["length_m"]
        ]
        if residual["interior_node_indices_1based"] != expected_interior:
            raise ChargeTransport3DV5EvidenceError("residual node inventory changed")
        imbalance = residual["interior_total_carrier_imbalance_a"]
        maximum_imbalance = max(abs(value) for value in imbalance)
        if (
            not _close(residual["integrated_current_scale_a"], scale)
            or not _close(
                residual["maximum_interior_total_carrier_imbalance_a"],
                maximum_imbalance,
            )
            or not _close(
                maximum_imbalance / scale,
                residual["maximum_relative_to_integrated_current"],
            )
        ):
            raise ChargeTransport3DV5EvidenceError("residual normalization changed")
        diagnostics = state["diagnostics"]
        recomputed_diagnostics = {
            "minimum_electron_density_per_m3": min(raw["electron_density_per_m3"]),
            "minimum_hole_density_per_m3": min(raw["hole_density_per_m3"]),
            "mass_action_max_abs_log_error": max(
                abs(math.log(electron * hole / intrinsic_density**2))
                for electron, hole in zip(
                    raw["electron_density_per_m3"],
                    raw["hole_density_per_m3"],
                    strict=True,
                )
            ),
            "transverse_potential_spread_v": max(
                max(raw["potential_v"][index] for index in by_x[x])
                - min(raw["potential_v"][index] for index in by_x[x])
                for x in expected_x
            ),
            "transverse_electron_spread_decades": max(
                max(
                    math.log10(raw["electron_density_per_m3"][index])
                    for index in by_x[x]
                )
                - min(
                    math.log10(raw["electron_density_per_m3"][index])
                    for index in by_x[x]
                )
                for x in expected_x
            ),
            "transverse_hole_spread_decades": max(
                max(math.log10(raw["hole_density_per_m3"][index]) for index in by_x[x])
                - min(
                    math.log10(raw["hole_density_per_m3"][index]) for index in by_x[x]
                )
                for x in expected_x
            ),
            "section_current_uniformity_relative": (
                max(sections["total_current_a"]) - min(sections["total_current_a"])
            )
            / scale,
            "terminal_to_worst_section_relative": max(
                abs(state["terminal"]["current_a"] - value)
                for value in sections["total_current_a"]
            )
            / scale,
            "potential_drop_left_minus_right_v": fields["potential_v"][0]
            - fields["potential_v"][-1],
        }
        for name, value in recomputed_diagnostics.items():
            if not _close(value, diagnostics[name]):
                raise ChargeTransport3DV5EvidenceError(
                    f"runner diagnostic changed: {name}"
                )
    return result


def _interpolate(x: list[float], values: list[float], sample: float) -> float:
    if sample <= x[0]:
        return values[0]
    if sample >= x[-1]:
        return values[-1]
    upper = next(index for index, value in enumerate(x) if value >= sample)
    lower = upper - 1
    weight = (sample - x[lower]) / (x[upper] - x[lower])
    return values[lower] + weight * (values[upper] - values[lower])


def _devsim_1d_metrics(
    contract: dict[str, Any], result: dict[str, Any]
) -> dict[str, float]:
    bundle = load_json(
        _verify_repo_hash(contract["oracles"]["devsim_1d"]["field_bundle"])
    )
    oracle_x = [node[0] for node in bundle["mesh"]["nodes"]]
    oracle_states = {state["id"]: state for state in bundle["states"]}
    potential_error = 0.0
    carrier_error = 0.0
    for direct in result["states"]:
        oracle = oracle_states[direct["id"]]
        direct_raw = direct["raw_nodes"]
        direct_x = [coordinate[0] for coordinate in direct_raw["coordinates_m"]]
        for direct_value, sample in zip(
            direct_raw["potential_v"], direct_x, strict=True
        ):
            oracle_value = _interpolate(
                oracle_x, oracle["fields"]["potential"]["values"], sample
            )
            potential_error = max(potential_error, abs(direct_value - oracle_value))
        for direct_name, oracle_name in (
            ("electron_density_per_m3", "electron_density"),
            ("hole_density_per_m3", "hole_density"),
        ):
            oracle_log_values = [
                math.log10(value) for value in oracle["fields"][oracle_name]["values"]
            ]
            for direct_value, sample in zip(
                direct_raw[direct_name], direct_x, strict=True
            ):
                oracle_log_value = _interpolate(oracle_x, oracle_log_values, sample)
                carrier_error = max(
                    carrier_error,
                    abs(math.log10(direct_value) - oracle_log_value),
                )
    direct_forward = result["states"][1]["terminal"]["current_density_a_per_m2"]
    oracle_forward = oracle_states["forward-0p1V"]["terminals"]["anode"][
        "total_current_density_a_per_m2"
    ]
    current_error = abs(direct_forward - oracle_forward) / max(
        abs(direct_forward),
        abs(oracle_forward),
        FLOAT64_MIN_NORMAL,
    )
    return {
        "devsim_1d_potential_max_abs_v": potential_error,
        "devsim_1d_carrier_max_abs_decades": carrier_error,
        "devsim_1d_forward_current_relative": current_error,
    }


def _devsim_2d_metrics(
    contract: dict[str, Any], result: dict[str, Any]
) -> dict[str, float]:
    fixture = load_json(_verify_repo_hash(contract["oracles"]["devsim_2d"]["fixture"]))
    oracle_x = fixture["sampling"]["x_m"]
    oracle_states = {state["id"]: state for state in fixture["states"]}
    index_by_x = {x: index for index, x in enumerate(oracle_x)}
    potential_error = 0.0
    carrier_error = 0.0
    for direct in result["states"]:
        oracle = oracle_states[direct["id"]]
        raw = direct["raw_nodes"]
        for node_index, coordinate in enumerate(raw["coordinates_m"]):
            oracle_index = index_by_x[coordinate[0]]
            potential_error = max(
                potential_error,
                abs(
                    raw["potential_v"][node_index] - oracle["potential_v"][oracle_index]
                ),
            )
            for name in ("electron_density_per_m3", "hole_density_per_m3"):
                carrier_error = max(
                    carrier_error,
                    abs(
                        math.log10(raw[name][node_index])
                        - math.log10(oracle[name][oracle_index])
                    ),
                )
    direct_forward = result["states"][1]["terminal"]["current_density_a_per_m2"]
    oracle_forward = oracle_states["forward-0p1V"]["terminal_current_density_a_per_m2"]
    current_error = abs(direct_forward - oracle_forward) / max(
        abs(direct_forward),
        abs(oracle_forward),
        FLOAT64_MIN_NORMAL,
    )
    return {
        "devsim_2d_potential_max_abs_v": potential_error,
        "devsim_2d_carrier_max_abs_decades": carrier_error,
        "devsim_2d_forward_current_relative": current_error,
    }


def _unit_roundtrip_error(result: dict[str, Any]) -> float:
    error = 0.0
    for state in result["states"]:
        area = state["cross_section_area_m2"]
        terminal = state["terminal"]
        error = max(
            error,
            abs(terminal["current_density_a_per_m2"] * area - terminal["current_a"])
            / max(abs(terminal["current_a"]), FLOAT64_MIN_NORMAL),
        )
        sections = state["sections"]
        for raw_name, density_name in (
            ("electron_current_a", "electron_current_density_a_per_m2"),
            ("hole_current_a", "hole_current_density_a_per_m2"),
            ("total_current_a", "total_current_density_a_per_m2"),
        ):
            for raw, density in zip(
                sections[raw_name], sections[density_name], strict=True
            ):
                error = max(
                    error,
                    abs(density * area - raw) / max(abs(raw), FLOAT64_MIN_NORMAL),
                )
    return error


def _measure(contract: dict[str, Any], result: dict[str, Any]) -> dict[str, float]:
    equilibrium, forward = result["states"]
    benchmark = load_json(_verify_repo_hash(contract["base_benchmark"]))
    material = benchmark["material"]
    doping = benchmark["doping"]
    thermal_voltage = (
        material["boltzmann_constant_j_per_k"]
        * material["temperature_k"]
        / material["elementary_charge_c"]
    )
    expected_built_in = thermal_voltage * math.log(
        doping["acceptor_density_per_m3"]
        * doping["donor_density_per_m3"]
        / material["intrinsic_carrier_density_per_m3"] ** 2
    )
    values = {
        "boundary_audit": float(result["boundary_audit"]["passed"]),
        "finite_active_unknown_count": float(
            sum(state["finite_active_unknown_count"] for state in result["states"])
        ),
        "current_unit_roundtrip_relative": _unit_roundtrip_error(result),
        "minimum_carrier_density_per_m3": min(
            state["diagnostics"][name]
            for state in result["states"]
            for name in (
                "minimum_electron_density_per_m3",
                "minimum_hole_density_per_m3",
            )
        ),
        "equilibrium_mass_action_max_abs_log_error": equilibrium["diagnostics"][
            "mass_action_max_abs_log_error"
        ],
        "equilibrium_built_in_potential_abs_error_v": abs(
            abs(equilibrium["diagnostics"]["potential_drop_left_minus_right_v"])
            - expected_built_in
        ),
        "equilibrium_current_density_abs_a_per_m2": max(
            abs(equilibrium["terminal"]["current_density_a_per_m2"]),
            max(
                abs(value)
                for value in equilibrium["sections"]["total_current_density_a_per_m2"]
            ),
        ),
        "equilibrium_carrier_imbalance_density_abs_a_per_m2": equilibrium[
            "diagnostics"
        ]["assembled_total_carrier_residual"][
            "maximum_interior_total_carrier_imbalance_a"
        ]
        / equilibrium["cross_section_area_m2"],
        "maximum_transverse_potential_spread_v": max(
            state["diagnostics"]["transverse_potential_spread_v"]
            for state in result["states"]
        ),
        "maximum_transverse_carrier_spread_decades": max(
            state["diagnostics"][name]
            for state in result["states"]
            for name in (
                "transverse_electron_spread_decades",
                "transverse_hole_spread_decades",
            )
        ),
        "maximum_assembled_total_carrier_residual_relative": forward["diagnostics"][
            "assembled_total_carrier_residual"
        ]["maximum_relative_to_integrated_current"],
        "maximum_section_current_uniformity_relative": forward["diagnostics"][
            "section_current_uniformity_relative"
        ],
        "maximum_terminal_to_worst_section_relative": forward["diagnostics"][
            "terminal_to_worst_section_relative"
        ],
    }
    values.update(_devsim_1d_metrics(contract, result))
    values.update(_devsim_2d_metrics(contract, result))
    return values


def _gates(contract: dict[str, Any], result: dict[str, Any]) -> list[dict[str, Any]]:
    measured = _measure(contract, result)
    if set(measured) != set(contract["gates"]):
        raise ChargeTransport3DV5EvidenceError("gate measurement inventory changed")
    gates = []
    for name, policy in contract["gates"].items():
        value = measured[name]
        comparison = policy["comparison"]
        threshold = policy["threshold"]
        if comparison == "<=":
            passed = value <= threshold
        elif comparison == ">":
            passed = value > threshold
        elif comparison == "exact":
            passed = value == threshold
        else:
            raise ChargeTransport3DV5EvidenceError(f"unknown comparison: {comparison}")
        gates.append(
            {
                "name": name,
                "status": "passed" if passed else "failed",
                "measured": value,
                "threshold": threshold,
                "comparison": comparison,
            }
        )
    return gates


def _write_checksum_manifest(run_root: Path) -> None:
    manifest = run_root / "SHA256SUMS"
    if manifest.exists():
        raise ChargeTransport3DV5EvidenceError("refusing to overwrite SHA256SUMS")
    paths = sorted(
        path
        for path in run_root.rglob("*")
        if path.is_file() and path.name != "SHA256SUMS"
    )
    temporary = run_root / ".SHA256SUMS.seal-tmp"
    temporary.write_text(
        "".join(f"{_sha256(path)}  {path.relative_to(run_root)}\n" for path in paths),
        encoding="utf-8",
    )
    temporary.replace(manifest)


def _validate_checksums(run_root: Path) -> None:
    manifest = run_root / "SHA256SUMS"
    if not manifest.is_file():
        raise ChargeTransport3DV5EvidenceError("SHA256SUMS missing")
    recorded: set[str] = set()
    for line in manifest.read_text(encoding="utf-8").splitlines():
        expected, relative = line.split("  ", 1)
        if relative in recorded:
            raise ChargeTransport3DV5EvidenceError(f"duplicate checksum: {relative}")
        recorded.add(relative)
        path = _safe_path(run_root, relative)
        if not path.is_file() or _sha256(path) != expected:
            raise ChargeTransport3DV5EvidenceError(f"checksum mismatch: {relative}")
    actual = {
        str(path.relative_to(run_root))
        for path in run_root.rglob("*")
        if path.is_file() and path.name != "SHA256SUMS"
    }
    if actual != recorded:
        raise ChargeTransport3DV5EvidenceError("checksum inventory changed")


def seal_screen(benchmark_path: Path, run_root: Path) -> dict[str, Any]:
    """Seal exactly one already-executed v5 screen, including terminal failures."""
    contract = load_json(benchmark_path)
    _validate_contract(contract)
    run_root = run_root.resolve()
    if not run_root.is_dir():
        raise ChargeTransport3DV5EvidenceError("screen directory missing")
    if (run_root / "report.json").exists() or (run_root / "SHA256SUMS").exists():
        raise ChargeTransport3DV5EvidenceError("screen already sealed")
    stdout = run_root / "logs" / "solver.stdout.log"
    stderr = run_root / "logs" / "solver.stderr.log"
    if not stdout.is_file() or not stderr.is_file():
        raise ChargeTransport3DV5EvidenceError("screen logs incomplete")
    stderr_text = stderr.read_text(encoding="utf-8")
    exit_code, elapsed, rss_kib = _parse_time_log(stderr_text)

    copies = {
        "benchmark.json": benchmark_path,
        "source/v4_support.jl": _verify_repo_hash(
            contract["integration_mechanics"]["inherited_support"]
        ),
        "source/v5_support.jl": _verify_repo_hash(
            contract["integration_mechanics"]["support"]
        ),
        "source/run_tracer_v5.jl": _verify_repo_hash(
            contract["integration_mechanics"]["runner"]
        ),
        "environment/Project.toml": _safe_path(
            ROOT, contract["environment"]["project_path"]
        ),
        "environment/Manifest.toml": _safe_path(
            ROOT, contract["environment"]["manifest_path"]
        ),
    }
    for relative, source in copies.items():
        _copy_fresh(source, run_root / relative)

    result_path = run_root / "raw" / "result.json"
    system_checkpoint_path = run_root / "raw" / "checkpoint-system-built.json"
    equilibrium_checkpoint_path = run_root / "raw" / "checkpoint-equilibrium.json"
    completed = re.findall(r"^stage=([^\s]+) complete$", stderr_text, re.M)
    started = re.findall(r"^stage=([^\s]+) start$", stderr_text, re.M)
    result: dict[str, Any] | None = None
    result_valid = False
    if exit_code == 0 and result_path.is_file():
        benchmark_sha256 = _sha256(benchmark_path)
        result = _validate_result(contract, result_path, benchmark_sha256)
        if system_checkpoint_path.is_file():
            _validate_system_checkpoint(
                contract, load_json(system_checkpoint_path), benchmark_sha256
            )
        equilibrium_checkpoint = (
            load_json(equilibrium_checkpoint_path)
            if equilibrium_checkpoint_path.is_file()
            else None
        )
        result_valid = bool(
            system_checkpoint_path.is_file()
            and equilibrium_checkpoint
            and equilibrium_checkpoint.get("schema_version")
            == "charge-transport-direct3d-state-checkpoint/v5"
            and equilibrium_checkpoint.get("benchmark_sha256") == benchmark_sha256
            and equilibrium_checkpoint.get("state") == result["states"][0]
            and not equilibrium_checkpoint.get("biased_state_solved")
            and (run_root / "raw" / "checkpoint-forward-0p1V.json").read_bytes()
            == result_path.read_bytes()
        )
    if (
        exit_code == 0
        and elapsed <= contract["execution"]["process_timeout_s"]
        and result is not None
        and result_valid
        and "forward-0p1V-3d" in completed
    ):
        gates = _gates(contract, result)
        accepted = all(gate["status"] == "passed" for gate in gates)
        status = (
            "accepted-bounded-biased-tracer"
            if accepted
            else "rejected-scientific-gates"
        )
        decision = (
            "eligible-for-refinement-successor-not-production-direct3d"
            if accepted
            else "not-eligible-scientific-gates"
        )
        result_evidence: dict[str, Any] | None = _path_hash(result_path, run_root)
    else:
        gate_status = (
            "not-evaluated-timeout"
            if exit_code == 124
            else "not-evaluated-process-error"
        )
        status = "rejected-timeout" if exit_code == 124 else "rejected-process-error"
        decision = (
            "not-eligible-timeout" if exit_code == 124 else "not-eligible-process-error"
        )
        gates = [
            {
                "name": name,
                "status": gate_status,
                "measured": None,
                "threshold": policy["threshold"],
                "comparison": "not-evaluated",
            }
            for name, policy in contract["gates"].items()
        ]
        result_evidence = None

    report = {
        "$schema": "https://physics-visualisations.local/schemas/report-charge-transport-3d-tracer-v5.schema.json",
        "schema_version": "charge-transport-direct3d-tracer-report/v5",
        "status": status,
        "decision": decision,
        "claim_level": contract["claim_level"],
        "benchmark": _path_hash(run_root / "benchmark.json", run_root),
        "support": _path_hash(
            run_root / "source" / "v5_support.jl", run_root, include_length=True
        ),
        "runner": _path_hash(
            run_root / "source" / "run_tracer_v5.jl", run_root, include_length=True
        ),
        "environment": {
            "project": _path_hash(run_root / "environment" / "Project.toml", run_root),
            "manifest": _path_hash(
                run_root / "environment" / "Manifest.toml", run_root
            ),
            "julia": contract["environment"]["julia_version"],
            "packages": contract["environment"]["packages"],
        },
        "oracles": contract["oracles"],
        "execution": {
            "exit_code": exit_code,
            "elapsed_wall_s": elapsed,
            "maximum_resident_set_kib": rss_kib,
            "process_cap_s": contract["execution"]["process_timeout_s"],
            "julia_threads": contract["execution"]["julia_threads"],
            "compilation_policy": contract["execution"]["julia_compile_policy"],
            "network_used": False,
            "stdout_path": "logs/solver.stdout.log",
            "stdout_sha256": _sha256(stdout),
            "stderr_path": "logs/solver.stderr.log",
            "stderr_sha256": _sha256(stderr),
        },
        "progress": {
            "started_markers": started,
            "completed_markers": completed,
            "system_checkpoint_present": (
                run_root / "raw" / "checkpoint-system-built.json"
            ).is_file(),
            "equilibrium_checkpoint_present": (
                run_root / "raw" / "checkpoint-equilibrium.json"
            ).is_file(),
            "result_present": result_path.is_file(),
            "result_valid": result_valid,
        },
        "result": result_evidence,
        "gates": gates,
        "limitations": contract["limitations"],
    }
    _validate_schema(report, REPORT_SCHEMA)
    _write_fresh(run_root / "report.json", report)
    _write_checksum_manifest(run_root)
    validate_screen(benchmark_path, run_root / "report.json")
    return report


def validate_screen(benchmark_path: Path, report_path: Path) -> dict[str, Any]:
    contract = load_json(benchmark_path)
    _validate_contract(contract)
    report = load_json(report_path)
    _validate_schema(report, REPORT_SCHEMA)
    run_root = report_path.parent.resolve()
    if report["benchmark"]["sha256"] != _sha256(benchmark_path):
        raise ChargeTransport3DV5EvidenceError("report benchmark hash changed")
    for name, relative in (
        ("benchmark", None),
        ("support", "support"),
        ("runner", "runner"),
    ):
        evidence = report[name]
        path = _safe_path(run_root, evidence["path"])
        if not path.is_file() or _sha256(path) != evidence["sha256"]:
            raise ChargeTransport3DV5EvidenceError(f"run {name} hash changed")
        if relative is not None:
            expected = contract["integration_mechanics"][relative]
            if (
                evidence["sha256"] != expected["sha256"]
                or evidence["byte_length"] != expected["byte_length"]
            ):
                raise ChargeTransport3DV5EvidenceError(f"run {name} binding changed")
    for name in ("project", "manifest"):
        evidence = report["environment"][name]
        path = _safe_path(run_root, evidence["path"])
        if not path.is_file() or _sha256(path) != evidence["sha256"]:
            raise ChargeTransport3DV5EvidenceError(f"run {name} changed")
        if evidence["sha256"] != contract["environment"][f"{name}_sha256"]:
            raise ChargeTransport3DV5EvidenceError(f"run {name} binding changed")
    if report["oracles"] != contract["oracles"]:
        raise ChargeTransport3DV5EvidenceError("oracle claim changed")
    execution = report["execution"]
    stdout = _safe_path(run_root, execution["stdout_path"])
    stderr = _safe_path(run_root, execution["stderr_path"])
    if (
        _sha256(stdout) != execution["stdout_sha256"]
        or _sha256(stderr) != execution["stderr_sha256"]
    ):
        raise ChargeTransport3DV5EvidenceError("execution log changed")
    parsed_exit, parsed_elapsed, parsed_rss = _parse_time_log(
        stderr.read_text(encoding="utf-8")
    )
    if (
        execution["exit_code"] != parsed_exit
        or execution["elapsed_wall_s"] != parsed_elapsed
        or execution["maximum_resident_set_kib"] != parsed_rss
        or execution["process_cap_s"] != contract["execution"]["process_timeout_s"]
    ):
        raise ChargeTransport3DV5EvidenceError("execution claim changed")
    if execution["elapsed_wall_s"] > execution["process_cap_s"] + 5.0:
        raise ChargeTransport3DV5EvidenceError("timeout kill window exceeded")
    gate_map = {gate["name"]: gate for gate in report["gates"]}
    if len(gate_map) != len(report["gates"]) or set(gate_map) != set(contract["gates"]):
        raise ChargeTransport3DV5EvidenceError("gate inventory changed")

    if report["status"] in {
        "accepted-bounded-biased-tracer",
        "rejected-scientific-gates",
    }:
        if execution["exit_code"] != 0 or report["result"] is None:
            raise ChargeTransport3DV5EvidenceError("completed result claim changed")
        result_path = _safe_path(run_root, report["result"]["path"])
        if _sha256(result_path) != report["result"]["sha256"]:
            raise ChargeTransport3DV5EvidenceError("raw result hash changed")
        result = _validate_result(contract, result_path, report["benchmark"]["sha256"])
        _validate_system_checkpoint(
            contract,
            load_json(run_root / "raw" / "checkpoint-system-built.json"),
            report["benchmark"]["sha256"],
        )
        equilibrium_checkpoint = load_json(
            run_root / "raw" / "checkpoint-equilibrium.json"
        )
        if (
            equilibrium_checkpoint.get("schema_version")
            != "charge-transport-direct3d-state-checkpoint/v5"
            or equilibrium_checkpoint.get("benchmark_sha256")
            != report["benchmark"]["sha256"]
            or equilibrium_checkpoint.get("state") != result["states"][0]
            or equilibrium_checkpoint.get("biased_state_solved")
            or (run_root / "raw" / "checkpoint-forward-0p1V.json").read_bytes()
            != result_path.read_bytes()
        ):
            raise ChargeTransport3DV5EvidenceError("state checkpoints changed")
        expected_gates = _gates(contract, result)
        if report["gates"] != expected_gates:
            raise ChargeTransport3DV5EvidenceError("scientific gates changed")
        accepted = all(gate["status"] == "passed" for gate in expected_gates)
        expected_status = (
            "accepted-bounded-biased-tracer"
            if accepted
            else "rejected-scientific-gates"
        )
        if report["status"] != expected_status:
            raise ChargeTransport3DV5EvidenceError("scientific disposition changed")
    else:
        expected_status = (
            "not-evaluated-timeout"
            if report["status"] == "rejected-timeout"
            else "not-evaluated-process-error"
        )
        if report["result"] is not None or set(
            gate["status"] for gate in report["gates"]
        ) != {expected_status}:
            raise ChargeTransport3DV5EvidenceError("failed-run gates changed")
    _validate_checksums(run_root)
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    contract = commands.add_parser("contract")
    contract.add_argument("--benchmark", type=Path, default=DEFAULT_BENCHMARK)
    seal = commands.add_parser("seal-screen")
    seal.add_argument("--benchmark", type=Path, default=DEFAULT_BENCHMARK)
    seal.add_argument("--run-dir", type=Path, default=DEFAULT_RUN_DIR)
    screen = commands.add_parser("screen")
    screen.add_argument("--benchmark", type=Path, default=DEFAULT_BENCHMARK)
    screen.add_argument("--report", type=Path, default=DEFAULT_REPORT)
    args = parser.parse_args()
    try:
        if args.command == "contract":
            value = load_json(args.benchmark)
            _validate_contract(value)
            print(f"validated {value['id']} contract")
        elif args.command == "seal-screen":
            value = seal_screen(args.benchmark, args.run_dir)
            print(f"sealed {value['status']}: {value['decision']}")
        else:
            value = validate_screen(args.benchmark, args.report)
            print(f"validated {value['status']}: {value['decision']}")
    except ChargeTransport3DV5EvidenceError as error:
        parser.exit(1, f"ChargeTransport v5 evidence invalid: {error}\n")


if __name__ == "__main__":
    main()
