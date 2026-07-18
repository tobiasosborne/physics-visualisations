from __future__ import annotations

import copy
import json
import sys
from pathlib import Path

import pytest

from physics_visualisations.charge_transport_3d_tracer_v5_evidence import (
    DEFAULT_BENCHMARK,
    ChargeTransport3DV5EvidenceError,
    _devsim_2d_metrics,
    _validate_contract,
    _validate_result,
    seal_screen,
    validate_screen,
)
from physics_visualisations.io import load_json, sha256_bytes


def _audit(contract: dict) -> dict:
    geometry = contract["geometry"]
    return {
        "passed": True,
        "node_count": 68,
        "cell_count": 96,
        "boundary_region_inventory": [1, 2, 3],
        "zero_region_face_count": 0,
        "contacts": {
            "anode": {
                "region": 1,
                "face_count": 2,
                "node_count": 4,
                "maximum_x_error_m": 0.0,
                "transverse_extents_m": [
                    [0.0, geometry["width_m"]],
                    [0.0, geometry["depth_m"]],
                ],
                "passed": True,
            },
            "cathode": {
                "region": 2,
                "face_count": 2,
                "node_count": 4,
                "maximum_x_error_m": 0.0,
                "transverse_extents_m": [
                    [0.0, geometry["width_m"]],
                    [0.0, geometry["depth_m"]],
                ],
                "passed": True,
            },
        },
        "sidewall_region": 3,
        "sidewall_face_count": 128,
    }


def _state(
    contract: dict, identifier: str, bias: float, current_density: float
) -> dict:
    geometry = contract["geometry"]
    area = geometry["width_m"] * geometry["depth_m"]
    x = [geometry["length_m"] * index / 16 for index in range(17)]
    coordinates = [
        [position, y, z]
        for position in x
        for y in (0.0, geometry["width_m"])
        for z in (0.0, geometry["depth_m"])
    ]
    potential_profile = [
        -0.35 + 0.7 * index / 16 + bias * (1.0 - index / 16) for index in range(17)
    ]
    potential = [value for value in potential_profile for _ in range(4)]
    electron = [1.0e16] * 68
    hole = [1.0e16] * 68
    current_a = current_density * area
    section_a = [current_a] * 16
    residual_indices = [
        index + 1
        for index, coordinate in enumerate(coordinates)
        if 0.0 < coordinate[0] < geometry["length_m"]
    ]
    current_scale = max(abs(current_a), sys.float_info.min)
    return {
        "id": identifier,
        "bias_v": bias,
        "finite_active_unknown_count": 204,
        "total_active_unknown_count": 204,
        "cross_section_area_m2": area,
        "raw_nodes": {
            "coordinates_m": coordinates,
            "potential_v": potential,
            "electron_density_per_m3": electron,
            "hole_density_per_m3": hole,
        },
        "fields": {
            "x_m": x,
            "potential_v": potential_profile,
            "electron_density_per_m3": [1.0e16] * 17,
            "hole_density_per_m3": [1.0e16] * 17,
        },
        "sections": {
            "cut_x_m": [0.5 * (x[index] + x[index + 1]) for index in range(16)],
            "electron_current_a": section_a,
            "hole_current_a": [0.0] * 16,
            "total_current_a": section_a,
            "electron_current_density_a_per_m2": [current_density] * 16,
            "hole_current_density_a_per_m2": [0.0] * 16,
            "total_current_density_a_per_m2": [current_density] * 16,
        },
        "terminal": {
            "current_a": current_a,
            "current_density_a_per_m2": current_density,
        },
        "diagnostics": {
            "minimum_electron_density_per_m3": 1.0e16,
            "minimum_hole_density_per_m3": 1.0e16,
            "mass_action_max_abs_log_error": 0.0,
            "transverse_potential_spread_v": 0.0,
            "transverse_electron_spread_decades": 0.0,
            "transverse_hole_spread_decades": 0.0,
            "section_current_uniformity_relative": 0.0,
            "terminal_to_worst_section_relative": 0.0,
            "assembled_total_carrier_residual": {
                "interior_node_indices_1based": residual_indices,
                "interior_total_carrier_imbalance_a": [0.0] * 60,
                "maximum_interior_total_carrier_imbalance_a": 0.0,
                "integrated_current_scale_a": current_scale,
                "maximum_relative_to_integrated_current": 0.0,
                "definition": "synthetic raw-current residual",
            },
            "potential_drop_left_minus_right_v": potential_profile[0]
            - potential_profile[-1],
        },
    }


def _result(contract: dict) -> dict:
    return {
        "schema_version": "charge-transport-direct3d-tracer-result/v5",
        "status": "solver-finite-biased-tracer",
        "claim_level": "bounded-single-mesh-biased-direct3d-tracer",
        "benchmark_sha256": sha256_bytes(DEFAULT_BENCHMARK.read_bytes()),
        "base_benchmark_sha256": contract["base_benchmark"]["sha256"],
        "mesh_owner": "ExtendableGrids.simplexgrid",
        "boundary_audit": _audit(contract),
        "boundary_type_inventory": [
            "OhmicContact",
            "OhmicContact",
            "InterfaceNone",
        ],
        "value_type": "Float64",
        "vacancy_energy_calculation": False,
        "current_unit_policy": {
            "integrated": "A",
            "density": "A/m^2",
            "area_m2": 2.5e-13,
            "density_conversion": (
                "integrated current divided exactly once by width_m*depth_m"
            ),
        },
        "states": [
            _state(contract, "equilibrium", 0.0, 0.0),
            _state(contract, "forward-0p1V", 0.1, 7.805346998080435e-5),
        ],
    }


def _write_json(path: Path, value: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")


def test_v5_contract_is_hash_bound() -> None:
    _validate_contract(load_json(DEFAULT_BENCHMARK))


def test_result_recomputes_raw_units_and_worst_cut(tmp_path: Path) -> None:
    contract = load_json(DEFAULT_BENCHMARK)
    value = _result(contract)
    path = tmp_path / "result.json"
    _write_json(path, value)
    _validate_result(contract, path, value["benchmark_sha256"])

    broken = copy.deepcopy(value)
    broken["states"][1]["sections"]["total_current_density_a_per_m2"][0] /= broken[
        "states"
    ][1]["cross_section_area_m2"]
    _write_json(tmp_path / "double-area.json", broken)
    with pytest.raises(ChargeTransport3DV5EvidenceError, match="area conversion"):
        _validate_result(
            contract, tmp_path / "double-area.json", value["benchmark_sha256"]
        )

    broken = copy.deepcopy(value)
    broken["states"][1]["sections"]["total_current_a"][0] *= 0.5
    broken["states"][1]["sections"]["electron_current_a"][0] *= 0.5
    area = broken["states"][1]["cross_section_area_m2"]
    broken["states"][1]["sections"]["total_current_density_a_per_m2"][0] = (
        broken["states"][1]["sections"]["total_current_a"][0] / area
    )
    broken["states"][1]["sections"]["electron_current_density_a_per_m2"][0] = (
        broken["states"][1]["sections"]["electron_current_a"][0] / area
    )
    _write_json(tmp_path / "mean-mask.json", broken)
    with pytest.raises(ChargeTransport3DV5EvidenceError, match="runner diagnostic"):
        _validate_result(
            contract, tmp_path / "mean-mask.json", value["benchmark_sha256"]
        )


def test_2d_oracle_current_comparison_is_signed() -> None:
    contract = load_json(DEFAULT_BENCHMARK)
    value = _result(contract)
    passing = _devsim_2d_metrics(contract, value)
    assert passing["devsim_2d_forward_current_relative"] == 0.0
    value["states"][1]["terminal"]["current_density_a_per_m2"] *= -1
    failing = _devsim_2d_metrics(contract, value)
    assert failing["devsim_2d_forward_current_relative"] == 2.0


def test_synthetic_screen_seals_and_reopens(tmp_path: Path) -> None:
    contract = load_json(DEFAULT_BENCHMARK)
    value = _result(contract)
    run = tmp_path / "screen"
    raw = run / "raw"
    logs = run / "logs"
    logs.mkdir(parents=True)
    benchmark_sha = value["benchmark_sha256"]
    _write_json(raw / "result.json", value)
    _write_json(raw / "checkpoint-forward-0p1V.json", value)
    _write_json(
        raw / "checkpoint-equilibrium.json",
        {
            "schema_version": "charge-transport-direct3d-state-checkpoint/v5",
            "benchmark_sha256": benchmark_sha,
            "state": value["states"][0],
            "biased_state_solved": False,
        },
    )
    _write_json(
        raw / "checkpoint-system-built.json",
        {
            "schema_version": "charge-transport-direct3d-checkpoint/v5",
            "stage": "system-built",
            "benchmark_sha256": benchmark_sha,
            "base_benchmark_sha256": contract["base_benchmark"]["sha256"],
            "mesh_owner": "ExtendableGrids.simplexgrid",
            "custom_connectivity": False,
            "boundary_audit": value["boundary_audit"],
            "boundary_type_inventory": [
                "OhmicContact",
                "OhmicContact",
                "InterfaceNone",
            ],
            "equation_system_created": True,
            "pde_solve_started": False,
        },
    )
    (logs / "solver.stdout.log").write_text("", encoding="utf-8")
    (logs / "solver.stderr.log").write_text(
        "stage=build-system-3d start\n"
        "stage=build-system-3d complete\n"
        "stage=equilibrium-3d start\n"
        "stage=equilibrium-3d complete\n"
        "stage=forward-0p1V-3d start\n"
        "stage=forward-0p1V-3d complete\n"
        "Elapsed (wall clock) time (h:mm:ss or m:ss): 0:01.00\n"
        "Maximum resident set size (kbytes): 1234\n"
        "Exit status: 0\n",
        encoding="utf-8",
    )
    report = seal_screen(DEFAULT_BENCHMARK, run)
    assert report["status"] == "rejected-scientific-gates"
    assert validate_screen(DEFAULT_BENCHMARK, run / "report.json") == report
