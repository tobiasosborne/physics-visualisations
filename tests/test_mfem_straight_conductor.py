from __future__ import annotations

import json
import math
from copy import deepcopy
from pathlib import Path

import pytest
from jsonschema import ValidationError

from physics_visualisations.io import load_json, sha256_json
from physics_visualisations.mfem_straight_conductor import (
    _comparison,
    _comparison_hash,
    _record_configuration_failure,
    _scientific_hash,
    analytic_b_t,
    analytic_enclosed_current_a,
    generate_study,
    load_benchmark,
    preflight_study,
    validate_result,
)

ROOT = Path(__file__).resolve().parents[1]
BENCHMARK_PATH = ROOT / "benchmarks" / "mfem-straight-conductor-v0.json"


def _base_image_inspect() -> dict:
    return {
        "Id": (
            "sha256:2255cb24d160aa61ade1e305a3ba1cba965a86c3ae044169e154c09d4130c5f5"
        ),
        "Config": {
            "Labels": {
                "org.physics-visualisations.mfem.commit": (
                    "d9d6526cc1749980a2ba1da16e2c1ca1e07d82ec"
                ),
                "org.physics-visualisations.tesla.riesz-projected-source-rhs": (
                    "available-opt-in"
                ),
            }
        },
    }


def _adapter_image_inspect() -> dict:
    return {
        "Id": (
            "sha256:478beb5a4a5661c9cf5c9226b19908666f94d167829e93ce438f693cbc3554a0"
        ),
        "Config": {
            "Labels": {
                "org.physics-visualisations.mfem.base-image-id": (
                    "sha256:2255cb24d160aa61ade1e305a3ba1cba965a86c3ae044169e154c09d4130c5f5"
                ),
                "org.physics-visualisations.straight-conductor.adapter-source-sha256": (
                    "957612fe4c714d9a33163a3339ab89c42b176f365c54e7aaea98a2c30d3070d7"
                ),
            }
        },
    }


def test_frozen_straight_conductor_benchmark_and_preflight_are_no_solve() -> None:
    benchmark = load_benchmark(BENCHMARK_PATH)
    assert benchmark["id"] == "mfem-straight-conductor-v0"
    preflight = preflight_study(
        BENCHMARK_PATH,
        base_image_inspect=_base_image_inspect(),
        adapter_image_inspect=_adapter_image_inspect(),
    )
    assert preflight["status"] == "ready-no-solve-run"
    assert preflight["adapter_image_id"] == _adapter_image_inspect()["Id"]
    assert preflight["configuration_count"] == 6


def test_analytic_coaxial_current_is_regular_closed_and_signed() -> None:
    benchmark = load_benchmark(BENCHMARK_PATH)
    current = benchmark["source"]["current_a"]
    assert analytic_enclosed_current_a(benchmark, 0.0) == 0.0
    assert 0.0 < analytic_enclosed_current_a(benchmark, 0.05) < current
    assert analytic_enclosed_current_a(benchmark, 0.15) == current
    assert 0.0 < analytic_enclosed_current_a(benchmark, 0.25) < current
    assert analytic_enclosed_current_a(benchmark, 0.3) == 0.0
    assert analytic_enclosed_current_a(benchmark, 0.35) == 0.0
    assert analytic_b_t(benchmark, [0.0, 0.0, 0.0]) == [0.0, 0.0, 0.0]
    gap_b = analytic_b_t(benchmark, [0.15, 0.0, 0.0])
    assert gap_b[0] == 0.0
    assert gap_b[1] > 0.0
    assert math.isclose(
        gap_b[1],
        benchmark["physics"]["permeability_h_per_m"] * current / (2.0 * math.pi * 0.15),
        rel_tol=1e-15,
    )


def test_benchmark_mutations_fail_before_a_solver_call(tmp_path: Path) -> None:
    benchmark = load_json(BENCHMARK_PATH)
    benchmark["analytic_comparison"]["shell_radial_min_m"] = 0.09
    mutated = tmp_path / "bad-shell.json"
    mutated.write_text(json.dumps(benchmark), encoding="utf-8")
    with pytest.raises(ValueError, match="source-free coaxial gap"):
        load_benchmark(mutated)

    benchmark = load_json(BENCHMARK_PATH)
    benchmark["acceptance"]["analytic_shell_b_relative_l2_error"] = 0.5
    mutated.write_text(json.dumps(benchmark), encoding="utf-8")
    with pytest.raises(ValueError, match="thresholds are not frozen"):
        load_benchmark(mutated)

    benchmark = load_json(BENCHMARK_PATH)
    benchmark["dependency"]["adapter"]["source_sha256"] = "0" * 64
    mutated.write_text(json.dumps(benchmark), encoding="utf-8")
    with pytest.raises(ValueError, match="source hash mismatch"):
        load_benchmark(mutated)


def _synthetic_metrics(benchmark: dict, configuration: dict) -> dict:
    loops = []
    for loop in benchmark["analytic_comparison"]["ampere_loops"]:
        expected = analytic_enclosed_current_a(benchmark, loop["radius_m"])
        loops.append(
            {
                "radius_m": loop["radius_m"],
                "z_m": loop["z_m"],
                "observed_current_a": expected,
                "observed_current_2x_quadrature_a": expected,
            }
        )
    current = benchmark["source"]["current_a"]
    return {
        "schema_version": "mfem-straight-conductor-solver-metrics/v0",
        "configuration": {
            "outer_half_width_m": configuration["outer_half_width_m"],
            "periodic_length_m": benchmark["geometry"]["periodic_length_m"],
            "cells_x": configuration["cells_x"],
            "cells_y": configuration["cells_y"],
            "cells_z": configuration["cells_z"],
        },
        "mesh": {
            "elements": 1,
            "vertices": 8,
            "boundary_elements": 4,
            "periodic_axis": "z",
            "periodic_faces_removed": True,
            "element": "hexahedron",
        },
        "spaces": {
            "A": {
                "family": "Nedelec H(curl)",
                "order": 1,
                "global_true_dofs": 1,
            },
            "B": {
                "family": "Raviart-Thomas H(div)",
                "order": 1,
                "global_true_dofs": 1,
            },
            "J": {
                "family": "Nedelec H(curl)",
                "order": 1,
                "global_true_dofs": 1,
            },
        },
        "source": {
            "requested_current_a": current,
            "callback_inner_current_a": current,
            "callback_return_current_a": -current,
            "callback_net_current_a": 0.0,
            "raw_inner_current_a": current,
            "raw_return_current_a": -current,
            "raw_net_current_a": 0.0,
            "clean_inner_current_a": current,
            "clean_return_current_a": -current,
            "clean_net_current_a": 0.0,
            "rhs_assembly": (
                "callback H(curl) mass Riesz, upstream divergence cleaning, "
                "upstream mass dual"
            ),
            "riesz_mass_solve": {
                "enabled": True,
                "iterations": 1,
                "final_relative_residual": 1e-14,
                "relative_tolerance": 1e-12,
                "maximum_iterations": 500,
            },
        },
        "norms": {
            "A_l2_t_m_sqrt_m3": 1.0,
            "B_l2_t_sqrt_m3": 1.0,
            "J_l2_a_per_m2_sqrt_m3": 1.0,
            "source_rhs_gradient_compatibility_relative_algebraic": 1e-14,
            "J_clean_weak_divergence_relative_algebraic": 1e-14,
            "div_B_l2_t_per_m_sqrt_m3": 1e-14,
            "div_B_relative_l2": 1e-14,
            "gauge_gradient_orthogonality_relative_algebraic": 1e-14,
        },
        "analytic_shell": {
            "radial_min_m": benchmark["analytic_comparison"]["shell_radial_min_m"],
            "radial_max_m": benchmark["analytic_comparison"]["shell_radial_max_m"],
            "error_l2_t_sqrt_m3": 1e-4,
            "reference_l2_t_sqrt_m3": 1.0,
            "numeric_l2_t_sqrt_m3": 1.0,
            "relative_l2_error": 1e-4,
            "quadrature_order": 6,
        },
        "ampere_loops": loops,
    }


def _synthetic_result() -> tuple[dict, dict]:
    benchmark = load_benchmark(BENCHMARK_PATH)
    benchmark = deepcopy(benchmark)
    benchmark["dependency"]["adapter"]["image_id"] = "1" * 64
    benchmark["dependency"]["adapter"]["image_id"] = (
        "sha256:" + benchmark["dependency"]["adapter"]["image_id"]
    )
    configurations = [
        (study, configuration)
        for study in ("mesh", "domain")
        for configuration in benchmark["studies"][study]
    ]
    hashes = {f"raw-{index}": "2" * 64 for index in range(6)}
    runs = [
        {
            "id": configuration["id"],
            "study": study,
            "configuration": deepcopy(configuration),
            "metrics": _synthetic_metrics(benchmark, configuration),
            "solver": {
                "reported_converged": True,
                "iterations": 1,
                "final_relative_residual": 1e-14,
            },
            "raw_output_path": f"runs/test/{configuration['id']}",
            "hashes": hashes,
            "command": ["docker", "run"],
        }
        for study, configuration in configurations
    ]
    current = benchmark["source"]["current_a"]
    result = {
        "$schema": ("../../schemas/mfem-straight-conductor-study-result.schema.json"),
        "schema_version": "mfem-straight-conductor-study-result/v0",
        "benchmark": {"id": benchmark["id"], "sha256": sha256_json(benchmark)},
        "provenance": {
            "solver": "MFEM TeslaSolver 4.9",
            "adapter_image_id": benchmark["dependency"]["adapter"]["image_id"],
            "base_image_id": benchmark["dependency"]["base_image"]["id"],
            "command": benchmark["execution"]["canonical_command"],
        },
        "runs": runs,
        "mesh_comparisons": [
            _comparison(coarser, finer, current)
            for coarser, finer in zip(runs[:2], runs[1:3], strict=True)
        ],
        "domain_comparisons": [
            _comparison(coarser, finer, current)
            for coarser, finer in zip(runs[3:5], runs[4:6], strict=True)
        ],
        "hashes": {
            "scientific_data_sha256": "0" * 64,
            "comparison_data_sha256": "0" * 64,
        },
        "validation": {
            "status": "pending",
            "report_sha256": None,
            "gate_count": 0,
            "failed_gate_count": 0,
        },
    }
    result["hashes"] = {
        "scientific_data_sha256": _scientific_hash(result),
        "comparison_data_sha256": _comparison_hash(result),
    }
    return benchmark, result


def test_synthetic_result_recomputes_every_gate() -> None:
    benchmark, result = _synthetic_result()
    final, report = validate_result(benchmark, result)
    assert report["status"] == "accepted"
    assert final["validation"]["failed_gate_count"] == 0
    assert len(report["gates"]) == 136


def test_schema_and_validator_reject_metric_mutations() -> None:
    benchmark, result = _synthetic_result()
    del result["runs"][0]["metrics"]["norms"]["div_B_relative_l2"]
    result["hashes"]["scientific_data_sha256"] = _scientific_hash(result)
    with pytest.raises(ValidationError):
        validate_result(benchmark, result)

    benchmark, result = _synthetic_result()
    result["runs"][0]["metrics"]["analytic_shell"]["relative_l2_error"] = 0.5
    result["hashes"]["scientific_data_sha256"] = _scientific_hash(result)
    with pytest.raises(ValueError, match="stale analytic-shell error"):
        validate_result(benchmark, result)


def test_validator_rejects_ampere_sign_mutation() -> None:
    benchmark, result = _synthetic_result()
    loop = result["runs"][0]["metrics"]["ampere_loops"][1]
    loop["observed_current_a"] *= -1.0
    loop["observed_current_2x_quadrature_a"] *= -1.0
    result["hashes"]["scientific_data_sha256"] = _scientific_hash(result)
    current = benchmark["source"]["current_a"]
    result["mesh_comparisons"] = [
        _comparison(coarser, finer, current)
        for coarser, finer in zip(result["runs"][:2], result["runs"][1:3], strict=True)
    ]
    result["hashes"]["comparison_data_sha256"] = _comparison_hash(result)
    _, report = validate_result(benchmark, result)
    gate = next(
        gate
        for gate in report["gates"]
        if gate["id"] == "mesh-coarse:source-free-gap:Ampere-current"
    )
    assert not gate["passed"]
    assert gate["observed"] == 2.0


def test_execution_failure_is_deterministic_and_checksummed(tmp_path: Path) -> None:
    error = _record_configuration_failure(
        tmp_path,
        configuration_id="mesh-coarse",
        study="mesh",
        command=["docker", "run", "frozen"],
        reason="timeout",
        solver_log="partial deterministic log\n",
        returncode=None,
        timeout_s=600,
    )
    first_failure = (tmp_path / "execution-failure.json").read_bytes()
    first_sums = (tmp_path / "SHA256SUMS").read_bytes()
    error_again = _record_configuration_failure(
        tmp_path,
        configuration_id="mesh-coarse",
        study="mesh",
        command=["docker", "run", "frozen"],
        reason="timeout",
        solver_log="partial deterministic log\n",
        returncode=None,
        timeout_s=600,
    )
    assert error.record == error_again.record
    assert (tmp_path / "execution-failure.json").read_bytes() == first_failure
    assert (tmp_path / "SHA256SUMS").read_bytes() == first_sums


def test_generate_cannot_bypass_unpinned_adapter_image(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    import physics_visualisations.mfem_straight_conductor as module

    monkeypatch.setattr(
        module,
        "preflight_study",
        lambda _path: {"status": "ready-for-adapter-build-not-solve"},
    )
    called = False

    def forbidden_run(*_args: object, **_kwargs: object) -> dict:
        nonlocal called
        called = True
        return {}

    monkeypatch.setattr(module, "_docker_run_configuration", forbidden_run)
    with pytest.raises(ValueError, match="adapter image is not pinned"):
        generate_study(BENCHMARK_PATH, tmp_path / "run")
    assert not called
