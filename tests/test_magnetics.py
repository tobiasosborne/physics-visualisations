from __future__ import annotations

import json
import math
from copy import deepcopy
from pathlib import Path

import pytest
from jsonschema import ValidationError

from physics_visualisations.io import load_json, sha256_bytes, sha256_json
from physics_visualisations.magnetics import (
    _comparison,
    _record_configuration_failure,
    analytic_bz_t,
    generate_study,
    load_benchmark,
    preflight_study,
    validate_file,
    validate_result,
)
from physics_visualisations.magnetics_mesh import generate_annular_loop_mesh
from physics_visualisations.magnetics_oracle import (
    compact_analytic_bz_segment_average_t,
    compact_midpoint_current_density_a_per_m2,
    compact_source_audit,
)

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize(
    "name",
    [
        "mfem-annular-loop-v0.json",
        "mfem-annular-loop-v2.json",
        "mfem-annular-loop-v3.json",
        "mfem-annular-loop-v6.json",
    ],
)
def test_frozen_magnetics_benchmarks_validate(name: str) -> None:
    benchmark = load_benchmark(ROOT / "benchmarks" / name)
    assert benchmark["id"] == name.removesuffix(".json")


def test_uniform_annular_oracle_has_frozen_si_values() -> None:
    benchmark = load_benchmark(ROOT / "benchmarks" / "mfem-annular-loop-v2.json")
    expected = {
        0.0: 2.494847459148948e-6,
        0.1: 2.004343194606e-6,
        0.2: 1.198375695183571e-6,
    }
    for z_m, expected_bz_t in expected.items():
        assert math.isclose(analytic_bz_t(benchmark, z_m), expected_bz_t, rel_tol=1e-14)


def test_compact_annular_oracles_have_frozen_si_values() -> None:
    benchmark = load_benchmark(ROOT / "benchmarks" / "mfem-annular-loop-v3.json")
    source = benchmark["source"]
    audit = compact_source_audit(
        source,
        decimal_digits=benchmark["discretization"]["oracle_decimal_digits"],
    )
    assert audit["integrated_current_relative_error"] < 1e-70
    assert math.isclose(
        compact_midpoint_current_density_a_per_m2(source),
        225.0,
        rel_tol=1e-15,
    )
    expected = {
        0.0: 2.5027712837854707e-6,
        0.1: 2.0070747277013501e-6,
        0.2: 1.1975798659707857e-6,
    }
    for z_m, expected_bz_t in expected.items():
        assert math.isclose(analytic_bz_t(benchmark, z_m), expected_bz_t, rel_tol=1e-14)
    expected_segment_averages = {
        0.0: 2.502275859939963e-6,
        0.1: 2.0069658108876582e-6,
        0.2: 1.1977167335047065e-6,
    }
    for z_m, expected_bz_t in expected_segment_averages.items():
        observed = compact_analytic_bz_segment_average_t(
            source,
            permeability_h_per_m=benchmark["physics"]["permeability_h_per_m"],
            center_z_m=z_m,
            segment_length_m=0.01,
            decimal_digits=benchmark["discretization"]["oracle_decimal_digits"],
        )
        assert math.isclose(observed, expected_bz_t, rel_tol=1e-14)


def test_compact_normalization_oracle_detects_coefficient_mutation() -> None:
    benchmark = load_benchmark(ROOT / "benchmarks" / "mfem-annular-loop-v3.json")
    source = deepcopy(benchmark["source"])
    source["normalization_coefficient"] = 35.0
    audit = compact_source_audit(
        source,
        decimal_digits=benchmark["discretization"]["oracle_decimal_digits"],
    )
    assert (
        audit["integrated_current_relative_error"]
        > benchmark["acceptance"]["source_integral_relative_error"]
    )


def test_v3_preserves_every_v2_acceptance_threshold() -> None:
    v2 = load_benchmark(ROOT / "benchmarks" / "mfem-annular-loop-v2.json")
    v3 = load_benchmark(ROOT / "benchmarks" / "mfem-annular-loop-v3.json")
    assert v3["acceptance"] == v2["acceptance"]


def test_rejected_v0_validation_reproduces() -> None:
    report = validate_file(
        ROOT / "benchmarks" / "mfem-annular-loop-v0.json",
        ROOT
        / "runs"
        / "2026-07-16-mfem-annular-loop-v0-rejected"
        / "study-result.json",
    )
    assert report["status"] == "rejected"
    assert any(not gate["passed"] for gate in report["gates"])


def test_update_precedes_assembly_and_upstream_pcg_is_unpatched() -> None:
    adapter = (ROOT / "magnetics" / "annular_loop_adapter.cpp").read_text(
        encoding="utf-8"
    )
    dockerfile = (ROOT / "magnetics" / "Dockerfile.mfem").read_text(encoding="utf-8")
    assert adapter.index("parallel_mesh.Finalize(true);") < adapter.index(
        "TeslaSolver solver"
    )
    assert adapter.index("solver.Update();") < adapter.index("solver.Assemble();")
    assert "compact_normalization_coefficient * current_a" in adapter
    assert "std::pow(radial_width, 3)" in adapter
    assert "solver.GetMagneticField()" in adapter
    assert "SourceRHSCompatibility" in adapter
    assert "solver.UseRieszProjectedSourceRHS()" in adapter
    assert "J_raw_callback_relative_l2_error" in adapter
    assert "tesla-linear-solver.patch" not in dockerfile
    assert "tesla-direct-source-rhs.patch" in dockerfile
    source_patch = (ROOT / "magnetics" / "tesla-direct-source-rhs.patch").read_text(
        encoding="utf-8"
    )
    assert "sourceMassForm.FormLinearSystem" in source_patch
    assert "new VectorFEMassIntegrator" in source_patch
    assert "hCurlMass_->FormLinearSystem(noEssentialDofs" not in source_patch
    assert "DivFreeProj_->Mult(*jr_, *j_)" in source_patch
    assert "hCurlMass_->AddMult(*j_, *jd_)" in source_patch
    assert "sourcePCG.GetFinalResidualNorm" in source_patch


@pytest.mark.integration
def test_gmsh_volume_background_targets_source_volume(tmp_path: Path) -> None:
    audit = generate_annular_loop_mesh(
        output_path=tmp_path / "volume-field.msh",
        air_radius_m=0.8,
        inner_radius_m=0.2,
        outer_radius_m=0.3,
        axial_min_m=-0.05,
        axial_max_m=0.05,
        source_mesh_size_m=0.04,
        air_mesh_size_m=0.15,
        mesh_size_policy="source-volume-constant-background",
    )
    assert audit["mesh_policy"]["mesh_size_policy"] == (
        "source-volume-constant-background"
    )
    assert audit["counts"]["source_tetrahedra"] > 114
    assert audit["source_edge_length_statistics"]["maximum_m"] < 0.1


@pytest.mark.integration
def test_gmsh_annular_mesh_is_byte_deterministic(tmp_path: Path) -> None:
    arguments = {
        "air_radius_m": 1.2,
        "inner_radius_m": 0.2,
        "outer_radius_m": 0.3,
        "axial_min_m": -0.05,
        "axial_max_m": 0.05,
        "source_mesh_size_m": 0.025,
        "air_mesh_size_m": 0.15,
    }
    first = generate_annular_loop_mesh(output_path=tmp_path / "first.msh", **arguments)
    second = generate_annular_loop_mesh(
        output_path=tmp_path / "second.msh", **arguments
    )
    assert first["generator"]["random_seed"] == 1
    assert first["mesh_sha256"] == second["mesh_sha256"]
    assert first["counts"] == second["counts"]
    assert first["topology"] == second["topology"]


def _synthetic_v6_result() -> tuple[dict, dict]:
    benchmark = load_benchmark(ROOT / "benchmarks" / "mfem-annular-loop-v6.json")
    diagnostic = load_json(
        ROOT
        / "runs"
        / "2026-07-16-mfem-annular-loop-v5-riesz-coarse-diagnostic"
        / "diagnostic-result.json"
    )
    runs = []
    configurations = [
        ("mesh", configuration) for configuration in benchmark["studies"]["mesh"]
    ] + [
        ("air_domain", configuration)
        for configuration in benchmark["studies"]["air_domain"]
    ]
    source_errors = [0.4, 0.3, 0.2, 0.2, 0.2, 0.2]
    for (study, configuration), source_error in zip(
        configurations, source_errors, strict=True
    ):
        run = deepcopy(diagnostic["run"])
        run["id"] = configuration["id"]
        run["studies"] = [study]
        run["configuration"] = deepcopy(configuration)
        run["mesh_audit"]["geometry"]["air_radius_m"] = configuration["air_radius_m"]
        run["mesh_audit"]["mesh_policy"]["source_mesh_size_m"] = configuration[
            "source_mesh_size_m"
        ]
        run["mesh_audit"]["mesh_policy"]["air_mesh_size_m"] = configuration[
            "air_mesh_size_m"
        ]
        run["metrics"]["mesh"]["air_radius_m"] = configuration["air_radius_m"]
        command = run["command"]
        command[command.index("--air-radius-m") + 1] = format(
            configuration["air_radius_m"], ".17g"
        )
        run["metrics"]["source"]["riesz_mass_solve"]["reported_converged"] = True
        for probe, specification in zip(
            run["metrics"]["probes"], benchmark["probes"], strict=True
        ):
            probe["analytic_bz_oracle"] = specification["analytic_bz_oracle"]
        run["metrics"]["norms"]["J_raw_callback_relative_l2_error"] = source_error
        runs.append(run)
    mesh_comparisons = [
        _comparison(coarser, finer, benchmark)
        for coarser, finer in zip(runs[:2], runs[1:3], strict=True)
    ]
    air_comparisons = [
        _comparison(coarser, finer, benchmark)
        for coarser, finer in zip(runs[3:5], runs[4:6], strict=True)
    ]
    result = {
        "$schema": "../../schemas/magnetics-study-result.schema.json",
        "schema_version": "magnetics-study-result/v0",
        "benchmark": {"id": benchmark["id"], "sha256": sha256_json(benchmark)},
        "provenance": {"test_fixture": True},
        "source_audit": diagnostic["source_audit"],
        "runs": runs,
        "mesh_comparisons": mesh_comparisons,
        "air_domain_comparisons": air_comparisons,
        "hashes": {},
        "validation": {
            "status": "pending",
            "report_sha256": None,
            "gates": [],
            "warnings": [],
        },
    }
    _refresh_v6_hashes(result)
    return benchmark, result


def _refresh_v6_hashes(result: dict) -> None:
    result["hashes"] = {
        "scientific_data_sha256": sha256_json(
            {
                "runs": [
                    {
                        "id": run["id"],
                        "metrics": run["metrics"],
                        "solver": run["solver"],
                        "hashes": run["hashes"],
                    }
                    for run in result["runs"]
                ]
            }
        ),
        "comparison_data_sha256": sha256_json(
            {
                "mesh": result["mesh_comparisons"],
                "air_domain": result["air_domain_comparisons"],
            }
        ),
    }


def test_v6_preflight_freezes_successful_seam_and_thresholds(tmp_path: Path) -> None:
    image_inspect = {
        "Id": "sha256:2255cb24d160aa61ade1e305a3ba1cba965a86c3ae044169e154c09d4130c5f5",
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
    benchmark_path = ROOT / "benchmarks" / "mfem-annular-loop-v6.json"
    preflight = preflight_study(benchmark_path, image_inspect=image_inspect)
    assert preflight["status"] == "ready-no-solve-run"
    assert preflight["configuration_count"] == 6

    mutated = load_json(benchmark_path)
    mutated["acceptance"]["linear_relative_residual"] = 1e-8
    mutated_path = tmp_path / "mutated-v6.json"
    mutated_path.write_text(json.dumps(mutated), encoding="utf-8")
    with pytest.raises(ValueError, match="changes frozen predecessor threshold"):
        preflight_study(mutated_path, image_inspect=image_inspect)

    mutated = load_json(benchmark_path)
    mutated["acceptance"]["analytic_segment_bz_relative_error"] = 0.5
    mutated_path.write_text(json.dumps(mutated), encoding="utf-8")
    with pytest.raises(ValueError, match="changes frozen active threshold"):
        preflight_study(mutated_path, image_inspect=image_inspect)


def test_v6_result_schema_rejects_missing_riesz_diagnostic() -> None:
    benchmark, result = _synthetic_v6_result()
    del result["runs"][0]["metrics"]["source"]["riesz_mass_solve"]
    with pytest.raises(ValidationError):
        validate_result(benchmark, result)


def test_v6_validator_rejects_incompatible_rhs_without_rescaling() -> None:
    benchmark, result = _synthetic_v6_result()
    result["runs"][0]["metrics"]["norms"][
        "source_rhs_gradient_compatibility_relative_algebraic"
    ] = 1e-3
    _refresh_v6_hashes(result)
    final, report = validate_result(benchmark, result)
    gate = next(
        gate
        for gate in report["gates"]
        if gate["id"] == "coarse:source-rhs-gradient-compatibility"
    )
    assert not gate["passed"]
    assert gate["observed"] == 1e-3
    assert gate["threshold"] == 1e-10
    assert final["validation"]["status"] == "rejected"


def test_v6_comparisons_use_axial_h_segment_not_point_b() -> None:
    benchmark, result = _synthetic_v6_result()
    comparison = result["mesh_comparisons"][0]
    assert comparison["observable"] == "axial_segment_average_Bz_t"
    assert "max_observable_relative_change" in comparison
    final, report = validate_result(benchmark, result)
    assert final["validation"]["status"] == report["status"]
    assert any("analytic-segment-Bz" in gate["id"] for gate in report["gates"])


def test_v6_schema_requires_every_analytic_segment_error() -> None:
    benchmark, result = _synthetic_v6_result()
    del result["runs"][0]["metrics"]["probes"][0]["axial_segment_bz_relative_error"]
    with pytest.raises(ValidationError):
        validate_result(benchmark, result)


def test_v6_validator_recomputes_comparisons_from_run_metrics() -> None:
    benchmark, result = _synthetic_v6_result()
    probe = result["runs"][2]["metrics"]["probes"][0]
    probe["axial_segment_average_Bz_t"] *= 100.0
    exact = compact_analytic_bz_segment_average_t(
        benchmark["source"],
        permeability_h_per_m=benchmark["physics"]["permeability_h_per_m"],
        center_z_m=probe["position_m"][2],
        segment_length_m=probe["axial_segment_length_m"],
        decimal_digits=benchmark["discretization"]["oracle_decimal_digits"],
    )
    probe["axial_segment_bz_relative_error"] = abs(
        probe["axial_segment_average_Bz_t"] - exact
    ) / abs(exact)
    _refresh_v6_hashes(result)
    with pytest.raises(ValueError, match="stored v6 mesh comparisons"):
        validate_result(benchmark, result)


def test_v6_validator_gates_reported_convergence() -> None:
    benchmark, result = _synthetic_v6_result()
    result["runs"][0]["solver"]["reported_converged"] = False
    _refresh_v6_hashes(result)
    _, report = validate_result(benchmark, result)
    gate = next(
        gate
        for gate in report["gates"]
        if gate["id"] == "coarse:primary-reported-converged"
    )
    assert not gate["passed"]


def test_v6_generate_preflights_before_any_configuration(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    import physics_visualisations.magnetics as module

    benchmark = load_benchmark(ROOT / "benchmarks" / "mfem-annular-loop-v6.json")
    inspect = {
        "Id": benchmark["execution"]["image_id"],
        "Config": {"Labels": {}},
    }
    monkeypatch.setattr(module, "_image_inspect", lambda _image: inspect)
    monkeypatch.setattr(
        module,
        "preflight_study",
        lambda *_args, **_kwargs: (_ for _ in ()).throw(ValueError("preflight-stop")),
    )
    called = False

    def forbidden_run(*_args: object, **_kwargs: object) -> dict:
        nonlocal called
        called = True
        return {}

    monkeypatch.setattr(module, "_docker_run_configuration", forbidden_run)
    with pytest.raises(ValueError, match="preflight-stop"):
        generate_study(
            ROOT / "benchmarks" / "mfem-annular-loop-v6.json", tmp_path / "run"
        )
    assert not called
    assert not (tmp_path / "run").exists()


def test_configuration_failure_is_checksummed_rejected_evidence(tmp_path: Path) -> None:
    error = _record_configuration_failure(
        tmp_path,
        configuration_id="fine",
        studies=["mesh"],
        command=["docker", "run", "frozen-image"],
        reason="nonzero-exit",
        solver_log="bounded failure\n",
        returncode=137,
        timeout_s=600,
    )
    record = load_json(tmp_path / "execution-failure.json")
    assert error.record == record
    assert record["status"] == "rejected"
    assert record["returncode"] == 137
    assert record["artifacts"]["solver.log"] == sha256_bytes(b"bounded failure\n")


def test_v6_generate_closes_process_failure_as_rejected_bundle(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    import physics_visualisations.magnetics as module

    benchmark = load_benchmark(ROOT / "benchmarks" / "mfem-annular-loop-v6.json")
    inspect = {
        "Id": benchmark["execution"]["image_id"],
        "Config": {
            "Labels": {
                "org.physics-visualisations.mfem.commit": benchmark["dependency"][
                    "solver"
                ]["commit"],
                "org.physics-visualisations.tesla.lifecycle": (
                    "public-update-before-assemble"
                ),
                "org.physics-visualisations.tesla.riesz-projected-source-rhs": (
                    "available-opt-in"
                ),
            }
        },
    }
    monkeypatch.setattr(module, "_image_inspect", lambda _image: inspect)
    monkeypatch.setattr(
        module,
        "preflight_study",
        lambda *_args, **_kwargs: {"status": "ready-no-solve-run"},
    )

    def rejected_run(
        _benchmark: dict,
        configuration: dict,
        studies: list[str],
        output_dir: Path,
        **_kwargs: object,
    ) -> dict:
        raise _record_configuration_failure(
            output_dir,
            configuration_id=configuration["id"],
            studies=studies,
            command=["docker", "run", benchmark["execution"]["image_tag"]],
            reason="timeout",
            solver_log="bounded timeout\n",
            returncode=None,
            timeout_s=benchmark["execution"]["run_timeout_s"],
        )

    monkeypatch.setattr(module, "_docker_run_configuration", rejected_run)
    output_dir = tmp_path / "failed-study"
    result = generate_study(
        ROOT / "benchmarks" / "mfem-annular-loop-v6.json", output_dir
    )
    assert result["validation"]["status"] == "rejected"
    assert result["artifact_name"] == "execution-failure.json"
    assert (output_dir / "SHA256SUMS").is_file()
    assert not (output_dir / "study-result.json").exists()
