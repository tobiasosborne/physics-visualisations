"""Contract, execution wrapper, and independent validation for a periodic wire.

The numerical work remains in pinned MFEM/Tesla. Project code freezes the
analytic construction, invokes the adapter, and independently recomputes every
stored derived gate. Importing this module never builds an image or runs a
solver.
"""

from __future__ import annotations

import argparse
import copy
import json
import math
import os
import re
import subprocess
from itertools import pairwise
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator

from .io import load_json, sha256_bytes, sha256_json, write_json

ROOT = Path(__file__).resolve().parents[2]
BENCHMARK_SCHEMA = ROOT / "schemas" / "mfem-straight-conductor-benchmark.schema.json"
METRICS_SCHEMA = ROOT / "schemas" / "mfem-straight-conductor-solver-metrics.schema.json"
RESULT_SCHEMA = ROOT / "schemas" / "mfem-straight-conductor-study-result.schema.json"
REPORT_SCHEMA = (
    ROOT / "schemas" / "mfem-straight-conductor-validation-report.schema.json"
)
EXECUTION_FAILURE_SCHEMA = (
    ROOT / "schemas" / "mfem-straight-conductor-execution-failure.schema.json"
)
STUDY_FAILURE_SCHEMA = (
    ROOT / "schemas" / "mfem-straight-conductor-study-execution-failure.schema.json"
)

ITERATIONS_RE = re.compile(r"(?:PCG|GMRES) Iterations = (\d+)")
RESIDUAL_RE = re.compile(r"Final (?:PCG|GMRES) Relative Residual Norm = ([+\-0-9.eE]+)")

FROZEN_ACCEPTANCE = {
    "callback_current_relative_error": 1e-5,
    "projected_current_relative_error": 0.02,
    "net_current_relative_error": 0.02,
    "source_rhs_gradient_compatibility": 1e-10,
    "mass_riesz_relative_residual": 1e-10,
    "clean_weak_divergence_relative_residual": 1e-10,
    "div_b_relative_l2": 1e-10,
    "gauge_gradient_orthogonality_relative": 1e-10,
    "linear_relative_residual": 1e-10,
    "analytic_shell_b_relative_l2_error": 0.01,
    "ampere_current_relative_error": 0.02,
    "ampere_quadrature_relative_change": 0.01,
    "mesh_observable_relative_change": 0.01,
    "domain_observable_relative_change": 0.01,
}


class ConfigurationExecutionError(RuntimeError):
    """One frozen MFEM configuration did not produce admissible raw output."""

    def __init__(self, record: dict[str, Any]) -> None:
        super().__init__(record["message"])
        self.record = record


def _file_sha256(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def _same_number(observed: float, expected: float) -> bool:
    return math.isfinite(observed) and math.isclose(
        observed, expected, rel_tol=1e-14, abs_tol=1e-15
    )


def _configurations(
    benchmark: dict[str, Any],
) -> list[tuple[str, dict[str, Any]]]:
    return [
        (study, configuration)
        for study in ("mesh", "domain")
        for configuration in benchmark["studies"][study]
    ]


def load_benchmark(path: Path) -> dict[str, Any]:
    """Load and semantically validate the frozen straight-conductor contract."""
    benchmark = load_json(path)
    Draft202012Validator(load_json(BENCHMARK_SCHEMA)).validate(benchmark)
    if benchmark["acceptance"] != FROZEN_ACCEPTANCE:
        raise ValueError("straight-conductor acceptance thresholds are not frozen v0")
    source = benchmark["source"]
    a = source["inner_conductor_radius_m"]
    b = source["return_inner_radius_m"]
    c = source["return_outer_radius_m"]
    if not 0.0 < a < b < c:
        raise ValueError("straight-conductor radii must be strictly ordered")
    comparison = benchmark["analytic_comparison"]
    if not a < comparison["shell_radial_min_m"] < comparison["shell_radial_max_m"] < b:
        raise ValueError(
            "analytic shell must lie strictly in the source-free coaxial gap"
        )
    half_period = 0.5 * benchmark["geometry"]["periodic_length_m"]
    loop_ids: set[str] = set()
    for loop in comparison["ampere_loops"]:
        if loop["id"] in loop_ids:
            raise ValueError("Ampere-loop identifiers must be unique")
        loop_ids.add(loop["id"])
        if abs(loop["z_m"]) >= half_period:
            raise ValueError("Ampere loop must be strictly inside the periodic cell")
    if not any(loop["radius_m"] < a for loop in comparison["ampere_loops"]):
        raise ValueError("Ampere loops must sample the regular inner profile")
    if not any(a < loop["radius_m"] < b for loop in comparison["ampere_loops"]):
        raise ValueError("Ampere loops must sample the source-free gap")
    if not any(b < loop["radius_m"] < c for loop in comparison["ampere_loops"]):
        raise ValueError("Ampere loops must sample the return profile")
    if not any(loop["radius_m"] > c for loop in comparison["ampere_loops"]):
        raise ValueError("Ampere loops must sample outside the closed source")

    mesh = benchmark["studies"]["mesh"]
    cell_widths = [2.0 * run["outer_half_width_m"] / run["cells_x"] for run in mesh]
    if not all(coarse > fine for coarse, fine in pairwise(cell_widths)):
        raise ValueError("mesh study must strictly reduce transverse cell width")
    if len({run["outer_half_width_m"] for run in mesh}) != 1:
        raise ValueError("mesh study must isolate mesh refinement")
    for run in mesh:
        if run["cells_x"] != run["cells_y"]:
            raise ValueError("straight-conductor x/y mesh counts must match")
        if run["outer_half_width_m"] <= max(
            c, *(loop["radius_m"] for loop in comparison["ampere_loops"])
        ):
            raise ValueError(f"{run['id']} does not enclose every oracle loop")

    domain = benchmark["studies"]["domain"]
    radii = [run["outer_half_width_m"] for run in domain]
    if not all(smaller < larger for smaller, larger in pairwise(radii)):
        raise ValueError("domain study must strictly increase transverse extent")
    transverse_widths = [
        2.0 * run["outer_half_width_m"] / run["cells_x"] for run in domain
    ]
    axial_widths = [
        benchmark["geometry"]["periodic_length_m"] / run["cells_z"] for run in domain
    ]
    if max(transverse_widths) - min(transverse_widths) > 1e-14:
        raise ValueError("domain study must hold transverse mesh width fixed")
    if max(axial_widths) - min(axial_widths) > 1e-14:
        raise ValueError("domain study must hold axial mesh width fixed")
    for run in domain:
        if run["cells_x"] != run["cells_y"]:
            raise ValueError("straight-conductor x/y mesh counts must match")
        if run["outer_half_width_m"] <= max(
            c, *(loop["radius_m"] for loop in comparison["ampere_loops"])
        ):
            raise ValueError(f"{run['id']} does not enclose every oracle loop")

    expected_source = ROOT / benchmark["dependency"]["adapter"]["source"]
    expected_dockerfile = ROOT / benchmark["dependency"]["adapter"]["dockerfile"]
    if not expected_source.is_file() or not expected_dockerfile.is_file():
        raise ValueError("straight-conductor adapter source is missing")
    if (
        _file_sha256(expected_source)
        != benchmark["dependency"]["adapter"]["source_sha256"]
    ):
        raise ValueError("straight-conductor adapter source hash mismatch")
    if (
        _file_sha256(expected_dockerfile)
        != benchmark["dependency"]["adapter"]["dockerfile_sha256"]
    ):
        raise ValueError("straight-conductor adapter Dockerfile hash mismatch")
    return benchmark


def analytic_enclosed_current_a(benchmark: dict[str, Any], radius_m: float) -> float:
    """Exact cumulative axial current, including the coaxial return."""
    if radius_m < 0.0:
        raise ValueError("radius must be nonnegative")
    source = benchmark["source"]
    a = source["inner_conductor_radius_m"]
    b = source["return_inner_radius_m"]
    c = source["return_outer_radius_m"]
    current = source["current_a"]
    if radius_m < a:
        u = (radius_m / a) ** 2
        return current * (1.0 - (1.0 - u) ** 3)
    if radius_m <= b:
        return current
    if radius_m < c:
        u = (radius_m**2 - b**2) / (c**2 - b**2)
        return current * (1.0 - 3.0 * u**2 + 2.0 * u**3)
    return 0.0


def analytic_b_t(benchmark: dict[str, Any], position_m: list[float]) -> list[float]:
    """Exact regular coaxial B vector under the frozen sign convention."""
    if len(position_m) != 3:
        raise ValueError("analytic B position must be a Cartesian triple")
    x, y, _z = position_m
    radius = math.hypot(x, y)
    if radius == 0.0:
        return [0.0, 0.0, 0.0]
    magnitude = (
        benchmark["physics"]["permeability_h_per_m"]
        * analytic_enclosed_current_a(benchmark, radius)
        / (2.0 * math.pi * radius)
    )
    return [-magnitude * y / radius, magnitude * x / radius, 0.0]


def _run_command(
    command: list[str], *, timeout_s: int
) -> subprocess.CompletedProcess[str]:
    environment = os.environ.copy()
    environment.update(
        {
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
        }
    )
    return subprocess.run(
        command,
        cwd=ROOT,
        env=environment,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        timeout=timeout_s,
        check=False,
    )


def _image_inspect(image: str) -> dict[str, Any]:
    completed = _run_command(["docker", "image", "inspect", image], timeout_s=30)
    if completed.returncode != 0:
        raise RuntimeError(
            f"Docker image {image!r} is unavailable:\n{completed.stdout}"
        )
    values = json.loads(completed.stdout)
    if len(values) != 1:
        raise RuntimeError("expected exactly one Docker image inspection record")
    return values[0]


def preflight_study(
    benchmark_path: Path,
    *,
    base_image_inspect: dict[str, Any] | None = None,
    adapter_image_inspect: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Check pins and integration calls without building, meshing, or solving."""
    benchmark = load_benchmark(benchmark_path)
    dependency = benchmark["dependency"]
    base = base_image_inspect or _image_inspect(dependency["base_image"]["tag"])
    labels = base.get("Config", {}).get("Labels", {}) or {}
    if base.get("Id") != dependency["base_image"]["id"]:
        raise ValueError("MFEM base image ID does not match the frozen benchmark")
    if (
        labels.get("org.physics-visualisations.mfem.commit")
        != dependency["solver"]["commit"]
    ):
        raise ValueError("MFEM base image commit label does not match")
    if (
        labels.get("org.physics-visualisations.tesla.riesz-projected-source-rhs")
        != "available-opt-in"
    ):
        raise ValueError("MFEM base image lacks the Riesz-projected source seam")

    source_path = ROOT / dependency["adapter"]["source"]
    source = source_path.read_text(encoding="utf-8")
    seam_tokens = (
        "Mesh::MakeCartesian3D",
        "CreatePeriodicVertexMapping",
        "Mesh::MakePeriodic",
        "periodic.RemoveInternalBoundaries();",
        "TeslaSolver solver",
        "solver.UseRieszProjectedSourceRHS();",
        "solver.Update();",
        "solver.Assemble();",
        "solver.Solve();",
        "GradientTransposeRelative(parallel_mesh, a, order)",
        "AnalyticShellNorms(parallel_mesh, b, shell_quadrature_order)",
    )
    positions = [source.index(token) for token in seam_tokens]
    if positions != sorted(positions):
        raise ValueError("straight-conductor adapter changes the frozen seam order")
    for forbidden in ("rescale", "normaliz", "clip"):
        if forbidden in source.lower():
            raise ValueError(
                f"adapter contains forbidden field-repair token {forbidden}"
            )

    adapter_id = dependency["adapter"]["image_id"]
    if adapter_id is None:
        status = "ready-for-adapter-build-not-solve"
    else:
        adapted = adapter_image_inspect or _image_inspect(
            dependency["adapter"]["image_tag"]
        )
        adapted_labels = adapted.get("Config", {}).get("Labels", {}) or {}
        if adapted.get("Id") != adapter_id:
            raise ValueError("straight-conductor adapter image ID does not match")
        if (
            adapted_labels.get("org.physics-visualisations.mfem.base-image-id")
            != dependency["base_image"]["id"]
        ):
            raise ValueError("adapter image does not bind the frozen base image")
        if (
            adapted_labels.get(
                "org.physics-visualisations.straight-conductor.adapter-source-sha256"
            )
            != dependency["adapter"]["source_sha256"]
        ):
            raise ValueError("adapter image does not bind the frozen source")
        status = "ready-no-solve-run"
    return {
        "status": status,
        "benchmark_id": benchmark["id"],
        "benchmark_sha256": sha256_json(benchmark),
        "base_image_id": base["Id"],
        "adapter_image_id": adapter_id,
        "configuration_count": len(_configurations(benchmark)),
        "periodic_axis": "z",
        "analytic_shell_m": [
            benchmark["analytic_comparison"]["shell_radial_min_m"],
            benchmark["analytic_comparison"]["shell_radial_max_m"],
        ],
    }


def _solver_summary(log: str, threshold: float) -> dict[str, Any]:
    iterations = ITERATIONS_RE.findall(log)
    residuals = RESIDUAL_RE.findall(log)
    if not iterations or not residuals:
        raise ValueError("MFEM log did not contain a PCG summary")
    residual = float(residuals[-1])
    return {
        "reported_converged": math.isfinite(residual) and residual <= threshold,
        "iterations": int(iterations[-1]),
        "final_relative_residual": residual,
    }


def _write_checksums(directory: Path, names: list[str]) -> None:
    lines = [f"{_file_sha256(directory / name)}  {name}\n" for name in sorted(names)]
    (directory / "SHA256SUMS").write_text("".join(lines), encoding="utf-8")


def _record_configuration_failure(
    output_dir: Path,
    *,
    configuration_id: str,
    study: str,
    command: list[str],
    reason: str,
    solver_log: str,
    returncode: int | None,
    timeout_s: int,
) -> ConfigurationExecutionError:
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "solver.log").write_text(solver_log, encoding="utf-8")
    artifacts = {
        path.name: _file_sha256(path)
        for path in sorted(output_dir.iterdir())
        if path.is_file() and path.name not in {"execution-failure.json", "SHA256SUMS"}
    }
    record = {
        "$schema": (
            "../../../../schemas/mfem-straight-conductor-execution-failure.schema.json"
        ),
        "schema_version": "mfem-straight-conductor-execution-failure/v0",
        "status": "rejected",
        "configuration_id": configuration_id,
        "study": study,
        "reason": reason,
        "message": f"MFEM straight-conductor run {configuration_id} failed ({reason})",
        "returncode": returncode,
        "timeout_s": timeout_s,
        "command": command,
        "artifacts": artifacts,
    }
    Draft202012Validator(load_json(EXECUTION_FAILURE_SCHEMA)).validate(record)
    write_json(output_dir / "execution-failure.json", record)
    _write_checksums(output_dir, ["execution-failure.json", "solver.log"])
    return ConfigurationExecutionError(record)


def _docker_run_configuration(
    benchmark: dict[str, Any],
    configuration: dict[str, Any],
    study: str,
    output_dir: Path,
) -> dict[str, Any]:
    output_dir.mkdir(parents=True, exist_ok=True)
    source = benchmark["source"]
    discretization = benchmark["discretization"]
    comparison = benchmark["analytic_comparison"]
    loop_argument = " ".join(
        format(value, ".17g")
        for loop in comparison["ampere_loops"]
        for value in (loop["radius_m"], loop["z_m"])
    )
    command = [
        "docker",
        "run",
        "--rm",
        "--volume",
        f"{output_dir.resolve()}:/work/output",
        benchmark["dependency"]["adapter"]["image_tag"],
        "mpirun",
        "--allow-run-as-root",
        "-np",
        str(benchmark["execution"]["mpi_ranks"]),
        "mfem-straight-conductor",
        "--output-directory",
        "/work/output",
        "--order",
        str(discretization["fe_order"]),
        "--outer-half-width-m",
        format(configuration["outer_half_width_m"], ".17g"),
        "--periodic-length-m",
        format(benchmark["geometry"]["periodic_length_m"], ".17g"),
        "--cells-x",
        str(configuration["cells_x"]),
        "--cells-y",
        str(configuration["cells_y"]),
        "--cells-z",
        str(configuration["cells_z"]),
        "--inner-radius-m",
        format(source["inner_conductor_radius_m"], ".17g"),
        "--return-inner-radius-m",
        format(source["return_inner_radius_m"], ".17g"),
        "--return-outer-radius-m",
        format(source["return_outer_radius_m"], ".17g"),
        "--current-a",
        format(source["current_a"], ".17g"),
        "--shell-radial-min-m",
        format(comparison["shell_radial_min_m"], ".17g"),
        "--shell-radial-max-m",
        format(comparison["shell_radial_max_m"], ".17g"),
        "--callback-current-points",
        str(discretization["callback_current_quadrature_points_per_axis"]),
        "--field-current-points",
        str(discretization["field_current_quadrature_points_per_axis"]),
        "--ampere-points",
        str(discretization["ampere_points"]),
        "--shell-quadrature-order",
        str(discretization["analytic_shell_quadrature_order"]),
        "--ampere-loops",
        loop_argument,
    ]
    timeout_s = benchmark["execution"]["run_timeout_s"]
    try:
        completed = _run_command(command, timeout_s=timeout_s)
    except subprocess.TimeoutExpired as error:
        output = error.stdout or ""
        if isinstance(output, bytes):
            output = output.decode(errors="replace")
        raise _record_configuration_failure(
            output_dir,
            configuration_id=configuration["id"],
            study=study,
            command=command,
            reason="timeout",
            solver_log=output,
            returncode=None,
            timeout_s=timeout_s,
        ) from error
    (output_dir / "solver.log").write_text(completed.stdout, encoding="utf-8")
    if completed.returncode != 0:
        raise _record_configuration_failure(
            output_dir,
            configuration_id=configuration["id"],
            study=study,
            command=command,
            reason="nonzero-exit",
            solver_log=completed.stdout,
            returncode=completed.returncode,
            timeout_s=timeout_s,
        )
    required = [
        "A.gf",
        "B.gf",
        "H.gf",
        "J-raw.gf",
        "J.gf",
        "mesh.mesh",
        "metrics.json",
        "solver.log",
    ]
    missing = [name for name in required if not (output_dir / name).is_file()]
    if missing:
        raise _record_configuration_failure(
            output_dir,
            configuration_id=configuration["id"],
            study=study,
            command=command,
            reason=f"missing-output:{','.join(missing)}",
            solver_log=completed.stdout,
            returncode=completed.returncode,
            timeout_s=timeout_s,
        )
    metrics = load_json(output_dir / "metrics.json")
    Draft202012Validator(load_json(METRICS_SCHEMA)).validate(metrics)
    try:
        relative_path = str(output_dir.resolve().relative_to(ROOT.resolve()))
    except ValueError as error:
        raise ValueError(
            "straight-conductor output must remain in the repository"
        ) from error
    return {
        "id": configuration["id"],
        "study": study,
        "configuration": copy.deepcopy(configuration),
        "metrics": metrics,
        "solver": _solver_summary(
            completed.stdout, discretization["linear_relative_tolerance"]
        ),
        "raw_output_path": relative_path,
        "hashes": {name: _file_sha256(output_dir / name) for name in required},
        "command": command,
    }


def _comparison(
    coarser: dict[str, Any], finer: dict[str, Any], current_a: float
) -> dict[str, Any]:
    coarse_shell = coarser["metrics"]["analytic_shell"]["numeric_l2_t_sqrt_m3"]
    fine_shell = finer["metrics"]["analytic_shell"]["numeric_l2_t_sqrt_m3"]
    shell_change = abs(fine_shell - coarse_shell) / max(
        abs(fine_shell), abs(coarse_shell), 1e-300
    )
    ampere_changes = [
        abs(
            fine_loop["observed_current_2x_quadrature_a"]
            - coarse_loop["observed_current_2x_quadrature_a"]
        )
        / abs(current_a)
        for coarse_loop, fine_loop in zip(
            coarser["metrics"]["ampere_loops"],
            finer["metrics"]["ampere_loops"],
            strict=True,
        )
    ]
    ampere_change = max(ampere_changes)
    return {
        "coarser_id": coarser["id"],
        "finer_id": finer["id"],
        "shell_numeric_l2_relative_change": shell_change,
        "max_ampere_current_relative_change": ampere_change,
        "max_observable_relative_change": max(shell_change, ampere_change),
    }


def _gate(
    gate_id: str,
    observed: float,
    threshold: float,
    *,
    unit: str = "relative",
    comparison: str = "<=",
) -> dict[str, Any]:
    finite = math.isfinite(observed)
    if comparison == "<=":
        passed = finite and observed <= threshold
    else:
        passed = finite and observed == threshold
    return {
        "id": gate_id,
        "passed": passed,
        "observed": observed if finite and observed >= 0.0 else 1e308,
        "threshold": threshold,
        "comparison": comparison,
        "unit": unit,
    }


def _scientific_hash(result: dict[str, Any]) -> str:
    return sha256_json(
        {
            "runs": [
                {
                    "id": run["id"],
                    "study": run["study"],
                    "configuration": run["configuration"],
                    "metrics": run["metrics"],
                    "solver": run["solver"],
                    "hashes": run["hashes"],
                }
                for run in result["runs"]
            ]
        }
    )


def _comparison_hash(result: dict[str, Any]) -> str:
    return sha256_json(
        {
            "mesh": result["mesh_comparisons"],
            "domain": result["domain_comparisons"],
        }
    )


def validate_result(
    benchmark: dict[str, Any], result: dict[str, Any]
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Recompute a result's identities, analytic observables, and all gates."""
    Draft202012Validator(load_json(RESULT_SCHEMA)).validate(result)
    if result["benchmark"] != {
        "id": benchmark["id"],
        "sha256": sha256_json(benchmark),
    }:
        raise ValueError("straight-conductor result benchmark identity mismatch")
    if (
        result["provenance"]["base_image_id"]
        != benchmark["dependency"]["base_image"]["id"]
    ):
        raise ValueError("result changes the frozen MFEM base image")
    if (
        result["provenance"]["adapter_image_id"]
        != benchmark["dependency"]["adapter"]["image_id"]
    ):
        raise ValueError("result changes the frozen adapter image")
    if result["provenance"]["command"] != benchmark["execution"]["canonical_command"]:
        raise ValueError("result changes the frozen producing command")
    if result["hashes"]["scientific_data_sha256"] != _scientific_hash(result):
        raise ValueError("straight-conductor scientific-data hash is stale")

    configurations = _configurations(benchmark)
    if len(result["runs"]) != len(configurations):
        raise ValueError("result does not contain all six frozen configurations")
    current = benchmark["source"]["current_a"]
    if current <= 0.0:
        raise ValueError("frozen current denominator must be positive")
    gates: list[dict[str, Any]] = []
    for run, (study, configuration) in zip(result["runs"], configurations, strict=True):
        if run["id"] != configuration["id"] or run["study"] != study:
            raise ValueError("result run order or study identity changed")
        if run["configuration"] != configuration:
            raise ValueError(f"{run['id']} changes its frozen configuration")
        metrics = run["metrics"]
        Draft202012Validator(load_json(METRICS_SCHEMA)).validate(metrics)
        expected_metric_configuration = {
            "outer_half_width_m": configuration["outer_half_width_m"],
            "periodic_length_m": benchmark["geometry"]["periodic_length_m"],
            "cells_x": configuration["cells_x"],
            "cells_y": configuration["cells_y"],
            "cells_z": configuration["cells_z"],
        }
        if metrics["configuration"] != expected_metric_configuration:
            raise ValueError(f"{run['id']} raw metrics change the configuration")
        if metrics["spaces"]["A"]["order"] != benchmark["discretization"]["fe_order"]:
            raise ValueError(f"{run['id']} changes the A-space order")
        if metrics["spaces"]["B"]["order"] != benchmark["discretization"]["fe_order"]:
            raise ValueError(f"{run['id']} changes the B-space order")
        shell = metrics["analytic_shell"]
        comparison = benchmark["analytic_comparison"]
        if not _same_number(shell["radial_min_m"], comparison["shell_radial_min_m"]):
            raise ValueError(f"{run['id']} changes the analytic shell minimum")
        if not _same_number(shell["radial_max_m"], comparison["shell_radial_max_m"]):
            raise ValueError(f"{run['id']} changes the analytic shell maximum")
        shell_relative = shell["error_l2_t_sqrt_m3"] / shell["reference_l2_t_sqrt_m3"]
        if not _same_number(shell["relative_l2_error"], shell_relative):
            raise ValueError(f"{run['id']} stores a stale analytic-shell error")
        loops = metrics["ampere_loops"]
        if len(loops) != len(comparison["ampere_loops"]):
            raise ValueError(f"{run['id']} changes the Ampere-loop count")

        acceptance = benchmark["acceptance"]
        source = metrics["source"]
        prefix = run["id"]
        gates.extend(
            [
                _gate(
                    f"{prefix}:primary-reported-converged",
                    0.0 if run["solver"]["reported_converged"] else 1.0,
                    0.0,
                    unit="boolean-failure-count",
                ),
                _gate(
                    f"{prefix}:primary-relative-residual",
                    run["solver"]["final_relative_residual"],
                    acceptance["linear_relative_residual"],
                ),
                _gate(
                    f"{prefix}:mass-riesz-relative-residual",
                    source["riesz_mass_solve"]["final_relative_residual"],
                    acceptance["mass_riesz_relative_residual"],
                ),
                _gate(
                    f"{prefix}:callback-inner-current",
                    abs(source["callback_inner_current_a"] - current) / current,
                    acceptance["callback_current_relative_error"],
                ),
                _gate(
                    f"{prefix}:callback-return-current",
                    abs(source["callback_return_current_a"] + current) / current,
                    acceptance["callback_current_relative_error"],
                ),
                _gate(
                    f"{prefix}:callback-net-current",
                    abs(source["callback_net_current_a"]) / current,
                    acceptance["callback_current_relative_error"],
                ),
                _gate(
                    f"{prefix}:clean-inner-current",
                    abs(source["clean_inner_current_a"] - current) / current,
                    acceptance["projected_current_relative_error"],
                ),
                _gate(
                    f"{prefix}:clean-return-current",
                    abs(source["clean_return_current_a"] + current) / current,
                    acceptance["projected_current_relative_error"],
                ),
                _gate(
                    f"{prefix}:clean-net-current",
                    abs(source["clean_net_current_a"]) / current,
                    acceptance["net_current_relative_error"],
                ),
                _gate(
                    f"{prefix}:source-rhs-gradient-compatibility",
                    metrics["norms"][
                        "source_rhs_gradient_compatibility_relative_algebraic"
                    ],
                    acceptance["source_rhs_gradient_compatibility"],
                ),
                _gate(
                    f"{prefix}:clean-weak-divergence",
                    metrics["norms"]["J_clean_weak_divergence_relative_algebraic"],
                    acceptance["clean_weak_divergence_relative_residual"],
                ),
                _gate(
                    f"{prefix}:div-B",
                    metrics["norms"]["div_B_relative_l2"],
                    acceptance["div_b_relative_l2"],
                ),
                _gate(
                    f"{prefix}:gauge-gradient-orthogonality",
                    metrics["norms"]["gauge_gradient_orthogonality_relative_algebraic"],
                    acceptance["gauge_gradient_orthogonality_relative"],
                ),
                _gate(
                    f"{prefix}:analytic-shell-B",
                    shell_relative,
                    acceptance["analytic_shell_b_relative_l2_error"],
                ),
            ]
        )
        for raw_loop, loop_specification in zip(
            loops, comparison["ampere_loops"], strict=True
        ):
            if not _same_number(raw_loop["radius_m"], loop_specification["radius_m"]):
                raise ValueError(f"{run['id']} changes an Ampere-loop radius")
            if not _same_number(raw_loop["z_m"], loop_specification["z_m"]):
                raise ValueError(f"{run['id']} changes an Ampere-loop z position")
            expected = analytic_enclosed_current_a(
                benchmark, loop_specification["radius_m"]
            )
            observed = raw_loop["observed_current_2x_quadrature_a"]
            quadrature_change = abs(observed - raw_loop["observed_current_a"]) / current
            gates.extend(
                [
                    _gate(
                        f"{prefix}:{loop_specification['id']}:Ampere-current",
                        abs(observed - expected) / current,
                        acceptance["ampere_current_relative_error"],
                    ),
                    _gate(
                        f"{prefix}:{loop_specification['id']}:Ampere-quadrature",
                        quadrature_change,
                        acceptance["ampere_quadrature_relative_change"],
                    ),
                ]
            )

    mesh_runs = result["runs"][:3]
    domain_runs = result["runs"][3:]
    mesh_comparisons = [
        _comparison(coarser, finer, current) for coarser, finer in pairwise(mesh_runs)
    ]
    domain_comparisons = [
        _comparison(coarser, finer, current) for coarser, finer in pairwise(domain_runs)
    ]
    if result["mesh_comparisons"] != mesh_comparisons:
        raise ValueError("stored mesh comparisons do not reproduce")
    if result["domain_comparisons"] != domain_comparisons:
        raise ValueError("stored domain comparisons do not reproduce")
    if result["hashes"]["comparison_data_sha256"] != _comparison_hash(result):
        raise ValueError("straight-conductor comparison-data hash is stale")
    for comparison in mesh_comparisons:
        gates.append(
            _gate(
                f"mesh:{comparison['coarser_id']}->{comparison['finer_id']}",
                comparison["max_observable_relative_change"],
                benchmark["acceptance"]["mesh_observable_relative_change"],
            )
        )
    for comparison in domain_comparisons:
        gates.append(
            _gate(
                f"domain:{comparison['coarser_id']}->{comparison['finer_id']}",
                comparison["max_observable_relative_change"],
                benchmark["acceptance"]["domain_observable_relative_change"],
            )
        )

    failed = [gate for gate in gates if not gate["passed"]]
    status = "accepted" if not failed else "rejected"
    report = {
        "$schema": (
            "../../schemas/mfem-straight-conductor-validation-report.schema.json"
        ),
        "schema_version": "mfem-straight-conductor-validation-report/v0",
        "status": status,
        "claim_level": (
            "analytic-integration-accepted"
            if status == "accepted"
            else "diagnostic-only"
        ),
        "benchmark": {
            "id": benchmark["id"],
            "sha256": sha256_json(benchmark),
        },
        "gates": gates,
        "limitations": [
            (
                "The axial direction is topologically periodic; this is not a "
                "finite open wire."
            ),
            (
                "The coaxial return is an analytic source closure, not the "
                "diode release circuit."
            ),
            (
                "No semiconductor current field is transferred or rescaled by "
                "this benchmark."
            ),
            (
                "A is a gauge representative and is not compared pointwise to "
                "an analytic A."
            ),
        ],
    }
    Draft202012Validator(load_json(REPORT_SCHEMA)).validate(report)
    final = copy.deepcopy(result)
    final["validation"] = {
        "status": status,
        "report_sha256": sha256_json(report),
        "gate_count": len(gates),
        "failed_gate_count": len(failed),
    }
    return final, report


def generate_study(benchmark_path: Path, output_dir: Path) -> dict[str, Any]:
    """Run all six configurations serially after a solve-admitting preflight."""
    benchmark = load_benchmark(benchmark_path)
    preflight = preflight_study(benchmark_path)
    if preflight["status"] != "ready-no-solve-run":
        raise ValueError(
            "adapter image is not pinned; build it, freeze its image ID in the "
            "benchmark, and rerun preflight before solving"
        )
    output_dir.mkdir(parents=True, exist_ok=True)
    runs: list[dict[str, Any]] = []
    try:
        for study, configuration in _configurations(benchmark):
            runs.append(
                _docker_run_configuration(
                    benchmark,
                    configuration,
                    study,
                    output_dir / "raw" / configuration["id"],
                )
            )
    except ConfigurationExecutionError as error:
        failure = {
            "$schema": (
                "../../schemas/"
                "mfem-straight-conductor-study-execution-failure.schema.json"
            ),
            "schema_version": "mfem-straight-conductor-study-execution-failure/v0",
            "status": "rejected",
            "benchmark": {
                "id": benchmark["id"],
                "sha256": sha256_json(benchmark),
            },
            "completed_configuration_ids": [run["id"] for run in runs],
            "failure": error.record,
        }
        Draft202012Validator(load_json(STUDY_FAILURE_SCHEMA)).validate(failure)
        write_json(output_dir / "study-execution-failure.json", failure)
        (output_dir / "README.md").write_text(
            "# Rejected MFEM straight-conductor execution\n\n"
            f"The frozen configuration `{error.record['configuration_id']}` "
            f"failed with `{error.record['reason']}`. No analytic acceptance "
            "claim is made and later configurations were not run.\n",
            encoding="utf-8",
        )
        _write_checksums(output_dir, ["README.md", "study-execution-failure.json"])
        raise

    current = benchmark["source"]["current_a"]
    result = {
        "$schema": "../../schemas/mfem-straight-conductor-study-result.schema.json",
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
            for coarser, finer in pairwise(runs[:3])
        ],
        "domain_comparisons": [
            _comparison(coarser, finer, current)
            for coarser, finer in pairwise(runs[3:])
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
    write_json(output_dir / "study-result.pending.json", result)
    final, report = validate_result(benchmark, result)
    write_json(output_dir / "validation-report.json", report)
    write_json(output_dir / "study-result.json", final)
    (output_dir / "README.md").write_text(
        "# MFEM periodic straight-conductor analytic study\n\n"
        f"Result: `{report['status']}` with {len(report['gates'])} frozen gates. "
        "This analytic integration case uses a periodic coaxial return and "
        "does not claim a diode self-field solve.\n",
        encoding="utf-8",
    )
    _write_checksums(
        output_dir,
        [
            "README.md",
            "study-result.json",
            "study-result.pending.json",
            "validation-report.json",
        ],
    )
    return final


def validate_file(benchmark_path: Path, input_path: Path) -> dict[str, Any]:
    """Reopen hashes and recompute a retained result without trusting status."""
    benchmark = load_benchmark(benchmark_path)
    result = load_json(input_path)
    for run in result["runs"]:
        raw_dir = (ROOT / run["raw_output_path"]).resolve()
        try:
            raw_dir.relative_to(ROOT.resolve())
        except ValueError as error:
            raise ValueError("raw-output path escapes the repository") from error
        for name, expected_hash in run["hashes"].items():
            path = raw_dir / name
            if not path.is_file():
                raise ValueError(f"raw straight-conductor artifact is missing: {path}")
            if _file_sha256(path) != expected_hash:
                raise ValueError(f"raw straight-conductor hash mismatch: {path}")
    original_validation = result["validation"]
    pending = copy.deepcopy(result)
    pending["validation"] = {
        "status": "pending",
        "report_sha256": None,
        "gate_count": 0,
        "failed_gate_count": 0,
    }
    final, report = validate_result(benchmark, pending)
    if original_validation != final["validation"]:
        raise ValueError("stored straight-conductor validation does not reproduce")
    return report


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="physics-vis-mfem-straight-conductor")
    subparsers = parser.add_subparsers(dest="command", required=True)
    preflight_parser = subparsers.add_parser("preflight")
    preflight_parser.add_argument("--benchmark", type=Path, required=True)
    generate_parser = subparsers.add_parser("generate")
    generate_parser.add_argument("--benchmark", type=Path, required=True)
    generate_parser.add_argument("--output-dir", type=Path, required=True)
    validate_parser = subparsers.add_parser("validate")
    validate_parser.add_argument("--benchmark", type=Path, required=True)
    validate_parser.add_argument("--input", type=Path, required=True)
    arguments = parser.parse_args(argv)
    if arguments.command == "preflight":
        result = preflight_study(arguments.benchmark)
        print(json.dumps(result, indent=2, sort_keys=True))
        return 0
    if arguments.command == "generate":
        result = generate_study(arguments.benchmark, arguments.output_dir)
        print(
            f"{result['validation']['status']}: "
            f"{arguments.output_dir / 'study-result.json'}"
        )
        return 0 if result["validation"]["status"] == "accepted" else 2
    report = validate_file(arguments.benchmark, arguments.input)
    print(f"{report['status']}: {len(report['gates'])} gates")
    return 0 if report["status"] == "accepted" else 2


if __name__ == "__main__":
    raise SystemExit(main())
