"""Pinned MFEM/Tesla integration probes and analytic magnetostatics study."""

from __future__ import annotations

import argparse
import copy
import json
import math
import os
import platform
import re
import subprocess
from itertools import pairwise
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator

from .io import load_json, sha256_bytes, sha256_json, write_json
from .magnetics_mesh import generate_annular_loop_mesh
from .magnetics_oracle import (
    compact_analytic_bz_segment_average_t,
    compact_analytic_bz_t,
    compact_midpoint_current_density_a_per_m2,
    compact_source_audit,
)

ROOT = Path(__file__).resolve().parents[2]
BENCHMARK_SCHEMA = ROOT / "schemas" / "magnetics-benchmark.schema.json"
BENCHMARK_V1_SCHEMA = ROOT / "schemas" / "magnetics-benchmark-v1.schema.json"
RESULT_SCHEMA = ROOT / "schemas" / "magnetics-study-result.schema.json"
REPORT_SCHEMA = ROOT / "schemas" / "validation-report.schema.json"
DOCKERFILE = ROOT / "magnetics" / "Dockerfile.mfem"
ADAPTER_SOURCE = ROOT / "magnetics" / "annular_loop_adapter.cpp"
ACCESSOR_PATCH = ROOT / "magnetics" / "tesla-accessors.patch"
DIRECT_SOURCE_PATCH = ROOT / "magnetics" / "tesla-direct-source-rhs.patch"
MESH_SOURCE = ROOT / "src" / "physics_visualisations" / "magnetics_mesh.py"
LIFECYCLE_AUDIT = ROOT / "magnetics" / "tesla-lifecycle-audit.json"
ORACLE_SOURCE = ROOT / "src" / "physics_visualisations" / "magnetics_oracle.py"

ITERATIONS_RE = re.compile(r"(?:PCG|GMRES) Iterations = (\d+)")
RESIDUAL_RE = re.compile(r"Final (?:PCG|GMRES) Relative Residual Norm = ([+\-0-9.eE]+)")
DOF_RE = re.compile(r"Number of H\((?:Curl|Div)\)\s+unknowns: (\d+)")
H1_DOF_RE = re.compile(r"Number of H1\s+unknowns: (\d+)")


RIESZ_SOURCE_REPRESENTATION = (
    "callback H(curl) mass Riesz, upstream DivergenceFreeProjector, "
    "upstream H(curl) mass dual"
)

V6_ACTIVE_ACCEPTANCE = {
    "ampere_quadrature_relative_change": 0.01,
    "source_rhs_gradient_compatibility": 1e-10,
    "mass_riesz_relative_residual": 1e-10,
    "clean_weak_divergence_relative_residual": 1e-10,
    "div_b_relative_l2": 1e-10,
    "linear_relative_residual": 1e-10,
    "analytic_segment_bz_relative_error": 0.01,
    "mesh_segment_bz_relative_change": 0.01,
    "air_domain_segment_bz_relative_change": 0.01,
}


class ConfigurationExecutionError(RuntimeError):
    """A solver process failed after its exact command had been frozen."""

    def __init__(self, record: dict[str, Any]) -> None:
        super().__init__(record["message"])
        self.record = record


def _is_riesz_successor(benchmark: dict[str, Any]) -> bool:
    return (
        benchmark["discretization"].get("source_rhs_representation")
        == RIESZ_SOURCE_REPRESENTATION
    )


def load_benchmark(path: Path) -> dict[str, Any]:
    benchmark = load_json(path)
    schema_by_version = {
        "magnetics-benchmark/v0": BENCHMARK_SCHEMA,
        "magnetics-benchmark/v1": BENCHMARK_V1_SCHEMA,
    }
    try:
        schema_path = schema_by_version[benchmark["schema_version"]]
    except KeyError as error:
        raise ValueError("unsupported magnetics benchmark schema") from error
    Draft202012Validator(load_json(schema_path)).validate(benchmark)
    source = benchmark["source"]
    if source["outer_radius_m"] <= source["inner_radius_m"]:
        raise ValueError("outer source radius must exceed inner radius")
    if source["axial_max_m"] <= source["axial_min_m"]:
        raise ValueError("source axial maximum must exceed its minimum")
    if source.get("profile") == "smooth-compact-polynomial-cross-section":
        if "oracle" not in benchmark["dependency"]:
            raise ValueError("compact source requires an independent oracle dependency")
        if "oracle_decimal_digits" not in benchmark["discretization"]:
            raise ValueError("compact source requires frozen oracle decimal digits")
    maximum_source_radius = math.hypot(
        source["outer_radius_m"],
        max(abs(source["axial_min_m"]), abs(source["axial_max_m"])),
    )
    for study_name, configurations in benchmark["studies"].items():
        for configuration in configurations:
            if configuration["air_radius_m"] <= maximum_source_radius:
                raise ValueError(
                    f"{study_name}/{configuration['id']} does not enclose source"
                )
    ampere_contour = benchmark["physics"].get("ampere_contour_xz_m")
    if ampere_contour is not None:
        x_min, x_max, z_min, z_max = ampere_contour
        if not (
            0.0 < x_min < source["inner_radius_m"]
            and x_max > source["outer_radius_m"]
            and z_min < source["axial_min_m"]
            and z_max > source["axial_max_m"]
        ):
            raise ValueError("Ampere contour must strictly enclose the source section")
        contour_radius = max(
            math.hypot(x_position, z_position)
            for x_position in (x_min, x_max)
            for z_position in (z_min, z_max)
        )
        for study_name, configurations in benchmark["studies"].items():
            for configuration in configurations:
                if contour_radius >= configuration["air_radius_m"]:
                    raise ValueError(
                        f"{study_name}/{configuration['id']} does not enclose "
                        "Ampere contour"
                    )
    return benchmark


def _solver_dependency(benchmark: dict[str, Any]) -> dict[str, Any]:
    dependency = benchmark["dependency"]
    nested_solver = dependency.get("solver")
    return nested_solver if isinstance(nested_solver, dict) else dependency


def analytic_bz_t(benchmark: dict[str, Any], z_m: float) -> float:
    """Independent free-space on-axis Bz of the frozen annular source."""
    source = benchmark["source"]
    if source.get("profile") == "smooth-compact-polynomial-cross-section":
        return compact_analytic_bz_t(
            source,
            permeability_h_per_m=benchmark["physics"]["permeability_h_per_m"],
            z_m=z_m,
            decimal_digits=benchmark["discretization"]["oracle_decimal_digits"],
        )
    inner = source["inner_radius_m"]
    outer = source["outer_radius_m"]
    z_min = source["axial_min_m"]
    z_max = source["axial_max_m"]
    area = (outer - inner) * (z_max - z_min)
    current_density = source["current_a"] / area

    def radial_primitive(offset: float, radius: float) -> float:
        if offset == 0.0:
            return 0.0
        return offset * math.asinh(radius / abs(offset))

    upper_offset = z_m - z_min
    lower_offset = z_m - z_max
    radial_integral = (
        radial_primitive(upper_offset, outer)
        - radial_primitive(upper_offset, inner)
        - radial_primitive(lower_offset, outer)
        + radial_primitive(lower_offset, inner)
    )
    return (
        0.5
        * benchmark["physics"]["permeability_h_per_m"]
        * current_density
        * radial_integral
    )


def _run_command(
    command: list[str], *, timeout_s: int, cwd: Path = ROOT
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
        cwd=cwd,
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
    inspected = json.loads(completed.stdout)
    if len(inspected) != 1:
        raise RuntimeError("expected one Docker image inspection record")
    return inspected[0]


def _solver_summary(log: str, threshold: float) -> dict[str, Any]:
    iterations = ITERATIONS_RE.findall(log)
    residuals = RESIDUAL_RE.findall(log)
    if not iterations or not residuals:
        raise ValueError("MFEM log did not contain the Tesla PCG summary")
    final_residual = float(residuals[-1])
    return {
        "iterations": int(iterations[-1]),
        "final_relative_residual": final_residual,
        "reported_converged": math.isfinite(final_residual)
        and final_residual <= threshold,
    }


def _file_sha256(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def _write_checksums(directory: Path, names: list[str]) -> None:
    lines = [f"{_file_sha256(directory / name)}  {name}\n" for name in names]
    (directory / "SHA256SUMS").write_text("".join(lines), encoding="utf-8")


def _record_configuration_failure(
    output_dir: Path,
    *,
    configuration_id: str,
    studies: list[str],
    command: list[str],
    reason: str,
    solver_log: str,
    returncode: int | None,
    timeout_s: int,
) -> ConfigurationExecutionError:
    """Persist deterministic rejected evidence for timeout/nonzero/no-output."""
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "solver.log").write_text(solver_log, encoding="utf-8")
    existing_hashes = {
        path.name: _file_sha256(path)
        for path in sorted(output_dir.iterdir())
        if path.is_file() and path.name != "execution-failure.json"
    }
    message = f"MFEM run {configuration_id} failed ({reason})"
    record = {
        "schema_version": "magnetics-configuration-execution-failure/v0",
        "status": "rejected",
        "configuration_id": configuration_id,
        "studies": studies,
        "reason": reason,
        "message": message,
        "returncode": returncode,
        "timeout_s": timeout_s,
        "command": command,
        "artifacts": existing_hashes,
    }
    write_json(output_dir / "execution-failure.json", record)
    return ConfigurationExecutionError(record)


def generate_feasibility_probe(output_dir: Path, image: str) -> dict[str, Any]:
    output_dir.mkdir(parents=True, exist_ok=True)
    inspect = _image_inspect(image)
    image_labels = inspect.get("Config", {}).get("Labels", {}) or {}
    expected_commit = "d9d6526cc1749980a2ba1da16e2c1ca1e07d82ec"
    if image_labels.get("org.physics-visualisations.mfem.commit") != expected_commit:
        raise ValueError("MFEM image commit label does not match the pinned commit")

    upstream_command = [
        "docker",
        "run",
        "--rm",
        image,
        "mpirun",
        "--allow-run-as-root",
        "-np",
        "2",
        "tesla",
        "--mesh",
        "/opt/mfem-v4.9/share/mfem/data/ball-nurbs.mesh",
        "--current-ring-params",
        "0 0 -0.2 0 0 0.2 0.2 0.4 1",
        "--max-amr-iterations",
        "1",
        "--no-visualization",
        "--no-visit",
    ]
    completed = _run_command(upstream_command, timeout_s=120)
    (output_dir / "upstream-probe.log").write_text(completed.stdout, encoding="utf-8")
    if completed.returncode != 0:
        raise RuntimeError(
            f"upstream Tesla probe exited {completed.returncode}; see log"
        )
    solver = _solver_summary(completed.stdout, 1e-12)
    h1_matches = H1_DOF_RE.findall(completed.stdout)
    compatible_dofs = DOF_RE.findall(completed.stdout)
    if len(h1_matches) != 1 or len(compatible_dofs) != 2:
        raise ValueError("upstream probe did not report expected FE-space sizes")

    version_command = [
        "docker",
        "run",
        "--rm",
        image,
        "sh",
        "-lc",
        "mpirun --version; clang++ --version; cmake --version; "
        "ldd /opt/mfem-v4.9/bin/tesla; "
        "ldd /opt/mfem-v4.9/bin/mfem-annular-loop",
    ]
    versions = _run_command(version_command, timeout_s=30)
    if versions.returncode != 0:
        raise RuntimeError("could not capture the pinned MFEM runtime manifest")
    (output_dir / "runtime-versions.log").write_text(versions.stdout, encoding="utf-8")

    # Audit of upstream MFEM 4.9 tesla.cpp current_ring lines 475-480. Its
    # vector ju has magnitude r, so the parameter called current does not
    # produce a constant-magnitude J_phi or integrate to that current.
    upstream_inner = 0.2
    upstream_outer = 0.4
    upstream_height = 0.4
    upstream_parameter_a = 1.0
    upstream_cross_section_integral = (
        upstream_parameter_a * (upstream_inner + upstream_outer) / 2.0
    )
    source_audit = {
        "schema_version": "mfem-upstream-source-audit/v0",
        "source_file": "miniapps/electromagnetics/tesla.cpp",
        "source_lines": "430-481 at the pinned commit",
        "finding": (
            "upstream ju has magnitude radius, so |J| is proportional to "
            "radius and the advertised current parameter is not the SI "
            "cross-section integral of J_phi"
        ),
        "upstream_parameters": {
            "inner_radius": upstream_inner,
            "outer_radius": upstream_outer,
            "height": upstream_height,
            "current_parameter": upstream_parameter_a,
        },
        "magnitude_at_inner_radius": upstream_parameter_a
        * upstream_inner
        / (upstream_height * (upstream_outer - upstream_inner)),
        "magnitude_at_outer_radius": upstream_parameter_a
        * upstream_outer
        / (upstream_height * (upstream_outer - upstream_inner)),
        "cross_section_integral": upstream_cross_section_integral,
        "requested_current": upstream_parameter_a,
        "project_disposition": "not-used-as-physical-source",
    }
    write_json(output_dir / "source-normalization-audit.json", source_audit)

    result = {
        "schema_version": "mfem-feasibility/v0",
        "status": "feasibility-only",
        "claim": (
            "The exact pinned CPU/MPI/Hypre/MFEM stack builds and executes "
            "the upstream Tesla ring example; this is not magnetic physics "
            "acceptance and is not a semiconductor-current transfer."
        ),
        "image": {
            "tag": image,
            "id": inspect["Id"],
            "repo_digests": inspect.get("RepoDigests", []),
            "base_image_digest": (
                "sha256:eccc2ccc8b6d6cf14fec979b1eb1fe994c89c23f2f86180c95ef7e527808ab7f"
            ),
            "labels": image_labels,
        },
        "mfem": {
            "version": "4.9",
            "commit": expected_commit,
            "archive_sha256": (
                "5088f518d830086b5d8a809258cac031e87e71b8b243a2c1f5e985e4cc3b5539"
            ),
            "license": "BSD-3-Clause",
        },
        "upstream_probe": {
            "command": upstream_command,
            "mpi_ranks": 2,
            "h1_dofs": int(h1_matches[0]),
            "hcurl_dofs": int(compatible_dofs[0]),
            "hdiv_dofs": int(compatible_dofs[1]),
            "solver": solver,
            "log": "upstream-probe.log",
        },
        "source_normalization_audit": "source-normalization-audit.json",
        "runtime_versions": "runtime-versions.log",
        "host": {
            "platform": platform.platform(),
            "python": platform.python_version(),
        },
        "limitations": [
            "The upstream current_ring callback is not used as a physical oracle.",
            "No analytic B-field, mesh refinement, or air-domain gate is proved here.",
            "No cropped diode current is admitted as a magnetostatic source.",
        ],
    }
    write_json(output_dir / "probe-result.json", result)
    (output_dir / "README.md").write_text(
        "# MFEM runtime feasibility probe\n\n"
        "Question: does the exact pinned CPU/MPI/Hypre/MFEM image build and "
        "execute pristine upstream Tesla?\n\n"
        f"Result: `{result['status']}`. The two-rank probe used image "
        f"`{inspect['Id']}`, reported {solver['iterations']} primary iterations "
        f"and final relative residual `{solver['final_relative_residual']:.17g}`. "
        "This proves runtime feasibility only; it does not accept magnetic "
        "physics or semiconductor-current transfer.\n",
        encoding="utf-8",
    )
    _write_checksums(
        output_dir,
        [
            "README.md",
            "probe-result.json",
            "runtime-versions.log",
            "source-normalization-audit.json",
            "upstream-probe.log",
        ],
    )
    return result


def _docker_run_configuration(
    benchmark: dict[str, Any],
    configuration: dict[str, Any],
    studies: list[str],
    output_dir: Path,
    *,
    mesh_size_policy: str | None = None,
    association_correct_diagnostics: bool = False,
    source_rhs_mode: str = "direct",
) -> dict[str, Any]:
    output_dir.mkdir(parents=True, exist_ok=True)
    execution = benchmark["execution"]
    source = benchmark["source"]
    probes = [
        coordinate
        for probe in benchmark["probes"]
        for coordinate in probe["position_m"]
    ]
    probe_argument = " ".join(format(value, ".17g") for value in probes)
    ampere_contour = benchmark["physics"].get("ampere_contour_xz_m")
    ampere_argument = (
        " ".join(format(value, ".17g") for value in ampere_contour)
        if ampere_contour is not None
        else None
    )
    conformal_mesh = (
        benchmark["geometry"]["mesh_source"] == "generated-per-configuration"
    )
    mesh_audit: dict[str, Any] | None = None
    if conformal_mesh:
        mesh_path = output_dir / "input.msh"
        mesh_audit = generate_annular_loop_mesh(
            output_path=mesh_path,
            air_radius_m=configuration["air_radius_m"],
            inner_radius_m=source["inner_radius_m"],
            outer_radius_m=source["outer_radius_m"],
            axial_min_m=source["axial_min_m"],
            axial_max_m=source["axial_max_m"],
            source_mesh_size_m=configuration["source_mesh_size_m"],
            air_mesh_size_m=configuration["air_mesh_size_m"],
            mesh_size_policy=mesh_size_policy or "boundary-points",
        )
        solver_mesh_path = "/work/output/input.msh"
        uniform_refinements = 0
    else:
        solver_mesh_path = benchmark["geometry"]["mesh_source"]
        uniform_refinements = configuration["uniform_refinements"]
    command = [
        "docker",
        "run",
        "--rm",
        "--volume",
        f"{output_dir.resolve()}:/work/output",
        execution["image_tag"],
        "mpirun",
        "--allow-run-as-root",
        "-np",
        str(execution["mpi_ranks"]),
        "mfem-annular-loop",
        "--mesh",
        solver_mesh_path,
        "--output-directory",
        "/work/output",
        "--order",
        str(benchmark["discretization"]["fe_order"]),
        "--uniform-refinements",
        str(uniform_refinements),
        "--air-radius-m",
        format(configuration["air_radius_m"], ".17g"),
        "--inner-radius-m",
        format(source["inner_radius_m"], ".17g"),
        "--outer-radius-m",
        format(source["outer_radius_m"], ".17g"),
        "--axial-min-m",
        format(source["axial_min_m"], ".17g"),
        "--axial-max-m",
        format(source["axial_max_m"], ".17g"),
        "--current-a",
        format(source["current_a"], ".17g"),
        "--cross-section-points",
        str(benchmark["discretization"]["cross_section_quadrature_points_per_axis"]),
        "--probe-points",
        probe_argument,
    ]
    if source.get("profile") == "smooth-compact-polynomial-cross-section":
        command[
            command.index("--cross-section-points") : command.index(
                "--cross-section-points"
            )
        ] = [
            "--smooth-compact-source",
            "--compact-normalization-coefficient",
            format(source["normalization_coefficient"], ".17g"),
        ]
    if association_correct_diagnostics:
        if source_rhs_mode not in {"direct", "riesz-projected"}:
            raise ValueError(
                f"unsupported diagnostic source RHS mode {source_rhs_mode!r}"
            )
        source_options = (
            ["--direct-source-rhs", "--no-riesz-projected-source-rhs"]
            if source_rhs_mode == "direct"
            else ["--projected-source-rhs", "--riesz-projected-source-rhs"]
        )
        command[
            command.index("--cross-section-points") : command.index(
                "--cross-section-points"
            )
        ] = [
            *source_options,
            "--axial-segment-length-m",
            format(
                benchmark["discretization"].get("axial_segment_length_m", 0.01),
                ".17g",
            ),
            "--axial-segment-points",
            str(benchmark["discretization"].get("axial_segment_points", 128)),
        ]
    else:
        command[
            command.index("--cross-section-points") : command.index(
                "--cross-section-points"
            )
        ] = ["--projected-source-rhs", "--no-riesz-projected-source-rhs"]
    if ampere_argument is not None:
        ampere_options = [
            "--ampere-contour-xz",
            ampere_argument,
            "--ampere-points-per-side",
            str(benchmark["discretization"]["ampere_points_per_side"]),
        ]
        command[command.index("--probe-points") : command.index("--probe-points")] = (
            ampere_options
        )
    if conformal_mesh:
        command.insert(command.index("--output-directory"), "--mesh-is-si")
    timeout_s = benchmark["execution"]["run_timeout_s"]
    try:
        completed = _run_command(command, timeout_s=timeout_s)
    except subprocess.TimeoutExpired as error:
        captured = error.stdout or ""
        if isinstance(captured, bytes):
            captured = captured.decode("utf-8", errors="replace")
        raise _record_configuration_failure(
            output_dir,
            configuration_id=configuration["id"],
            studies=studies,
            command=command,
            reason="timeout",
            solver_log=captured,
            returncode=None,
            timeout_s=timeout_s,
        ) from error
    (output_dir / "solver.log").write_text(completed.stdout, encoding="utf-8")
    if completed.returncode != 0:
        raise _record_configuration_failure(
            output_dir,
            configuration_id=configuration["id"],
            studies=studies,
            command=command,
            reason="nonzero-exit",
            solver_log=completed.stdout,
            returncode=completed.returncode,
            timeout_s=timeout_s,
        )
    metrics_path = output_dir / "metrics.json"
    if not metrics_path.exists():
        raise _record_configuration_failure(
            output_dir,
            configuration_id=configuration["id"],
            studies=studies,
            command=command,
            reason="missing-metrics",
            solver_log=completed.stdout,
            returncode=completed.returncode,
            timeout_s=timeout_s,
        )
    metrics = load_json(metrics_path)
    if association_correct_diagnostics:
        mass_solve = metrics["source"]["riesz_mass_solve"]
        mass_solve["reported_converged"] = (
            source_rhs_mode == "riesz-projected"
            and math.isfinite(mass_solve["final_relative_residual"])
            and mass_solve["final_relative_residual"]
            <= mass_solve["relative_tolerance"]
            and mass_solve["iterations"] <= mass_solve["maximum_iterations"]
        )
    for probe, probe_specification in zip(
        metrics["probes"], benchmark["probes"], strict=True
    ):
        probe["id"] = probe_specification["id"]
        probe["analytic_bz_oracle"] = probe_specification["analytic_bz_oracle"]
        if probe_specification["analytic_bz_oracle"]:
            exact = analytic_bz_t(benchmark, probe["position_m"][2])
            probe["analytic_bz_t"] = exact
            probe["bz_relative_error"] = abs(probe["B_t"][2] - exact) / abs(exact)
            if association_correct_diagnostics:
                segment_exact = compact_analytic_bz_segment_average_t(
                    source,
                    permeability_h_per_m=benchmark["physics"]["permeability_h_per_m"],
                    center_z_m=probe["position_m"][2],
                    segment_length_m=probe["axial_segment_length_m"],
                    decimal_digits=benchmark["discretization"]["oracle_decimal_digits"],
                )
                probe["analytic_axial_segment_average_bz_t"] = segment_exact
                probe["axial_segment_bz_relative_error"] = abs(
                    probe["axial_segment_average_Bz_t"] - segment_exact
                ) / abs(segment_exact)
    solver = _solver_summary(
        completed.stdout, benchmark["discretization"]["linear_relative_tolerance"]
    )
    raw_names = [
        "A.gf",
        "B.gf",
        "H.gf",
        "J-raw.gf",
        "J.gf",
        "mesh.mesh",
        "metrics.json",
        "solver.log",
    ]
    if conformal_mesh:
        raw_names.extend(["input.msh", "input.audit.json", "input.log"])
    hashes = {name: _file_sha256(output_dir / name) for name in raw_names}
    run = {
        "id": configuration["id"],
        "studies": studies,
        "metrics": metrics,
        "solver": solver,
        "raw_output_path": str(output_dir.resolve().relative_to(ROOT)),
        "hashes": hashes,
        "command": command,
        "configuration": copy.deepcopy(configuration),
    }
    if mesh_audit is not None:
        run["mesh_audit"] = mesh_audit
    return run


def _comparison(
    coarser: dict[str, Any], finer: dict[str, Any], benchmark: dict[str, Any]
) -> dict[str, Any]:
    riesz_successor = _is_riesz_successor(benchmark)
    observable_key = "axial_segment_average_Bz_t" if riesz_successor else "B_t"
    changes: dict[str, float] = {}
    for probe_specification in benchmark["probes"]:
        if not probe_specification["analytic_bz_oracle"]:
            continue
        probe_id = probe_specification["id"]
        coarse_probe = next(
            probe for probe in coarser["metrics"]["probes"] if probe["id"] == probe_id
        )
        fine_probe = next(
            probe for probe in finer["metrics"]["probes"] if probe["id"] == probe_id
        )
        coarse_value = (
            coarse_probe[observable_key]
            if riesz_successor
            else coarse_probe[observable_key][2]
        )
        fine_value = (
            fine_probe[observable_key]
            if riesz_successor
            else fine_probe[observable_key][2]
        )
        denominator = max(abs(fine_value), abs(coarse_value), 1e-300)
        changes[probe_id] = abs(fine_value - coarse_value) / denominator
    comparison = {
        "coarser_id": coarser["id"],
        "finer_id": finer["id"],
        "probe_relative_changes": changes,
    }
    if riesz_successor:
        comparison.update(
            {
                "observable": observable_key,
                "max_observable_relative_change": max(changes.values()),
            }
        )
    else:
        comparison["max_bz_relative_change"] = max(changes.values())
    return comparison


def _expected_v6_runs(
    benchmark: dict[str, Any],
) -> list[tuple[str, dict[str, Any]]]:
    return [
        (study, configuration)
        for study in ("mesh", "air_domain")
        for configuration in benchmark["studies"][study]
    ]


def _same_number(observed: float, expected: float) -> bool:
    return math.isfinite(observed) and math.isclose(
        observed, expected, rel_tol=1e-14, abs_tol=0.0
    )


def _recompute_v6_evidence(
    benchmark: dict[str, Any], result: dict[str, Any]
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Recompute every v6 derived oracle error and study comparison.

    Stored derived numbers are checked for reproducibility but are never used as
    acceptance evidence. The raw per-run segment functional is the comparison
    input.
    """
    expected_runs = _expected_v6_runs(benchmark)
    runs = result["runs"]
    if len(runs) != len(expected_runs):
        raise ValueError("v6 result does not contain every frozen configuration")

    source = benchmark["source"]
    segment_length = benchmark["discretization"]["axial_segment_length_m"]
    for run, (study, configuration) in zip(runs, expected_runs, strict=True):
        if run["id"] != configuration["id"]:
            raise ValueError("v6 run order/id does not match the frozen study")
        if run["studies"] != [study]:
            raise ValueError(f"v6 run {run['id']} has the wrong study identity")
        if run["configuration"] != configuration:
            raise ValueError(f"v6 run {run['id']} changes its frozen configuration")
        command = run["command"]
        required_switches = {
            "--mesh-is-si",
            "--projected-source-rhs",
            "--riesz-projected-source-rhs",
        }
        if not required_switches.issubset(command) or "--direct-source-rhs" in command:
            raise ValueError(f"v6 run {run['id']} did not select the Riesz source path")
        for option, expected in (
            ("--order", str(benchmark["discretization"]["fe_order"])),
            ("--air-radius-m", format(configuration["air_radius_m"], ".17g")),
            (
                "--axial-segment-length-m",
                format(segment_length, ".17g"),
            ),
            (
                "--axial-segment-points",
                str(benchmark["discretization"]["axial_segment_points"]),
            ),
        ):
            if option not in command or command[command.index(option) + 1] != expected:
                raise ValueError(f"v6 run {run['id']} changes command option {option}")

        mesh_audit = run["mesh_audit"]
        audit_geometry = mesh_audit["geometry"]
        audit_policy = mesh_audit["mesh_policy"]
        for key in (
            "air_radius_m",
            "inner_radius_m",
            "outer_radius_m",
            "axial_min_m",
            "axial_max_m",
        ):
            expected = configuration[key] if key == "air_radius_m" else source[key]
            if not _same_number(audit_geometry[key], expected):
                raise ValueError(f"v6 run {run['id']} mesh audit changes {key}")
        for key in ("source_mesh_size_m", "air_mesh_size_m"):
            if not _same_number(audit_policy[key], configuration[key]):
                raise ValueError(f"v6 run {run['id']} mesh audit changes {key}")
        if (
            audit_policy["mesh_size_policy"]
            != benchmark["discretization"]["mesh_size_policy"]
        ):
            raise ValueError(f"v6 run {run['id']} changes the mesh-size policy")
        generator = mesh_audit["generator"]
        mesh_dependency = benchmark["dependency"]["mesh_generator"]
        if (
            generator["name"] != mesh_dependency["name"]
            or generator["version"] != mesh_dependency["version"]
            or generator["threads"] != benchmark["execution"]["threads"]
        ):
            raise ValueError(f"v6 run {run['id']} changes the frozen mesh generator")
        if not _same_number(
            run["metrics"]["mesh"]["air_radius_m"],
            configuration["air_radius_m"],
        ):
            raise ValueError(f"v6 run {run['id']} reports the wrong air radius")
        if not run["metrics"]["mesh"]["input_coordinates_si"]:
            raise ValueError(f"v6 run {run['id']} does not report SI mesh coordinates")

        probes = run["metrics"]["probes"]
        if len(probes) != len(benchmark["probes"]):
            raise ValueError(f"v6 run {run['id']} has the wrong probe count")
        for probe, specification in zip(probes, benchmark["probes"], strict=True):
            if probe["id"] != specification["id"]:
                raise ValueError(f"v6 run {run['id']} changes a probe identity")
            if probe["position_m"] != specification["position_m"]:
                raise ValueError(f"v6 run {run['id']} changes a probe position")
            if probe["analytic_bz_oracle"] != specification["analytic_bz_oracle"]:
                raise ValueError(f"v6 run {run['id']} changes a probe oracle flag")
            if not _same_number(probe["axial_segment_length_m"], segment_length):
                raise ValueError(f"v6 run {run['id']} changes the segment length")
            if not specification["analytic_bz_oracle"]:
                continue
            exact = compact_analytic_bz_segment_average_t(
                source,
                permeability_h_per_m=benchmark["physics"]["permeability_h_per_m"],
                center_z_m=specification["position_m"][2],
                segment_length_m=segment_length,
                decimal_digits=benchmark["discretization"]["oracle_decimal_digits"],
            )
            observed = probe["axial_segment_average_Bz_t"]
            error = abs(observed - exact) / abs(exact)
            if not _same_number(probe["analytic_axial_segment_average_bz_t"], exact):
                raise ValueError(f"v6 run {run['id']} stores a stale segment oracle")
            if not _same_number(probe["axial_segment_bz_relative_error"], error):
                raise ValueError(f"v6 run {run['id']} stores a stale segment error")

    mesh_runs = runs[:3]
    air_runs = runs[3:]
    mesh_comparisons = [
        _comparison(coarser, finer, benchmark) for coarser, finer in pairwise(mesh_runs)
    ]
    air_comparisons = [
        _comparison(coarser, finer, benchmark) for coarser, finer in pairwise(air_runs)
    ]
    if sha256_json(result["mesh_comparisons"]) != sha256_json(mesh_comparisons):
        raise ValueError("stored v6 mesh comparisons do not reproduce from run metrics")
    if sha256_json(result["air_domain_comparisons"]) != sha256_json(air_comparisons):
        raise ValueError("stored v6 air comparisons do not reproduce from run metrics")
    return mesh_comparisons, air_comparisons


def _gate(
    gate_id: str,
    observed: float,
    threshold: float,
    unit: str = "1",
    comparison: str = "<=",
) -> dict[str, Any]:
    if not math.isfinite(observed):
        passed = False
    elif comparison == "<=":
        passed = observed <= threshold
    elif comparison == ">=":
        passed = observed >= threshold
    else:
        passed = observed == threshold
    return {
        "id": gate_id,
        "passed": passed,
        "observed": observed if math.isfinite(observed) else 1e308,
        "threshold": threshold,
        "comparison": comparison,
        "unit": unit,
    }


def validate_result(
    benchmark: dict[str, Any], result: dict[str, Any]
) -> tuple[dict[str, Any], dict[str, Any]]:
    Draft202012Validator(load_json(RESULT_SCHEMA)).validate(result)
    if result["benchmark"] != {
        "id": benchmark["id"],
        "sha256": sha256_json(benchmark),
    }:
        raise ValueError("result benchmark identity does not match the frozen input")
    riesz_successor = _is_riesz_successor(benchmark)
    if riesz_successor:
        mesh_comparisons, air_comparisons = _recompute_v6_evidence(benchmark, result)
    else:
        mesh_comparisons = result["mesh_comparisons"]
        air_comparisons = result["air_domain_comparisons"]

    scientific_data = {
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
    comparison_data = {
        "mesh": mesh_comparisons,
        "air_domain": air_comparisons,
    }
    if result["hashes"]["scientific_data_sha256"] != sha256_json(scientific_data):
        raise ValueError("magnetics scientific-data hash does not reproduce")
    if result["hashes"]["comparison_data_sha256"] != sha256_json(comparison_data):
        raise ValueError("magnetics comparison-data hash does not reproduce")
    gates: list[dict[str, Any]] = []
    acceptance = benchmark["acceptance"]
    source = benchmark["source"]
    width = source["outer_radius_m"] - source["inner_radius_m"]
    height = source["axial_max_m"] - source["axial_min_m"]
    if source.get("profile") == "smooth-compact-polynomial-cross-section":
        expected_density = compact_midpoint_current_density_a_per_m2(source)
        source_integral_error = result["source_audit"][
            "integrated_current_relative_error"
        ]
    else:
        expected_density = source["current_a"] / (width * height)
        reconstructed_current = expected_density * width * height
        source_integral_error = abs(reconstructed_current - source["current_a"]) / abs(
            source["current_a"]
        )
    gates.append(
        _gate(
            "source-analytic-integral",
            source_integral_error,
            acceptance["source_integral_relative_error"],
        )
    )

    run_by_id = {run["id"]: run for run in result["runs"]}
    for run in result["runs"]:
        metrics = run["metrics"]
        callback = metrics["source"]["callback_midpoint_a_per_m2"]
        callback_error = math.sqrt(
            callback[0] ** 2 + (callback[1] - expected_density) ** 2 + callback[2] ** 2
        ) / abs(expected_density)
        gates.append(
            _gate(
                f"{run['id']}:source-callback",
                callback_error,
                acceptance["source_callback_relative_error"],
            )
        )
        if riesz_successor:
            mass_solve = metrics["source"]["riesz_mass_solve"]
            gates.append(
                _gate(
                    f"{run['id']}:mass-riesz-reported-converged",
                    1.0 if mass_solve["reported_converged"] else 0.0,
                    1.0,
                    comparison="==",
                )
            )
            gates.append(
                _gate(
                    f"{run['id']}:mass-riesz-iteration-limit",
                    float(mass_solve["iterations"]),
                    float(benchmark["discretization"]["mass_pcg_max_iterations"]),
                )
            )
            gates.append(
                _gate(
                    f"{run['id']}:mass-riesz-residual",
                    mass_solve["final_relative_residual"],
                    acceptance["mass_riesz_relative_residual"],
                )
            )
            gates.append(
                _gate(
                    f"{run['id']}:source-rhs-gradient-compatibility",
                    metrics["norms"][
                        "source_rhs_gradient_compatibility_relative_algebraic"
                    ],
                    acceptance["source_rhs_gradient_compatibility"],
                )
            )
        mesh_audit = run.get("mesh_audit")
        if mesh_audit is not None:
            gates.append(
                _gate(
                    f"{run['id']}:mesh-source-volume",
                    mesh_audit["geometry"]["source_volume_relative_error"],
                    acceptance["mesh_source_volume_relative_error"],
                )
            )
            topology = mesh_audit["topology"]
            gates.append(
                _gate(
                    f"{run['id']}:mesh-interface-count",
                    float(topology["source_interface_surface_count"]),
                    float(acceptance["mesh_interface_surface_count"]),
                    comparison="==",
                )
            )
            gates.append(
                _gate(
                    f"{run['id']}:mesh-outer-boundary-count",
                    float(topology["outer_boundary_surface_count"]),
                    float(acceptance["mesh_outer_boundary_surface_count"]),
                    comparison="==",
                )
            )
            gates.append(
                _gate(
                    f"{run['id']}:mfem-boundary-attribute-max",
                    float(metrics["mesh"]["boundary_attribute_max"]),
                    1.0,
                    comparison="==",
                )
            )
        gates.append(
            _gate(
                f"{run['id']}:linear-residual",
                run["solver"]["final_relative_residual"],
                acceptance["linear_relative_residual"],
            )
        )
        if riesz_successor:
            gates.append(
                _gate(
                    f"{run['id']}:primary-reported-converged",
                    1.0 if run["solver"]["reported_converged"] else 0.0,
                    1.0,
                    comparison="==",
                )
            )
            gates.append(
                _gate(
                    f"{run['id']}:primary-iteration-limit",
                    float(run["solver"]["iterations"]),
                    float(benchmark["discretization"]["linear_max_iterations"]),
                )
            )
        gates.append(
            _gate(
                f"{run['id']}:weak-divergence-J",
                metrics["norms"]["J_clean_weak_divergence_relative_algebraic"],
                acceptance["clean_weak_divergence_relative_residual"],
            )
        )
        gates.append(
            _gate(
                f"{run['id']}:div-B",
                metrics["norms"]["div_B_relative_l2"],
                acceptance["div_b_relative_l2"],
            )
        )
        if "clean_current_relative_error" in acceptance and not riesz_successor:
            current_error = abs(
                metrics["source"]["clean_cross_section_current_a"] - source["current_a"]
            ) / abs(source["current_a"])
            gates.append(
                _gate(
                    f"{run['id']}:clean-current",
                    current_error,
                    acceptance["clean_current_relative_error"],
                )
            )
        if "ampere_current_relative_error" in acceptance:
            ampere_error = abs(
                metrics["source"]["ampere_contour_current_a"] - source["current_a"]
            ) / abs(source["current_a"])
            gates.append(
                _gate(
                    f"{run['id']}:ampere-current",
                    ampere_error,
                    acceptance["ampere_current_relative_error"],
                )
            )
            if riesz_successor:
                ampere_values = [
                    metrics["source"]["ampere_contour_current_a"],
                    metrics["source"]["ampere_contour_current_2x_quadrature_a"],
                    metrics["source"]["ampere_contour_current_4x_quadrature_a"],
                ]
                ampere_denominator = max(
                    *(abs(value) for value in ampere_values),
                    abs(source["current_a"]),
                    1e-300,
                )
                quadrature_change = (
                    max(
                        abs(ampere_values[1] - ampere_values[0]),
                        abs(ampere_values[2] - ampere_values[1]),
                    )
                    / ampere_denominator
                )
                gates.append(
                    _gate(
                        f"{run['id']}:ampere-quadrature-repeat",
                        quadrature_change,
                        acceptance["ampere_quadrature_relative_change"],
                    )
                )
        for field_name, family in (
            ("A", "Nedelec H(curl)"),
            ("B", "Raviart-Thomas H(div)"),
            ("J", "Nedelec H(curl)"),
        ):
            spaces = metrics["spaces"][field_name]
            gates.append(
                _gate(
                    f"{run['id']}:{field_name}-space",
                    1.0 if spaces["family"] == family else 0.0,
                    1.0,
                    comparison="==",
                )
            )
            if riesz_successor:
                gates.append(
                    _gate(
                        f"{run['id']}:{field_name}-order",
                        float(spaces["order"]),
                        float(benchmark["discretization"]["fe_order"]),
                        comparison="==",
                    )
                )

    mesh_ids = [configuration["id"] for configuration in benchmark["studies"]["mesh"]]
    air_ids = [
        configuration["id"] for configuration in benchmark["studies"]["air_domain"]
    ]
    finest_mesh = run_by_id[mesh_ids[-1]]
    largest_air = run_by_id[air_ids[-1]]
    for run, label in ((finest_mesh, "fine"), (largest_air, "air-large")):
        for probe in run["metrics"]["probes"]:
            error_key = (
                "axial_segment_bz_relative_error"
                if riesz_successor
                else "bz_relative_error"
            )
            if error_key in probe:
                if riesz_successor:
                    exact = compact_analytic_bz_segment_average_t(
                        source,
                        permeability_h_per_m=benchmark["physics"][
                            "permeability_h_per_m"
                        ],
                        center_z_m=probe["position_m"][2],
                        segment_length_m=benchmark["discretization"][
                            "axial_segment_length_m"
                        ],
                        decimal_digits=benchmark["discretization"][
                            "oracle_decimal_digits"
                        ],
                    )
                    observed_error = abs(
                        probe["axial_segment_average_Bz_t"] - exact
                    ) / abs(exact)
                else:
                    observed_error = probe[error_key]
                gates.append(
                    _gate(
                        f"{label}:{probe['id']}:analytic-"
                        + ("segment-Bz" if riesz_successor else "Bz"),
                        observed_error,
                        acceptance[
                            "analytic_segment_bz_relative_error"
                            if riesz_successor
                            else "analytic_bz_relative_error"
                        ],
                    )
                )

    comparison_metric = (
        "max_observable_relative_change"
        if riesz_successor
        else "max_bz_relative_change"
    )
    gates.append(
        _gate(
            "mesh:medium-to-fine-" + ("segment-Bz" if riesz_successor else "Bz"),
            mesh_comparisons[-1][comparison_metric],
            acceptance[
                "mesh_segment_bz_relative_change"
                if riesz_successor
                else "mesh_bz_relative_change"
            ],
        )
    )
    gates.append(
        _gate(
            "mesh:decreasing-change",
            mesh_comparisons[-1][comparison_metric],
            mesh_comparisons[0][comparison_metric],
        )
    )
    gates.append(
        _gate(
            "air-domain:nominal-to-large-"
            + ("segment-Bz" if riesz_successor else "Bz"),
            air_comparisons[-1][comparison_metric],
            acceptance[
                "air_domain_segment_bz_relative_change"
                if riesz_successor
                else "air_domain_bz_relative_change"
            ],
        )
    )
    gates.append(
        _gate(
            "air-domain:decreasing-change",
            air_comparisons[-1][comparison_metric],
            air_comparisons[0][comparison_metric],
        )
    )
    if riesz_successor:
        source_l2_errors = [
            run_by_id[configuration_id]["metrics"]["norms"][
                "J_raw_callback_relative_l2_error"
            ]
            for configuration_id in mesh_ids
        ]
        for coarse_index, fine_index in pairwise(range(len(source_l2_errors))):
            gates.append(
                _gate(
                    f"mesh:{mesh_ids[fine_index]}-source-riesz-L2-decrease",
                    1.0
                    if source_l2_errors[fine_index] < source_l2_errors[coarse_index]
                    else 0.0,
                    1.0,
                    comparison="==",
                )
            )

    if riesz_successor:
        interface_warning = (
            "Smooth compact J_phi is represented by the MFEM H(curl) mass Riesz "
            "solve before upstream divergence cleaning; coefficient interpolation "
            "is not used for the accepted source path."
        )
    elif source.get("profile") == "smooth-compact-polynomial-cross-section":
        interface_warning = (
            "Smooth compact J_phi vanishes on every source interface; its Cartesian "
            "components are still projected into the declared Nedelec H(curl) space."
        )
    elif benchmark["geometry"]["mesh_source"] == "generated-per-configuration":
        interface_warning = (
            "Uniform J_phi is tangentially discontinuous at the conformal source "
            "interface and therefore is not exactly representable in Nedelec H(curl)."
        )
    else:
        interface_warning = (
            "The current discontinuity is embedded by coefficient projection, not a "
            "conformal material interface."
        )
    warnings = [
        (
            "A uses TeslaSolver's AMS-selected gauge representative; only B is "
            "gauge invariant."
        ),
        "The annular source is analytic and is not transferred from the semiconductor.",
        interface_warning,
        (
            "Cross-section current is a declared midpoint sampling diagnostic of "
            "solver-owned J and is non-gating for the Riesz successor."
            if riesz_successor
            else "Cross-section current is a declared midpoint sampling diagnostic "
            "of solver-owned J."
        ),
    ]
    if "ampere_current_relative_error" in acceptance and not riesz_successor:
        warnings.append(
            "The Ampere gate integrates solver-owned B on a frozen rectangular "
            "contour; it does not trace or invent magnetic field lines."
        )
    if riesz_successor:
        warnings.extend(
            [
                "The source Riesz L2 error and projector difference/loss are "
                "reported from MFEM fields; only the Riesz L2 mesh trend is gated.",
                "Ampere integrates Tesla-owned H in Nedelec H(curl); the 256/512 "
                "repeats gate line-quadrature stability without changing the "
                "frozen 128-point physical-current gate.",
                "Analytic and convergence gates use the frozen 0.01 m axial H "
                "segment functional, not point evaluation of H(div) B.",
            ]
        )
    status = "accepted" if all(gate["passed"] for gate in gates) else "rejected"
    report = {
        "$schema": "../../schemas/validation-report.schema.json",
        "schema_version": "validation-report/v0",
        "benchmark_id": benchmark["id"],
        "input_bundle_sha256": sha256_json(result),
        "status": status,
        "gates": gates,
        "warnings": warnings,
    }
    Draft202012Validator(load_json(REPORT_SCHEMA)).validate(report)
    final = copy.deepcopy(result)
    final["validation"] = {
        "status": status,
        "report_sha256": sha256_json(report),
        "gates": gates,
        "warnings": warnings,
    }
    Draft202012Validator(load_json(RESULT_SCHEMA)).validate(final)
    return final, report


def _write_study_execution_failure(
    output_dir: Path,
    *,
    benchmark: dict[str, Any],
    image_inspect: dict[str, Any],
    completed_runs: list[dict[str, Any]],
    failure: dict[str, Any],
) -> dict[str, Any]:
    """Close a partial study as rejected evidence, never as a study result."""
    solver_dependency = _solver_dependency(benchmark)
    result = {
        "schema_version": "magnetics-study-execution-failure/v0",
        "benchmark": {"id": benchmark["id"], "sha256": sha256_json(benchmark)},
        "status": "rejected",
        "claim": "Execution failure; no magnetics acceptance claim is possible.",
        "completed_runs": [
            {"id": run["id"], "studies": run["studies"], "hashes": run["hashes"]}
            for run in completed_runs
        ],
        "failure": failure,
        "provenance": {
            "image_tag": benchmark["execution"]["image_tag"],
            "image_id": image_inspect["Id"],
            "mfem_commit": solver_dependency["commit"],
            "canonical_command": benchmark["execution"]["canonical_command"],
        },
        "validation": {
            "status": "rejected",
            "gates": [],
            "warnings": ["A solver process failed; the six-run study is incomplete."],
        },
        "artifact_name": "execution-failure.json",
    }
    write_json(output_dir / "execution-failure.json", result)
    environment = {
        "schema_version": "magnetics-environment/v0",
        "benchmark_sha256": sha256_json(benchmark),
        "image_id": image_inspect["Id"],
        "base_image_digest": solver_dependency["container_digest"],
        "mfem_commit": solver_dependency["commit"],
        "mpi_ranks": benchmark["execution"]["mpi_ranks"],
        "threads": benchmark["execution"]["threads"],
        "run_timeout_s": benchmark["execution"]["run_timeout_s"],
        "host_platform": platform.platform(),
    }
    write_json(output_dir / "environment.json", environment)
    (output_dir / "README.md").write_text(
        f"# {benchmark['id']} execution failure\n\n"
        f"Result: `rejected`; configuration `{failure['configuration_id']}` "
        f"failed with reason `{failure['reason']}`. The exact command, log hash, "
        "and partial-run hashes are retained in `execution-failure.json`. No "
        "magnetics or semiconductor-current-transfer claim is made.\n",
        encoding="utf-8",
    )
    _write_checksums(
        output_dir, ["README.md", "environment.json", "execution-failure.json"]
    )
    return result


def generate_study(benchmark_path: Path, output_dir: Path) -> dict[str, Any]:
    benchmark = load_benchmark(benchmark_path)
    riesz_successor = _is_riesz_successor(benchmark)
    inspect = _image_inspect(benchmark["execution"]["image_tag"])
    if riesz_successor:
        # This is part of the canonical generate path so a mutated active budget,
        # study isolation rule, source seam, or image is rejected before meshing.
        preflight_study(benchmark_path, image_inspect=inspect)
    output_dir.mkdir(parents=True, exist_ok=True)
    labels = inspect.get("Config", {}).get("Labels", {}) or {}
    solver_dependency = _solver_dependency(benchmark)
    if (
        labels.get("org.physics-visualisations.mfem.commit")
        != solver_dependency["commit"]
    ):
        raise ValueError("runtime image does not match the benchmark MFEM commit")
    lifecycle = benchmark["discretization"].get("solver_lifecycle", "")
    if (
        "public Update" in lifecycle
        and labels.get("org.physics-visualisations.tesla.lifecycle")
        != "public-update-before-assemble"
    ):
        raise ValueError("runtime image does not match the frozen Tesla lifecycle")
    if (
        riesz_successor
        and labels.get("org.physics-visualisations.tesla.riesz-projected-source-rhs")
        != "available-opt-in"
    ):
        raise ValueError("runtime image does not provide the frozen Riesz source path")

    runs: list[dict[str, Any]] = []
    try:
        for study_name in ("mesh", "air_domain"):
            for configuration in benchmark["studies"][study_name]:
                runs.append(
                    _docker_run_configuration(
                        benchmark,
                        configuration,
                        [study_name],
                        output_dir / "raw" / f"{study_name}-{configuration['id']}",
                        mesh_size_policy=(
                            benchmark["discretization"]["mesh_size_policy"]
                            if riesz_successor
                            else None
                        ),
                        association_correct_diagnostics=riesz_successor,
                        source_rhs_mode=(
                            "riesz-projected" if riesz_successor else "direct"
                        ),
                    )
                )
    except ConfigurationExecutionError as error:
        return _write_study_execution_failure(
            output_dir,
            benchmark=benchmark,
            image_inspect=inspect,
            completed_runs=runs,
            failure=error.record,
        )
    mesh_runs = runs[:3]
    air_runs = runs[3:]
    mesh_comparisons = [
        _comparison(coarser, finer, benchmark) for coarser, finer in pairwise(mesh_runs)
    ]
    air_comparisons = [
        _comparison(coarser, finer, benchmark) for coarser, finer in pairwise(air_runs)
    ]
    scientific_data = {
        "runs": [
            {
                "id": run["id"],
                "metrics": run["metrics"],
                "solver": run["solver"],
                "hashes": run["hashes"],
            }
            for run in runs
        ]
    }
    comparison_data = {
        "mesh": mesh_comparisons,
        "air_domain": air_comparisons,
    }
    source = benchmark["source"]
    if source.get("profile") == "smooth-compact-polynomial-cross-section":
        source_audit = compact_source_audit(
            source,
            decimal_digits=benchmark["discretization"]["oracle_decimal_digits"],
        )
    else:
        source_audit = {
            "current_density_a_per_m2": source["current_a"]
            / (
                (source["outer_radius_m"] - source["inner_radius_m"])
                * (source["axial_max_m"] - source["axial_min_m"])
            ),
            "analytic_integrated_current_a": source["current_a"],
            "divergence": (
                "zero analytically and distributionally for constant axisymmetric J_phi"
            ),
            "upstream_current_ring_used": False,
        }
    result = {
        "$schema": "../../schemas/magnetics-study-result.schema.json",
        "schema_version": "magnetics-study-result/v0",
        "benchmark": {"id": benchmark["id"], "sha256": sha256_json(benchmark)},
        "provenance": {
            "solver": "MFEM TeslaSolver",
            "version": solver_dependency["version"],
            "commit": solver_dependency["commit"],
            "license": solver_dependency["license"],
            "image_tag": benchmark["execution"]["image_tag"],
            "image_id": inspect["Id"],
            "image_repo_digests": inspect.get("RepoDigests", []),
            "dockerfile_sha256": _file_sha256(DOCKERFILE),
            "adapter_source_sha256": _file_sha256(ADAPTER_SOURCE),
            "accessor_patch_sha256": _file_sha256(ACCESSOR_PATCH),
            "direct_source_patch_sha256": _file_sha256(DIRECT_SOURCE_PATCH),
            "mesh_generator_source_sha256": _file_sha256(MESH_SOURCE),
            "oracle_source_sha256": _file_sha256(ORACLE_SOURCE),
            "lifecycle_audit_sha256": _file_sha256(LIFECYCLE_AUDIT),
            "canonical_command": benchmark["execution"]["canonical_command"],
        },
        "source_audit": source_audit,
        "runs": runs,
        "mesh_comparisons": mesh_comparisons,
        "air_domain_comparisons": air_comparisons,
        "hashes": {
            "scientific_data_sha256": sha256_json(scientific_data),
            "comparison_data_sha256": sha256_json(comparison_data),
        },
        "validation": {
            "status": "pending",
            "report_sha256": None,
            "gates": [],
            "warnings": [],
        },
    }
    Draft202012Validator(load_json(RESULT_SCHEMA)).validate(result)
    write_json(output_dir / "study-result.pending.json", result)
    final, report = validate_result(benchmark, result)
    write_json(output_dir / "validation-report.json", report)
    write_json(output_dir / "study-result.json", final)
    environment = {
        "schema_version": "magnetics-environment/v0",
        "benchmark_sha256": sha256_json(benchmark),
        "image_id": inspect["Id"],
        "base_image_digest": (
            solver_dependency.get("container_digest")
            or "sha256:eccc2ccc8b6d6cf14fec979b1eb1fe994c89c23f2f86180c95ef7e527808ab7f"
        ),
        "mfem_commit": solver_dependency["commit"],
        "mpi_ranks": benchmark["execution"]["mpi_ranks"],
        "threads": benchmark["execution"]["threads"],
        "run_timeout_s": benchmark["execution"]["run_timeout_s"],
        "host_platform": platform.platform(),
    }
    write_json(output_dir / "environment.json", environment)
    failed_gates = [gate["id"] for gate in report["gates"] if not gate["passed"]]
    failed_summary = (
        ", ".join(failed_gates) if failed_gates else "none; every frozen gate passed"
    )
    (output_dir / "README.md").write_text(
        f"# {benchmark['id']}\n\n"
        f"Question: {benchmark['purpose']}\n\n"
        f"Result: `{report['status']}` for benchmark SHA-256 "
        f"`{sha256_json(benchmark)}` and image `{inspect['Id']}`.\n\n"
        f"Failed gates: {failed_summary}.\n\n"
        "The raw directory contains each input mesh and audit, MFEM fields, "
        "metrics, exact commands, logs, and hashes. This analytic source is "
        "not a semiconductor-current transfer.\n",
        encoding="utf-8",
    )
    _write_checksums(
        output_dir,
        [
            "README.md",
            "environment.json",
            "study-result.json",
            "study-result.pending.json",
            "validation-report.json",
        ],
    )
    return final


def generate_single_diagnostic(
    benchmark_path: Path,
    output_dir: Path,
    *,
    study: str,
    configuration_id: str,
    source_rhs_mode: str = "direct",
) -> dict[str, Any]:
    """Run one association-correct seam diagnostic without making acceptance claims."""
    benchmark = load_benchmark(benchmark_path)
    if study not in benchmark["studies"]:
        raise ValueError(f"unknown diagnostic study {study!r}")
    try:
        configuration = next(
            item
            for item in benchmark["studies"][study]
            if item["id"] == configuration_id
        )
    except StopIteration as error:
        raise ValueError(
            f"unknown diagnostic configuration {configuration_id!r}"
        ) from error
    configuration = copy.deepcopy(configuration)
    if study == "mesh" and configuration_id == "coarse":
        # Freeze the air mesh while the v4 discriminator changes source volume size.
        configuration["air_mesh_size_m"] = 0.10
    output_dir.mkdir(parents=True, exist_ok=True)
    inspect = _image_inspect(benchmark["execution"]["image_tag"])
    labels = inspect.get("Config", {}).get("Labels", {}) or {}
    solver_dependency = _solver_dependency(benchmark)
    if (
        labels.get("org.physics-visualisations.mfem.commit")
        != solver_dependency["commit"]
    ):
        raise ValueError("runtime image does not match the benchmark MFEM commit")
    run = _docker_run_configuration(
        benchmark,
        configuration,
        [f"diagnostic-{study}"],
        output_dir / "raw",
        mesh_size_policy="source-volume-constant-background",
        association_correct_diagnostics=True,
        source_rhs_mode=source_rhs_mode,
    )
    source_audit = compact_source_audit(
        benchmark["source"],
        decimal_digits=benchmark["discretization"]["oracle_decimal_digits"],
    )
    result = {
        "schema_version": "mfem-annular-loop-diagnostic/v0",
        "status": "diagnostic-only",
        "claim": (
            "Single association-correct seam diagnostic; not an acceptance "
            "study and not a semiconductor-current transfer."
        ),
        "benchmark": {
            "id": benchmark["id"],
            "sha256": sha256_json(benchmark),
        },
        "overrides": {
            "configuration": configuration,
            "mesh_size_policy": "source-volume-constant-background",
            "source_rhs": (
                "MFEM ParLinearForm plus VectorFEDomainLFIntegrator direct load"
                if source_rhs_mode == "direct"
                else "MFEM callback mass Riesz representation, upstream "
                "DivergenceFreeProjector, and upstream H(curl) mass dual"
            ),
            "ampere_field": "Tesla-owned H in Nedelec H(curl)",
            "analytic_field_observable": (
                "mu0 times axial H line integral divided by frozen 0.01 m length"
            ),
            "fe_order": benchmark["discretization"]["fe_order"],
            "acceptance_thresholds_changed": False,
        },
        "source_audit": source_audit,
        "run": run,
        "provenance": {
            "image_id": inspect["Id"],
            "image_labels": labels,
            "adapter_source_sha256": _file_sha256(ADAPTER_SOURCE),
            "accessor_patch_sha256": _file_sha256(ACCESSOR_PATCH),
            "direct_source_patch_sha256": _file_sha256(DIRECT_SOURCE_PATCH),
            "mesh_generator_source_sha256": _file_sha256(MESH_SOURCE),
            "oracle_source_sha256": _file_sha256(ORACLE_SOURCE),
        },
        "limitations": [
            "Legacy H(curl)-J normal cut samples are retained only to demonstrate "
            "why v2/v3 diagnostics were association-invalid.",
            "This one coarse run cannot establish mesh or air-domain convergence.",
            "No gate is accepted from this diagnostic-only bundle.",
        ],
    }
    write_json(output_dir / "diagnostic-result.json", result)
    (output_dir / "README.md").write_text(
        f"# {benchmark['id']} association-correct coarse diagnostic\n\n"
        "This bundle compares one corrected source-volume mesh and the frozen "
        f"`{source_rhs_mode}` source path "
        "source functional against H(curl)-H line observables. It is diagnostic "
        "only and cannot accept magnetics or semiconductor transfer.\n",
        encoding="utf-8",
    )
    _write_checksums(output_dir, ["README.md", "diagnostic-result.json"])
    return result


def validate_file(benchmark_path: Path, input_path: Path) -> dict[str, Any]:
    benchmark = load_benchmark(benchmark_path)
    result = load_json(input_path)
    for run in result["runs"]:
        raw_directory = (ROOT / run["raw_output_path"]).resolve()
        try:
            raw_directory.relative_to(ROOT.resolve())
        except ValueError as error:
            raise ValueError(
                "magnetics raw-output path escapes the repository"
            ) from error
        for name, expected in run["hashes"].items():
            path = raw_directory / name
            if not path.is_file():
                raise ValueError(f"magnetics raw artifact is missing: {path}")
            if _file_sha256(path) != expected:
                raise ValueError(f"magnetics raw artifact hash mismatch: {path}")
    original_validation = result["validation"]
    pending = copy.deepcopy(result)
    pending["validation"] = {
        "status": "pending",
        "report_sha256": None,
        "gates": [],
        "warnings": [],
    }
    final, report = validate_result(benchmark, pending)
    if original_validation != final["validation"]:
        raise ValueError("stored magnetics validation does not reproduce")
    return report


def preflight_study(
    benchmark_path: Path, *, image_inspect: dict[str, Any] | None = None
) -> dict[str, Any]:
    """Validate the frozen full-study contract without meshing or solving."""
    benchmark = load_benchmark(benchmark_path)
    if not _is_riesz_successor(benchmark):
        raise ValueError("full-study preflight is defined for the Riesz successor")
    predecessor = load_benchmark(ROOT / "benchmarks" / "mfem-annular-loop-v3.json")
    for key in (
        "source_integral_relative_error",
        "source_callback_relative_error",
        "mesh_source_volume_relative_error",
        "mesh_interface_surface_count",
        "mesh_outer_boundary_surface_count",
        "ampere_current_relative_error",
        "clean_weak_divergence_relative_residual",
        "div_b_relative_l2",
        "linear_relative_residual",
        "analytic_bz_relative_error",
        "mesh_bz_relative_change",
        "air_domain_bz_relative_change",
        "require_decreasing_mesh_change",
        "require_decreasing_air_domain_change",
    ):
        if benchmark["acceptance"][key] != predecessor["acceptance"][key]:
            raise ValueError(f"v6 changes frozen predecessor threshold {key}")
    for key, expected in V6_ACTIVE_ACCEPTANCE.items():
        if benchmark["acceptance"][key] != expected:
            raise ValueError(f"v6 changes frozen active threshold {key}")
    for key in (
        "source",
        "probes",
    ):
        if benchmark[key] != predecessor[key]:
            raise ValueError(f"v6 changes frozen predecessor {key}")
    for key in (
        "fe_order",
        "a_space",
        "b_space",
        "j_space",
        "source_cleaning",
        "primary_linear_solver",
        "preconditioner",
        "linear_relative_tolerance",
        "linear_max_iterations",
        "linear_krylov_dimension",
        "mass_pcg_relative_tolerance",
        "mass_pcg_max_iterations",
        "projector_pcg_relative_tolerance",
        "projector_pcg_max_iterations",
        "cross_section_quadrature_points_per_axis",
        "ampere_points_per_side",
        "oracle_decimal_digits",
    ):
        if benchmark["discretization"][key] != predecessor["discretization"][key]:
            raise ValueError(f"v6 changes frozen predecessor discretization {key}")
    if benchmark["discretization"]["axial_segment_length_m"] != 0.01:
        raise ValueError("v6 changes the frozen axial segment length")
    if benchmark["discretization"]["axial_segment_points"] != 128:
        raise ValueError("v6 changes the frozen axial segment quadrature")

    mesh_study = benchmark["studies"]["mesh"]
    source_sizes = [run["source_mesh_size_m"] for run in mesh_study]
    if not all(coarse > fine for coarse, fine in pairwise(source_sizes)):
        raise ValueError("v6 mesh source sizes must strictly decrease")
    if (
        len({run["air_radius_m"] for run in mesh_study}) != 1
        or len({run["air_mesh_size_m"] for run in mesh_study}) != 1
    ):
        raise ValueError("v6 mesh study must isolate source-volume refinement")
    air_study = benchmark["studies"]["air_domain"]
    air_radii = [run["air_radius_m"] for run in air_study]
    if not all(short < large for short, large in pairwise(air_radii)):
        raise ValueError("v6 air radii must strictly increase")
    if (
        len({run["source_mesh_size_m"] for run in air_study}) != 1
        or len({run["air_mesh_size_m"] for run in air_study}) != 1
    ):
        raise ValueError("v6 air study must isolate outer-domain radius")

    source_patch = "\n".join(
        line[1:]
        for line in DIRECT_SOURCE_PATCH.read_text(encoding="utf-8").splitlines()
        if line.startswith("+") and not line.startswith("+++")
    )
    seam_tokens = (
        "VectorFEDomainLFIntegrator(*jCoef_)",
        "sourceMassForm.FormLinearSystem",
        "DivFreeProj_->Mult(*jr_, *j_)",
        "hCurlMass_->AddMult(*j_, *jd_)",
    )
    token_positions = [source_patch.index(token) for token in seam_tokens]
    if token_positions != sorted(token_positions):
        raise ValueError("Riesz source patch does not preserve the frozen seam order")

    inspect = image_inspect or _image_inspect(benchmark["execution"]["image_tag"])
    labels = inspect.get("Config", {}).get("Labels", {}) or {}
    solver_dependency = _solver_dependency(benchmark)
    if (
        labels.get("org.physics-visualisations.mfem.commit")
        != solver_dependency["commit"]
    ):
        raise ValueError("preflight image does not match the frozen MFEM commit")
    if (
        labels.get("org.physics-visualisations.tesla.riesz-projected-source-rhs")
        != "available-opt-in"
    ):
        raise ValueError("preflight image lacks the frozen Riesz source path")
    if inspect["Id"] != benchmark["execution"]["image_id"]:
        raise ValueError("preflight image ID does not match the frozen adapter image")
    return {
        "status": "ready-no-solve-run",
        "benchmark_id": benchmark["id"],
        "benchmark_sha256": sha256_json(benchmark),
        "image_id": inspect["Id"],
        "configuration_count": len(mesh_study) + len(air_study),
        "source_rhs_representation": benchmark["discretization"][
            "source_rhs_representation"
        ],
        "mesh_size_policy": benchmark["discretization"]["mesh_size_policy"],
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="physics-vis-magnetics")
    subparsers = parser.add_subparsers(dest="command", required=True)

    probe_parser = subparsers.add_parser("probe-environment")
    probe_parser.add_argument("--output-dir", type=Path, required=True)
    probe_parser.add_argument("--image", default="physics-visualisations-mfem:4.9")

    generate_parser = subparsers.add_parser("generate")
    generate_parser.add_argument("--benchmark", type=Path, required=True)
    generate_parser.add_argument("--output-dir", type=Path, required=True)

    diagnose_parser = subparsers.add_parser("diagnose-configuration")
    diagnose_parser.add_argument("--benchmark", type=Path, required=True)
    diagnose_parser.add_argument("--output-dir", type=Path, required=True)
    diagnose_parser.add_argument("--study", required=True)
    diagnose_parser.add_argument("--configuration", required=True)
    diagnose_parser.add_argument(
        "--source-rhs-mode",
        choices=["direct", "riesz-projected"],
        default="direct",
    )

    preflight_parser = subparsers.add_parser("preflight")
    preflight_parser.add_argument("--benchmark", type=Path, required=True)

    validate_parser = subparsers.add_parser("validate")
    validate_parser.add_argument("--benchmark", type=Path, required=True)
    validate_parser.add_argument("--input", type=Path, required=True)

    arguments = parser.parse_args(argv)
    if arguments.command == "probe-environment":
        result = generate_feasibility_probe(arguments.output_dir, arguments.image)
        print(f"{result['status']}: {arguments.output_dir / 'probe-result.json'}")
        return 0
    if arguments.command == "generate":
        result = generate_study(arguments.benchmark, arguments.output_dir)
        result_path = arguments.output_dir / result.get(
            "artifact_name", "study-result.json"
        )
        print(f"{result['validation']['status']}: {result_path}")
        return 0 if result["validation"]["status"] == "accepted" else 2
    if arguments.command == "diagnose-configuration":
        result = generate_single_diagnostic(
            arguments.benchmark,
            arguments.output_dir,
            study=arguments.study,
            configuration_id=arguments.configuration,
            source_rhs_mode=arguments.source_rhs_mode,
        )
        print(f"{result['status']}: {arguments.output_dir / 'diagnostic-result.json'}")
        return 0
    if arguments.command == "preflight":
        result = preflight_study(arguments.benchmark)
        print(json.dumps(result, indent=2, sort_keys=True))
        return 0
    report = validate_file(arguments.benchmark, arguments.input)
    print(f"{report['status']}: {len(report['gates'])} gates")
    return 0 if report["status"] == "accepted" else 2


if __name__ == "__main__":
    raise SystemExit(main())
