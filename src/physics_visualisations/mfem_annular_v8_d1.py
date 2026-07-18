"""Bounded MFEM v8 annular-loop D1 conformal-flux discriminator.

The contract is frozen before either the production mesh preflight or the one
permitted Tesla solve.  A passing run authorizes only a later convergence
study; it is not accepted magnetic-field or diode-self-field evidence.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import shlex
import shutil
import subprocess
import time
from pathlib import Path, PurePosixPath
from typing import Any

from jsonschema import Draft202012Validator
from jsonschema.exceptions import ValidationError

from . import mfem_annular_v8_d1_topology_d0_v2 as topology_v2
from . import mfem_annular_v8_d1_topology_d0_v3 as topology_v3
from .io import load_json, sha256_bytes, sha256_json, write_json
from .magnetics_oracle import (
    compact_midpoint_current_density_a_per_m2,
    compact_source_audit,
)

ROOT = Path(__file__).resolve().parents[2]
CONTRACT_PATH = ROOT / "benchmarks/mfem-annular-loop-v8-d1-v1.json"
CONTRACT_SCHEMA_PATH = ROOT / "schemas/mfem-annular-v8-d1-v1.schema.json"
PREFLIGHT_SCHEMA_PATH = ROOT / "schemas/mfem-annular-v8-d1-preflight.schema.json"
PRODUCER_SCHEMA_PATH = ROOT / "schemas/mfem-annular-v8-d1-producer.schema.json"
REPORT_SCHEMA_PATH = ROOT / "schemas/mfem-annular-v8-d1-report.schema.json"
VALIDATION_SCHEMA_PATH = ROOT / "schemas/mfem-annular-v8-d1-validation.schema.json"
TOPOLOGY_CONTRACT_PATH = ROOT / "benchmarks/mfem-annular-loop-v8-d1-topology-d0-v3.json"

IMAGE_TAG = "physics-visualisations-mfem-annular-v8-d1:dev"
IMAGE_ID = "sha256:ceb2c68fc6e690f1a913bcf7795e87c8d60f82555cee39b977fd9dfaf6106212"
PRODUCER_EXECUTABLE = "/opt/mfem-v4.9/bin/mfem-annular-v8-d1"
PRODUCER_EXECUTABLE_SHA256 = (
    "c5d41f0550c49495bdc9372f3e762e3ea2efa75ed107053f16ee472a867e9e8b"
)
PREFLIGHT_EXECUTABLE = "/opt/mfem-v4.9/bin/mfem-annular-v8-d1-preflight"
PREFLIGHT_EXECUTABLE_SHA256 = (
    "df0f4ed8495cfa49ecb02166aff8a17fe6cc155c38f4bfde49bd855b99a166b9"
)
MFEM_COMMIT = "d9d6526cc1749980a2ba1da16e2c1ca1e07d82ec"
MESH_SHA256 = "9e9c91cb18caf72131c309e94bf6a537f5ed0b9ad248e175841f347bc2116527"
MODULE_NAME = "physics_visualisations.mfem_annular_v8_d1"
OUTPUT_NAME = "2026-07-18-mfem-annular-loop-v8-d1-v1"
CONTAINER_INPUT = PurePosixPath("/input/annular-v8-d1-topology.msh")
CONTAINER_OUTPUT = PurePosixPath("/work")
MIN_POSITIVE_FLOAT64 = float.fromhex("0x0.0000000000001p-1022")

ITERATIONS_RE = re.compile(r"^PCG Iterations = ([0-9]+)$", re.MULTILINE)
RESIDUAL_RE = re.compile(
    r"^Final PCG Relative Residual Norm = "
    r"([+\-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+\-]?[0-9]+)?)$",
    re.MULTILINE,
)
H1_DOF_RE = re.compile(r"^Number of H1\s+unknowns: ([0-9]+)$", re.MULTILINE)
HCURL_DOF_RE = re.compile(r"^Number of H\(Curl\) unknowns: ([0-9]+)$", re.MULTILINE)
HDIV_DOF_RE = re.compile(r"^Number of H\(Div\)\s+unknowns: ([0-9]+)$", re.MULTILINE)

SUCCESS_FILES = {
    "A.gf",
    "B.gf",
    "H.gf",
    "J-raw.gf",
    "J.gf",
    "README.md",
    "benchmark.json",
    "commands.json",
    "container-memory-peak-bytes.txt",
    "image-inspect.json",
    "input.msh",
    "mesh.mesh",
    "metrics.json",
    "preflight.json",
    "preflight.log",
    "producer-observables.json",
    "report.json",
    "solver.log",
}


class D1Error(ValueError):
    """The D1 contract, execution, or evidence is invalid."""


def _sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def _schema_validate(value: dict[str, Any], schema: Path, label: str) -> None:
    try:
        Draft202012Validator(load_json(schema)).validate(value)
    except ValidationError as error:
        location = "/".join(str(part) for part in error.absolute_path)
        raise D1Error(
            f"{label} schema violation at {location or '<root>'}: {error.message}"
        ) from error


def _resolve(reference: dict[str, Any], label: str) -> Path:
    relative = Path(reference["path"])
    if relative.is_absolute() or ".." in relative.parts:
        raise D1Error(f"{label} path is not repository-relative")
    path = (ROOT / relative).resolve()
    try:
        path.relative_to(ROOT.resolve())
    except ValueError as error:
        raise D1Error(f"{label} path escapes the repository") from error
    if not path.is_file():
        raise D1Error(f"{label} is missing: {path}")
    if path.stat().st_size != reference["byte_length"]:
        raise D1Error(f"{label} byte length changed")
    if _sha256_file(path) != reference["sha256"]:
        raise D1Error(f"{label} SHA-256 changed")
    return path


def load_contract(path: Path = CONTRACT_PATH) -> dict[str, Any]:
    contract = load_json(path)
    _schema_validate(contract, CONTRACT_SCHEMA_PATH, "v8 D1 contract")
    for group in ("accepted_d0", "implementation"):
        for name, reference in contract[group].items():
            if isinstance(reference, dict) and set(reference) == {
                "path",
                "sha256",
                "byte_length",
            }:
                _resolve(reference, f"{group} {name}")
    execution = contract["execution"]
    if execution != {
        "image_tag": IMAGE_TAG,
        "image_id": IMAGE_ID,
        "producer_executable": PRODUCER_EXECUTABLE,
        "producer_executable_sha256": PRODUCER_EXECUTABLE_SHA256,
        "preflight_executable": PREFLIGHT_EXECUTABLE,
        "preflight_executable_sha256": PREFLIGHT_EXECUTABLE_SHA256,
        "mpi_ranks": 1,
        "threads": 1,
        "memory_bytes": 12884901888,
        "wall_timeout_s": 600,
        "preflight_timeout_s": 300,
        "pids_limit": 64,
        "network": "none",
        "retry_count": 0,
    }:
        raise D1Error("v8 D1 execution identity or resource policy changed")
    if contract["accepted_d0"]["mesh"]["sha256"] != MESH_SHA256:
        raise D1Error("v8 D1 mesh identity changed")
    if contract["dependency"]["mfem_commit"] != MFEM_COMMIT:
        raise D1Error("MFEM commit changed")
    expected_thresholds = {
        "source_integral_relative_error": 1e-14,
        "source_callback_relative_error": 1e-14,
        "source_volume_relative_error": 1e-12,
        "source_riesz_relative_residual": 1e-10,
        "source_riesz_maximum_iterations": 500,
        "primary_relative_residual": 1e-10,
        "primary_maximum_iterations": 50,
        "source_gradient_compatibility": 1e-10,
        "clean_source_weak_divergence": 1e-10,
        "h_recovery_relative_residual": 1e-10,
        "h_dual_relative_difference": 1e-12,
        "div_b_relative_l2": 1e-10,
        "ampere_current_relative_error": 0.02,
        "functional_quadrature_relative_change": 0.01,
        "disk_average_bz_relative_error": 0.01,
    }
    if contract["acceptance"] != expected_thresholds:
        raise D1Error("v8 D1 acceptance thresholds changed")
    source = _resolve(
        contract["implementation"]["producer_source"], "D1 producer source"
    ).read_text(encoding="utf-8")
    required = (
        "SetZeroTangentialBoundaryMarker(marker)",
        "TeslaSolver::Solve();",
        "discrete_curl.Assemble();",
        "discrete_curl.Finalize();",
        "VectorFEBoundaryFluxLFIntegrator",
        'serialization_before_measurement\\":false',
        'rescaling\\":false',
    )
    if any(fragment not in source for fragment in required):
        raise D1Error("D1 producer source no longer contains the frozen seam")
    return contract


def _inspect_image(tag: str) -> tuple[str, dict[str, Any]]:
    result = subprocess.run(
        ["docker", "image", "inspect", tag],
        check=False,
        capture_output=True,
        text=True,
        timeout=30,
    )
    if result.returncode != 0:
        raise D1Error(f"could not inspect image {tag}")
    try:
        inspected = json.loads(result.stdout)[0]
        image_id = inspected["Id"]
    except (json.JSONDecodeError, IndexError, KeyError) as error:
        raise D1Error("image inspection is malformed") from error
    return image_id, inspected


def _executable_sha256(image_id: str, executable: str) -> str:
    result = subprocess.run(
        [
            "docker",
            "run",
            "--rm",
            "--network",
            "none",
            "--read-only",
            "--entrypoint",
            "sha256sum",
            image_id,
            executable,
        ],
        check=False,
        capture_output=True,
        text=True,
        timeout=30,
    )
    if result.returncode != 0:
        raise D1Error(f"could not hash {executable}")
    digest = result.stdout.split(maxsplit=1)[0]
    if not re.fullmatch(r"[0-9a-f]{64}", digest):
        raise D1Error("container executable hash is malformed")
    return digest


def preflight(path: Path = CONTRACT_PATH) -> dict[str, Any]:
    """Validate only frozen local identities and the already-built image."""
    contract = load_contract(path)
    for schema in (
        CONTRACT_SCHEMA_PATH,
        PREFLIGHT_SCHEMA_PATH,
        PRODUCER_SCHEMA_PATH,
        REPORT_SCHEMA_PATH,
        VALIDATION_SCHEMA_PATH,
    ):
        Draft202012Validator.check_schema(load_json(schema))
    image_id, _ = _inspect_image(contract["execution"]["image_tag"])
    if image_id != IMAGE_ID:
        raise D1Error("D1 image ID changed")
    if _executable_sha256(image_id, PRODUCER_EXECUTABLE) != PRODUCER_EXECUTABLE_SHA256:
        raise D1Error("D1 producer executable changed")
    if (
        _executable_sha256(image_id, PREFLIGHT_EXECUTABLE)
        != PREFLIGHT_EXECUTABLE_SHA256
    ):
        raise D1Error("D1 preflight executable changed")
    return {
        "status": "ready-for-one-bounded-d1-discriminator",
        "benchmark_id": contract["id"],
        "benchmark_semantic_sha256": sha256_json(contract),
        "image_id": image_id,
        "mesh_sha256": MESH_SHA256,
        "production_mesh_loaded": False,
        "pde_solve_run": False,
        "retry_count": 0,
    }


def _docker_limits(contract: dict[str, Any], name: str) -> list[str]:
    execution = contract["execution"]
    memory = str(execution["memory_bytes"])
    return [
        "docker",
        "run",
        "--rm",
        "--name",
        name,
        "--network",
        "none",
        "--read-only",
        "--memory",
        memory,
        "--memory-swap",
        memory,
        "--cpus",
        "1",
        "--pids-limit",
        str(execution["pids_limit"]),
        "--user",
        f"{os.getuid()}:{os.getgid()}",
        "--env",
        "HOME=/tmp",
        "--env",
        "OMP_NUM_THREADS=1",
        "--env",
        "OPENBLAS_NUM_THREADS=1",
        "--env",
        "MKL_NUM_THREADS=1",
        "--tmpfs",
        "/tmp:rw,nosuid,nodev,noexec,size=128m,mode=1777",
    ]


def _mesh_mount(mesh: Path) -> str:
    return f"type=bind,src={mesh.resolve()},dst={CONTAINER_INPUT},readonly"


def _output_mount(output: Path) -> str:
    return f"type=bind,src={output.resolve()},dst={CONTAINER_OUTPUT}"


def _preflight_command(contract: dict[str, Any], mesh: Path, output: Path) -> list[str]:
    return [
        *_docker_limits(contract, "physics-visualisations-mfem-v8-d1-preflight"),
        "--mount",
        _mesh_mount(mesh),
        "--mount",
        _output_mount(output),
        "--workdir",
        str(CONTAINER_OUTPUT),
        "--entrypoint",
        "mpirun",
        contract["execution"]["image_id"],
        "-np",
        "1",
        contract["execution"]["preflight_executable"],
        "--mesh",
        str(CONTAINER_INPUT),
        "--output",
        str(CONTAINER_OUTPUT / "preflight.json"),
    ]


def _solver_arguments() -> list[str]:
    return [
        "--mesh",
        str(CONTAINER_INPUT),
        "--output-directory",
        str(CONTAINER_OUTPUT),
        "--mesh-is-si",
        "--order",
        "1",
        "--uniform-refinements",
        "0",
        "--air-radius-m",
        "1.6000000000000001",
        "--inner-radius-m",
        "0.20000000000000001",
        "--outer-radius-m",
        "0.29999999999999999",
        "--axial-min-m",
        "-0.050000000000000003",
        "--axial-max-m",
        "0.050000000000000003",
        "--current-a",
        "1",
        "--smooth-compact-source",
        "--compact-normalization-coefficient",
        "36",
        "--projected-source-rhs",
        "--riesz-projected-source-rhs",
        "--cross-section-points",
        "96",
        "--ampere-points-per-side",
        "128",
        "--axial-segment-length-m",
        "0.01",
        "--axial-segment-points",
        "128",
    ]


def _solver_command(contract: dict[str, Any], mesh: Path, output: Path) -> list[str]:
    mpi_command = [
        "mpirun",
        "-np",
        "1",
        contract["execution"]["producer_executable"],
        *_solver_arguments(),
    ]
    wrapper = (
        "set +e; "
        + shlex.join(mpi_command)
        + "; status=$?; "
        + "test -r /sys/fs/cgroup/memory.peak || exit 97; "
        + "peak=$(cat /sys/fs/cgroup/memory.peak) || exit 98; "
        + "printf '%s\\n' \"$peak\" > /work/container-memory-peak-bytes.txt "
        + '|| exit 99; exit "$status"'
    )
    return [
        *_docker_limits(contract, "physics-visualisations-mfem-v8-d1-once"),
        "--env",
        "MFEM_V8_D1_OUTPUT=/work/producer-observables.json",
        "--mount",
        _mesh_mount(mesh),
        "--mount",
        _output_mount(output),
        "--workdir",
        str(CONTAINER_OUTPUT),
        "--entrypoint",
        "/bin/sh",
        contract["execution"]["image_id"],
        "-c",
        wrapper,
    ]


def _write_process_log(
    path: Path, command: list[str], result: subprocess.CompletedProcess[str]
) -> None:
    path.write_text(
        "command: "
        + json.dumps(command)
        + f"\nreturncode: {result.returncode}\nstdout:\n{result.stdout}\n"
        + f"stderr:\n{result.stderr}\n",
        encoding="utf-8",
    )


def _run_container(
    command: list[str], timeout_s: int, name: str
) -> tuple[subprocess.CompletedProcess[str], float]:
    started = time.monotonic()
    try:
        result = subprocess.run(
            command,
            check=False,
            capture_output=True,
            text=True,
            timeout=timeout_s,
            start_new_session=True,
        )
    except subprocess.TimeoutExpired as error:
        subprocess.run(
            ["docker", "kill", name],
            check=False,
            capture_output=True,
            text=True,
            timeout=30,
        )
        subprocess.run(
            ["docker", "rm", "--force", name],
            check=False,
            capture_output=True,
            text=True,
            timeout=30,
        )
        raise D1Error(f"container {name} exceeded {timeout_s} s") from error
    return result, time.monotonic() - started


def validate_preflight(value: dict[str, Any]) -> None:
    _schema_validate(value, PREFLIGHT_SCHEMA_PATH, "D1 mesh preflight")
    mesh = value["mesh"]
    spaces = value["spaces"]
    if mesh["attribute_counts"] != {
        "1": 7754,
        "101": 3710,
        "102": 244,
        "103": 244,
        "104": 244,
    }:
        raise D1Error("MFEM boundary-attribute counts changed")
    if mesh["embedded_two_owner_counts"] != {
        "101": 3710,
        "102": 244,
        "103": 244,
        "104": 244,
    }:
        raise D1Error("MFEM embedded-surface ownership changed")
    if spaces != {
        "h1_fec": "H1_3D_P1",
        "hcurl_fec": "ND_3D_P1",
        "hdiv_fec": "RT_3D_P0",
        "h1_global_true_dofs": 35727,
        "hcurl_global_true_dofs": 242382,
        "hdiv_global_true_dofs": 409435,
        "outer_essential_true_dofs": 11631,
    }:
        raise D1Error("MFEM compatible-space inventory changed")
    if value["operations"] != {
        "production_mesh_loaded": True,
        "finite_element_spaces_created": True,
        "field_created": False,
        "form_created": False,
        "operator_created": False,
        "assembly_performed": False,
        "solve_performed": False,
    }:
        raise D1Error("preflight performed an unauthorized operation")


def _walk_numbers(value: Any) -> list[float]:
    if isinstance(value, bool):
        return []
    if isinstance(value, (int, float)):
        return [float(value)]
    if isinstance(value, dict):
        return [number for item in value.values() for number in _walk_numbers(item)]
    if isinstance(value, list):
        return [number for item in value for number in _walk_numbers(item)]
    return []


def validate_producer(value: dict[str, Any]) -> None:
    _schema_validate(value, PRODUCER_SCHEMA_PATH, "D1 producer observables")
    if not all(math.isfinite(number) for number in _walk_numbers(value)):
        raise D1Error("D1 producer observables contain a non-finite number")
    for key in ("stored_tesla_dual_residual", "mixed_recomputed_dual_residual"):
        residual = value["h_recovery"][key]
        expected = residual["residual_norm"] / max(
            residual["rhs_norm"], MIN_POSITIVE_FLOAT64
        )
        if not math.isclose(
            residual["relative_residual"], expected, rel_tol=5e-15, abs_tol=0.0
        ):
            raise D1Error(f"{key} is not reproduced from producer primitives")
    dual = value["h_recovery"]["stored_vs_recomputed_dual"]
    expected_dual = dual["difference_local_l2"] / max(
        dual["stored_dual_local_l2"], MIN_POSITIVE_FLOAT64
    )
    if not math.isclose(
        dual["relative_difference"], expected_dual, rel_tol=5e-15, abs_tol=0.0
    ):
        raise D1Error("producer dual difference is not reproduced")
    fluxes = [value["source_cross_section"]["flux"]] + [
        disk["flux"] for disk in value["observation_disks"]
    ]
    for flux in fluxes:
        expected_repeat = abs(flux["high"] - flux["ordinary"]) / max(
            abs(flux["high"]), MIN_POSITIVE_FLOAT64
        )
        if not math.isclose(
            flux["relative_change"], expected_repeat, rel_tol=5e-15, abs_tol=0.0
        ):
            raise D1Error("producer flux repeat ratio is not reproduced")


def _parse_primary(log: str) -> dict[str, Any]:
    iterations = ITERATIONS_RE.findall(log)
    residuals = RESIDUAL_RE.findall(log)
    if len(iterations) != 1 or len(residuals) != 1:
        raise D1Error("solver log does not contain exactly one primary PCG summary")
    residual = float(residuals[0])
    if not math.isfinite(residual) or residual < 0.0:
        raise D1Error("primary PCG residual is invalid")
    dof_patterns = (
        (H1_DOF_RE, 35727, "H1"),
        (HCURL_DOF_RE, 242382, "H(curl)"),
        (HDIV_DOF_RE, 409435, "H(div)"),
    )
    parsed_dofs: dict[str, int] = {}
    for pattern, expected, name in dof_patterns:
        matches = pattern.findall(log)
        if matches != [str(expected)]:
            raise D1Error(f"solver log {name} DOF inventory changed")
        parsed_dofs[name] = expected
    if log.count("Computing H ... done. Solver done.") != 1:
        raise D1Error("solver log does not contain the exact terminal completion line")
    return {
        "iterations": int(iterations[0]),
        "final_relative_residual": residual,
        "configured_tolerance": 1e-12,
        "configured_tolerance_satisfied": residual <= 1e-12,
        "dofs": parsed_dofs,
        "source": "pinned HyprePCG stdout summary",
    }


def _gate(
    identifier: str,
    observed: float,
    threshold: float,
    *,
    comparison: str = "<=",
    unit: str = "1",
) -> dict[str, Any]:
    finite = math.isfinite(observed)
    passed = finite and (
        observed <= threshold if comparison == "<=" else observed == threshold
    )
    return {
        "id": identifier,
        "observed": observed if finite else 1e308,
        "comparison": comparison,
        "threshold": threshold,
        "unit": unit,
        "passed": passed,
    }


def _source() -> dict[str, Any]:
    return {
        "profile": "smooth-compact-polynomial-cross-section",
        "inner_radius_m": 0.2,
        "outer_radius_m": 0.3,
        "axial_min_m": -0.05,
        "axial_max_m": 0.05,
        "current_a": 1.0,
        "compact_normalization_coefficient": 36.0,
    }


def _oracle_references(contract: dict[str, Any]) -> list[dict[str, float]]:
    report = load_json(_resolve(contract["accepted_d0"]["report"], "D0 report"))
    return [
        {
            "z_m": float(point["z_m"]),
            "average_bz_t": float(point["pre_registration_reference_t"]),
        }
        for point in report["fixed_order_oracle"]["points"]
    ]


def _scientific_and_gates(
    contract: dict[str, Any],
    preflight_value: dict[str, Any],
    producer: dict[str, Any],
    metrics: dict[str, Any],
    solver_stdout: str,
    wall_elapsed_s: float,
    memory_peak_bytes: int,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    validate_preflight(preflight_value)
    validate_producer(producer)
    if not all(math.isfinite(number) for number in _walk_numbers(metrics)):
        raise D1Error("raw Tesla metrics contain a non-finite number")
    thresholds = contract["acceptance"]
    primary = _parse_primary(solver_stdout)
    source = _source()
    source_audit = compact_source_audit(source, decimal_digits=80)
    expected_density = compact_midpoint_current_density_a_per_m2(source)
    callback = metrics["source"]["callback_midpoint_a_per_m2"]
    callback_error = math.sqrt(
        callback[0] ** 2 + (callback[1] - expected_density) ** 2 + callback[2] ** 2
    ) / abs(expected_density)
    source_integral_error = source_audit["integrated_current_relative_error"]
    mesh = preflight_value["mesh"]
    source_volume_error = (
        abs(mesh["volume_m3"]["2"] - mesh["declared_polygonal_source_volume_m3"])
        / mesh["declared_polygonal_source_volume_m3"]
    )
    recovery = producer["h_recovery"]
    algebra = producer["outer_only_algebraic_diagnostics"]
    source_flux = producer["source_cross_section"]["flux"]
    source_error = abs(source_flux["high"] - 1.0)
    references = _oracle_references(contract)
    area = mesh["surface_areas_m2"]["102"]
    disks: list[dict[str, Any]] = []
    for native, reference in zip(
        producer["observation_disks"], references, strict=True
    ):
        ordinary_average = native["flux"]["ordinary"] / area
        high_average = native["flux"]["high"] / area
        relative_error = abs(high_average - reference["average_bz_t"]) / abs(
            reference["average_bz_t"]
        )
        disks.append(
            {
                "attribute": native["attribute"],
                "z_m": native["z_m"],
                "polygonal_area_m2": area,
                "ordinary_flux_wb": native["flux"]["ordinary"],
                "high_flux_wb": native["flux"]["high"],
                "ordinary_average_bz_t": ordinary_average,
                "high_average_bz_t": high_average,
                "oracle_average_bz_t": reference["average_bz_t"],
                "relative_error": relative_error,
                "quadrature_relative_change": native["flux"]["relative_change"],
            }
        )
    norms = metrics["norms"]
    fields_nonzero = all(
        norms[name] > 0.0
        for name in (
            "A_l2_t_m_sqrt_m3",
            "B_l2_t_sqrt_m3",
            "H_l2_a_per_m_sqrt_m3",
            "J_l2_a_per_m2_sqrt_m3",
            "J_raw_l2_a_per_m2_sqrt_m3",
        )
    )
    marker = [1] + [0] * 103
    scientific = {
        "source_normalization_audit": source_audit,
        "source_callback_relative_error": callback_error,
        "source_volume_relative_error": source_volume_error,
        "curved_source_volume_relative_deficit": mesh[
            "curved_source_volume_relative_deficit"
        ],
        "primary_pcg": primary,
        "source_riesz": producer["source_riesz"],
        "outer_only_algebraic_diagnostics": algebra,
        "h_recovery": recovery,
        "div_b_relative_l2": norms["div_B_relative_l2"],
        "source_cross_section": {
            "attribute": 101,
            "expected_current_a": 1.0,
            "ordinary_flux_a": source_flux["ordinary"],
            "high_flux_a": source_flux["high"],
            "relative_error": source_error,
            "quadrature_relative_change": source_flux["relative_change"],
        },
        "observation_disks": disks,
        "fields_finite_and_nonzero": fields_nonzero,
        "legacy_point_line_diagnostics_used_for_acceptance": False,
        "rescaling": False,
    }
    gates = [
        _gate("preflight:no-solve-import", 1.0, 1.0, comparison="=="),
        _gate(
            "tesla:outer-only-essential-marker",
            float(producer["essential_boundary_marker"] == marker),
            1.0,
            comparison="==",
        ),
        _gate(
            "tesla:outer-only-zero-tangential-marker",
            float(producer["zero_tangential_boundary_marker"] == marker),
            1.0,
            comparison="==",
        ),
        _gate(
            "tesla:outer-essential-true-dofs",
            float(producer["outer_essential_true_dofs"]),
            11631.0,
            comparison="==",
        ),
        _gate(
            "source:analytic-integral",
            source_integral_error,
            thresholds["source_integral_relative_error"],
        ),
        _gate(
            "source:callback-midpoint",
            callback_error,
            thresholds["source_callback_relative_error"],
        ),
        _gate(
            "source:MFEM-imported-volume",
            source_volume_error,
            thresholds["source_volume_relative_error"],
        ),
        _gate(
            "source:Riesz-iterations",
            float(producer["source_riesz"]["iterations"]),
            float(thresholds["source_riesz_maximum_iterations"]),
        ),
        _gate(
            "source:Riesz-residual",
            producer["source_riesz"]["final_relative_residual"],
            thresholds["source_riesz_relative_residual"],
        ),
        _gate(
            "source:Riesz-configured-tolerance",
            producer["source_riesz"]["final_relative_residual"],
            1e-12,
        ),
        _gate(
            "primary:iterations",
            float(primary["iterations"]),
            float(thresholds["primary_maximum_iterations"]),
        ),
        _gate(
            "primary:relative-residual",
            primary["final_relative_residual"],
            thresholds["primary_relative_residual"],
        ),
        _gate(
            "primary:configured-tolerance",
            primary["final_relative_residual"],
            1e-12,
        ),
        _gate(
            "source:gradient-compatibility-outer-only",
            algebra["source_gradient_compatibility_relative"],
            thresholds["source_gradient_compatibility"],
        ),
        _gate(
            "source:clean-weak-divergence-outer-only",
            algebra["clean_source_weak_divergence_relative"],
            thresholds["clean_source_weak_divergence"],
        ),
        _gate(
            "field:div-B",
            norms["div_B_relative_l2"],
            thresholds["div_b_relative_l2"],
        ),
        _gate(
            "H-recovery:stored-dual-residual",
            recovery["stored_tesla_dual_residual"]["relative_residual"],
            thresholds["h_recovery_relative_residual"],
        ),
        _gate(
            "H-recovery:recomputed-dual-residual",
            recovery["mixed_recomputed_dual_residual"]["relative_residual"],
            thresholds["h_recovery_relative_residual"],
        ),
        _gate(
            "H-recovery:stored-vs-recomputed-dual",
            recovery["stored_vs_recomputed_dual"]["relative_difference"],
            thresholds["h_dual_relative_difference"],
        ),
        _gate(
            "Ampere:conformal-discrete-curl-H-flux",
            source_error,
            thresholds["ampere_current_relative_error"],
        ),
        _gate(
            "Ampere:quadrature-repeat",
            source_flux["relative_change"],
            thresholds["functional_quadrature_relative_change"],
        ),
    ]
    for disk in disks:
        gates.extend(
            [
                _gate(
                    f"disk-{disk['attribute']}:analytic-average-Bz",
                    disk["relative_error"],
                    thresholds["disk_average_bz_relative_error"],
                ),
                _gate(
                    f"disk-{disk['attribute']}:quadrature-repeat",
                    disk["quadrature_relative_change"],
                    thresholds["functional_quadrature_relative_change"],
                ),
            ]
        )
    gates.extend(
        [
            _gate(
                "fields:finite-and-nonzero",
                float(fields_nonzero),
                1.0,
                comparison="==",
            ),
            _gate(
                "resources:container-memory-peak",
                float(memory_peak_bytes),
                float(contract["execution"]["memory_bytes"]),
                unit="byte",
            ),
            _gate(
                "resources:wall-time",
                wall_elapsed_s,
                float(contract["execution"]["wall_timeout_s"]),
                unit="s",
            ),
            _gate(
                "operations:no-rescale-no-serial-reopen-acceptance",
                float(
                    not producer["operations"]["rescaling"]
                    and not producer["operations"]["serialization_before_measurement"]
                    and not producer["operations"]["additional_h_recovery_solve"]
                ),
                1.0,
                comparison="==",
            ),
        ]
    )
    return scientific, gates


def _manifest_entries(bundle: Path, exclusions: set[str]) -> dict[str, str]:
    return {
        path.relative_to(bundle).as_posix(): _sha256_file(path)
        for path in sorted(bundle.rglob("*"))
        if path.is_file() and path.name not in exclusions
    }


def _write_manifest(bundle: Path, name: str, exclusions: set[str]) -> None:
    entries = _manifest_entries(bundle, exclusions | {name})
    (bundle / name).write_text(
        "".join(f"{digest}  {path}\n" for path, digest in entries.items()),
        encoding="utf-8",
    )


def _read_manifest(path: Path) -> dict[str, str]:
    entries: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        digest, separator, name = line.partition("  ")
        if (
            separator != "  "
            or not re.fullmatch(r"[0-9a-f]{64}", digest)
            or Path(name).is_absolute()
            or ".." in Path(name).parts
            or name in entries
        ):
            raise D1Error(f"malformed manifest: {path}")
        entries[name] = digest
    return entries


def _verify_manifest(bundle: Path, name: str, exclusions: set[str]) -> None:
    expected = _manifest_entries(bundle, exclusions | {name})
    if _read_manifest(bundle / name) != expected:
        raise D1Error(f"{name} does not match the evidence bundle")


def _readme(status: str) -> str:
    return f"""# MFEM annular-loop v8 D1 discriminator

Status: `{status}`.

This is one bounded, single-mesh analytic discriminator. A pass permits only a
separate mesh/observer/air-domain convergence successor. It does not accept a
magnetic field, current-transfer seam, diode self-field, or release bundle.

The acceptance observables were measured inside the producing MFEM process,
after `TeslaSolver::Solve()` and before serialization. Legacy point/line
diagnostics retained by the frozen adapter are not acceptance evidence.
"""


def run(contract_path: Path, output_dir: Path) -> Path:
    """Run the no-solve preflight, then at most one bounded D1 solve."""
    contract = load_contract(contract_path)
    output_dir = output_dir.resolve()
    if output_dir != (ROOT / "runs" / OUTPUT_NAME).resolve():
        raise D1Error(f"D1 canonical output path changed: {output_dir}")
    if output_dir.exists():
        raise D1Error(f"D1 output directory must be fresh: {output_dir}")
    staging = output_dir.parent / f".{output_dir.name}.in-progress"
    if staging.exists():
        raise D1Error(f"stale D1 staging directory requires audit: {staging}")
    staging.mkdir(parents=True)
    mesh = _resolve(contract["accepted_d0"]["mesh"], "accepted D0 mesh")
    image_id, inspected = _inspect_image(contract["execution"]["image_tag"])
    if image_id != contract["execution"]["image_id"]:
        raise D1Error("D1 image ID changed before execution")
    if _executable_sha256(image_id, PRODUCER_EXECUTABLE) != PRODUCER_EXECUTABLE_SHA256:
        raise D1Error("D1 producer executable changed before execution")
    if (
        _executable_sha256(image_id, PREFLIGHT_EXECUTABLE)
        != PREFLIGHT_EXECUTABLE_SHA256
    ):
        raise D1Error("D1 preflight executable changed before execution")
    shutil.copyfile(contract_path, staging / "benchmark.json")
    shutil.copyfile(mesh, staging / "input.msh")
    write_json(staging / "image-inspect.json", inspected)
    sealed_input = staging / "input.msh"
    if _sha256_file(sealed_input) != MESH_SHA256:
        raise D1Error("sealed D1 input mesh changed before preflight")
    preflight_command = _preflight_command(contract, sealed_input, staging)
    solve_command: list[str] | None = None
    report: dict[str, Any]
    try:
        preflight_result, preflight_elapsed = _run_container(
            preflight_command,
            contract["execution"]["preflight_timeout_s"],
            "physics-visualisations-mfem-v8-d1-preflight",
        )
        _write_process_log(
            staging / "preflight.log", preflight_command, preflight_result
        )
        if (
            preflight_result.returncode != 0
            or not (staging / "preflight.json").is_file()
        ):
            raise D1Error("D1 no-solve production-mesh preflight failed")
        preflight_value = load_json(staging / "preflight.json")
        validate_preflight(preflight_value)
        if _sha256_file(sealed_input) != MESH_SHA256:
            raise D1Error("sealed D1 input mesh changed before solve")
        solve_command = _solver_command(contract, sealed_input, staging)
        solve_result, wall_elapsed = _run_container(
            solve_command,
            contract["execution"]["wall_timeout_s"],
            "physics-visualisations-mfem-v8-d1-once",
        )
        _write_process_log(staging / "solver.log", solve_command, solve_result)
        if solve_result.returncode != 0:
            raise D1Error(f"one-shot D1 producer exited {solve_result.returncode}")
        required_native = {
            "producer-observables.json",
            "metrics.json",
            "container-memory-peak-bytes.txt",
            "A.gf",
            "B.gf",
            "H.gf",
            "J.gf",
            "J-raw.gf",
            "mesh.mesh",
        }
        missing = sorted(
            name for name in required_native if not (staging / name).is_file()
        )
        if missing:
            raise D1Error(f"D1 producer omitted artifacts: {missing}")
        producer = load_json(staging / "producer-observables.json")
        metrics = load_json(staging / "metrics.json")
        peak_text = (
            (staging / "container-memory-peak-bytes.txt")
            .read_text(encoding="utf-8")
            .strip()
        )
        if not peak_text.isdecimal():
            raise D1Error("container memory.peak evidence is malformed")
        memory_peak = int(peak_text)
        scientific, gates = _scientific_and_gates(
            contract,
            preflight_value,
            producer,
            metrics,
            solve_result.stdout,
            wall_elapsed,
            memory_peak,
        )
        passed = all(gate["passed"] for gate in gates)
        status = "d1-pass-proceed-to-convergence" if passed else "d1-rejected"
        report = {
            "$schema": "../../schemas/mfem-annular-v8-d1-report.schema.json",
            "schema_version": "mfem-annular-v8-d1-report/v1",
            "status": status,
            "claim": "single-mesh-analytic-discriminator-not-field-acceptance",
            "benchmark": {
                "id": contract["id"],
                "semantic_sha256": sha256_json(contract),
            },
            "lineage": {
                "accepted_d0_mesh_sha256": MESH_SHA256,
                "accepted_d0_report_sha256": contract["accepted_d0"]["report"][
                    "sha256"
                ],
            },
            "producer": {
                "image_id": image_id,
                "producer_executable_sha256": PRODUCER_EXECUTABLE_SHA256,
                "preflight_executable_sha256": PREFLIGHT_EXECUTABLE_SHA256,
                "mfem_version": "4.9.0",
                "mfem_commit": MFEM_COMMIT,
                "mpi_ranks": 1,
                "threads": 1,
            },
            "execution": {
                "preflight_exit_code": preflight_result.returncode,
                "preflight_wall_elapsed_s": preflight_elapsed,
                "solve_exit_code": solve_result.returncode,
                "solve_wall_elapsed_s": wall_elapsed,
                "container_memory_peak_bytes": memory_peak,
                "retry_count": 0,
            },
            "preflight": preflight_value,
            "scientific": scientific,
            "gates": gates,
            "next_step": (
                "separate convergence successor"
                if passed
                else "retain rejected D1 evidence"
            ),
            "release_acceptance": False,
        }
        _schema_validate(report, REPORT_SCHEMA_PATH, "D1 report")
        write_json(staging / "report.json", report)
        write_json(
            staging / "commands.json",
            {
                "producing_command": (
                    "uv run --frozen python -m physics_visualisations."
                    "mfem_annular_v8_d1 run --output-dir "
                    f"{output_dir.relative_to(ROOT)}"
                ),
                "preflight_container_command": preflight_command,
                "solve_container_command": solve_command,
            },
        )
        (staging / "README.md").write_text(_readme(status), encoding="utf-8")
        actual = {path.name for path in staging.iterdir() if path.is_file()}
        if actual != SUCCESS_FILES:
            raise D1Error(f"successful D1 producer inventory changed: {sorted(actual)}")
        _write_manifest(
            staging,
            "SHA256SUMS",
            {"validation-report.json", "VALIDATION_SHA256SUMS"},
        )
        staging.rename(output_dir)
        if not passed:
            raise D1Error("published D1 evidence failed one or more frozen gates")
        return output_dir / "report.json"
    except BaseException as error:
        if staging.exists():
            failure = {
                "schema_version": "mfem-annular-v8-d1-failure/v1",
                "status": "d1-execution-failed",
                "benchmark_semantic_sha256": sha256_json(contract),
                "error_type": type(error).__name__,
                "error": str(error),
                "preflight_command": preflight_command,
                "solve_command": solve_command,
                "retry_count": 0,
            }
            write_json(staging / "failure.json", failure)
            if not (staging / "README.md").exists():
                (staging / "README.md").write_text(
                    _readme("d1-execution-failed"), encoding="utf-8"
                )
            _write_manifest(
                staging,
                "SHA256SUMS",
                {"validation-report.json", "VALIDATION_SHA256SUMS"},
            )
            staging.rename(output_dir)
        raise


def validate_run(output_dir: Path, contract_path: Path = CONTRACT_PATH) -> Path:
    """Append independent validation without reopening serialized FE fields."""
    contract = load_contract(contract_path)
    output_dir = output_dir.resolve()
    if (output_dir / "validation-report.json").exists() or (
        output_dir / "VALIDATION_SHA256SUMS"
    ).exists():
        raise D1Error("D1 validation evidence already exists")
    _verify_manifest(
        output_dir,
        "SHA256SUMS",
        {"validation-report.json", "VALIDATION_SHA256SUMS"},
    )
    if load_json(output_dir / "benchmark.json") != contract:
        raise D1Error("D1 benchmark snapshot changed")
    report = load_json(output_dir / "report.json")
    _schema_validate(report, REPORT_SCHEMA_PATH, "D1 report")
    preflight_value = load_json(output_dir / "preflight.json")
    producer = load_json(output_dir / "producer-observables.json")
    metrics = load_json(output_dir / "metrics.json")
    solver_log = (output_dir / "solver.log").read_text(encoding="utf-8")
    marker = "stdout:\n"
    end_marker = "\nstderr:\n"
    if marker not in solver_log or end_marker not in solver_log:
        raise D1Error("sealed solver log framing changed")
    stdout = solver_log.split(marker, 1)[1].split(end_marker, 1)[0]
    scientific, gates = _scientific_and_gates(
        contract,
        preflight_value,
        producer,
        metrics,
        stdout,
        report["execution"]["solve_wall_elapsed_s"],
        report["execution"]["container_memory_peak_bytes"],
    )
    effective = topology_v3.effective_contract(
        topology_v3.load_contract(TOPOLOGY_CONTRACT_PATH)
    )
    oracle = topology_v2.compute_oracle(effective)
    d0_report = load_json(_resolve(contract["accepted_d0"]["report"], "D0 report"))
    if oracle != d0_report["fixed_order_oracle"]:
        raise D1Error("independent dual-route oracle changed")
    status = (
        "d1-pass-proceed-to-convergence"
        if all(gate["passed"] for gate in gates)
        else "d1-rejected"
    )
    if (
        scientific != report["scientific"]
        or gates != report["gates"]
        or status != report["status"]
    ):
        raise D1Error("independent D1 recomputation differs from producer report")
    validation = {
        "schema_version": "mfem-annular-v8-d1-validation/v1",
        "status": status,
        "benchmark_semantic_sha256": sha256_json(contract),
        "producer_seal_sha256": _sha256_file(output_dir / "SHA256SUMS"),
        "report_sha256": _sha256_file(output_dir / "report.json"),
        "mesh_sha256": _sha256_file(output_dir / "input.msh"),
        "independently_recomputed_from_native_json_and_solver_stdout": True,
        "independently_recomputed_complete_dual_route_oracle": True,
        "serialized_fields_reopened_for_acceptance": False,
        "gates": gates,
        "release_acceptance": False,
    }
    _schema_validate(validation, VALIDATION_SCHEMA_PATH, "D1 validation")
    write_json(output_dir / "validation-report.json", validation)
    _write_manifest(
        output_dir,
        "VALIDATION_SHA256SUMS",
        set(SUCCESS_FILES) | {"VALIDATION_SHA256SUMS"},
    )
    reopen(output_dir, contract_path)
    if status != "d1-pass-proceed-to-convergence":
        raise D1Error("independent D1 validation rejected the discriminator")
    return output_dir / "validation-report.json"


def reopen(output_dir: Path, contract_path: Path = CONTRACT_PATH) -> dict[str, Any]:
    contract = load_contract(contract_path)
    output_dir = output_dir.resolve()
    actual = {path.name for path in output_dir.iterdir() if path.is_file()}
    expected = SUCCESS_FILES | {
        "SHA256SUMS",
        "validation-report.json",
        "VALIDATION_SHA256SUMS",
    }
    if actual != expected or any(path.is_dir() for path in output_dir.iterdir()):
        raise D1Error("validated D1 bundle inventory changed")
    _verify_manifest(
        output_dir,
        "SHA256SUMS",
        {"validation-report.json", "VALIDATION_SHA256SUMS"},
    )
    validator_manifest = _read_manifest(output_dir / "VALIDATION_SHA256SUMS")
    if set(validator_manifest) != {"SHA256SUMS", "validation-report.json"}:
        raise D1Error("D1 validation seal inventory changed")
    for name, digest in validator_manifest.items():
        if _sha256_file(output_dir / name) != digest:
            raise D1Error(f"D1 validation-sealed artifact changed: {name}")
    report = load_json(output_dir / "report.json")
    validation = load_json(output_dir / "validation-report.json")
    if load_json(output_dir / "benchmark.json") != contract:
        raise D1Error("D1 benchmark snapshot changed")
    if (
        report["status"] != validation["status"]
        or report["gates"] != validation["gates"]
        or validation["report_sha256"] != _sha256_file(output_dir / "report.json")
    ):
        raise D1Error("D1 report/validation linkage changed")
    return {
        "status": validation["status"],
        "report_sha256": validation["report_sha256"],
        "validation_sha256": _sha256_file(output_dir / "validation-report.json"),
        "producer_seal_sha256": _sha256_file(output_dir / "SHA256SUMS"),
        "validation_seal_sha256": _sha256_file(output_dir / "VALIDATION_SHA256SUMS"),
        "release_acceptance": False,
    }


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--benchmark", type=Path, default=CONTRACT_PATH)
    subparsers = parser.add_subparsers(dest="command", required=True)
    subparsers.add_parser("preflight")
    for name in ("run", "validate", "reopen"):
        command = subparsers.add_parser(name)
        command.add_argument("--output-dir", type=Path, required=True)
    return parser


def main() -> int:
    args = _parser().parse_args()
    if args.command == "preflight":
        print(json.dumps(preflight(args.benchmark), indent=2, sort_keys=True))
    elif args.command == "run":
        print(run(args.benchmark, args.output_dir))
    elif args.command == "validate":
        print(validate_run(args.output_dir, args.benchmark))
    else:
        print(json.dumps(reopen(args.output_dir, args.benchmark), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
