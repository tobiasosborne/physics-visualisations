"""Fail-closed Gmsh/DEVSIM runner for the finite-contact 3D study.

The topology probe remains a bounded no-PDE command.  The production runner is
separate, serial, content-addressed, and refuses to launch its first DEVSIM
worker until the exact accepted direct-3D v1 source artifacts are frozen in the
study.  Failed and interrupted attempts remain rejected, checksummed evidence.
"""

from __future__ import annotations

import argparse
import bisect
import contextlib
import hashlib
import io
import itertools
import json
import math
import os
import platform
import shlex
import signal
import subprocess
import sys
import time
import traceback
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator

from .gmsh_mesh_3d import (
    Mesh3DContractError,
    MeshElement,
    ParsedMsh22,
    parse_msh22,
)
from .io import load_json, sha256_json, write_json

ROOT = Path(__file__).resolve().parents[2]
SCHEMA_PATH = ROOT / "schemas" / "benchmark-3d-partial-contact-study.schema.json"
DEFAULT_STUDY_PATH = (
    ROOT / "benchmarks" / "pn-junction-3d-partial-contact-study-v0.json"
)
DEFAULT_OUTPUT_DIR = (
    ROOT / "runs" / "2026-07-16-pn-junction-3d-partial-contact-study-v0"
)
RUN_CONFIG_SCHEMA_PATH = ROOT / "schemas" / "partial-contact-3d-run-config.schema.json"
RAW_RESULT_SCHEMA_PATH = ROOT / "schemas" / "partial-contact-3d-raw-result.schema.json"
MESH_MANIFEST_SCHEMA_PATH = (
    ROOT / "schemas" / "partial-contact-3d-mesh-manifest.schema.json"
)
EXECUTION_REPORT_SCHEMA_PATH = (
    ROOT / "schemas" / "partial-contact-3d-execution-report.schema.json"
)
RESULT_INDEX_SCHEMA_PATH = (
    ROOT / "schemas" / "partial-contact-3d-result-index.schema.json"
)

PARTIAL_DEVICE = "pn_junction_3d_partial_contact_study"
PARTIAL_REGION = "bulk"
PARTIAL_MESH = "pn_junction_3d_partial_contact_study_mesh"


class PartialContact3DContractError(RuntimeError):
    """The finite-contact geometry or evidence contract is inconsistent."""


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _validate_json_artifact(
    value: dict[str, Any], schema_path: Path, label: str
) -> None:
    schema = load_json(schema_path)
    Draft202012Validator.check_schema(schema)
    errors = sorted(
        Draft202012Validator(schema).iter_errors(value),
        key=lambda error: list(error.absolute_path),
    )
    if errors:
        first = errors[0]
        location = ".".join(str(item) for item in first.absolute_path) or "<root>"
        raise PartialContact3DContractError(
            f"{label} schema violation at {location}: {first.message}"
        )


def _execution_policy(study: dict[str, Any]) -> dict[str, Any]:
    execution = study["execution"]
    return {
        "serial_required": execution["serial_required"],
        "thread_count": execution["thread_count"],
        "lane_order": execution["lane_order"],
        "process_timeouts_s": execution["process_timeouts_s"],
        "maximum_resident_memory_bytes": execution["maximum_resident_memory_bytes"],
        "minimum_available_memory_reserve_bytes": execution[
            "minimum_available_memory_reserve_bytes"
        ],
        "source_validator_timeout_s": execution["source_validator_timeout_s"],
        "memory_poll_interval_s": execution["memory_poll_interval_s"],
        "termination_grace_s": execution["termination_grace_s"],
        "memory_enforcement": execution["memory_enforcement"],
    }


def _expected_counts(policy: dict[str, Any]) -> dict[str, int]:
    x_intervals = 2 * (policy["x_nodes_per_half"] - 1)
    transverse_intervals = 2 * (policy["terminal_margin_nodes"] - 1) + (
        policy["contact_span_nodes"] - 1
    )
    unique_x = x_intervals + 1
    unique_transverse = transverse_intervals + 1
    patch_triangles = 2 * (policy["contact_span_nodes"] - 1) ** 2
    terminal_triangles = 2 * transverse_intervals**2
    return {
        "expected_unique_x_count": unique_x,
        "expected_unique_y_count": unique_transverse,
        "expected_unique_z_count": unique_transverse,
        "expected_node_count": unique_x * unique_transverse**2,
        "expected_tetrahedron_count": (6 * x_intervals * transverse_intervals**2),
        "expected_anode_triangle_count": patch_triangles,
        "expected_cathode_triangle_count": patch_triangles,
        "expected_anode_insulator_triangle_count": (
            terminal_triangles - patch_triangles
        ),
        "expected_cathode_insulator_triangle_count": (
            terminal_triangles - patch_triangles
        ),
        "expected_junction_triangle_count": terminal_triangles,
        "expected_sidewall_triangle_count": (8 * x_intervals * transverse_intervals),
    }


def _validate_semantics(study: dict[str, Any]) -> None:
    geometry = study["geometry"]
    patches = geometry["contact_patches"]
    anode = patches["anode"]
    cathode = patches["cathode"]
    if anode["plane"] != "x-min" or cathode["plane"] != "x-max":
        raise PartialContact3DContractError(
            "anode/cathode planes must be x-min/x-max respectively"
        )
    if anode["outward_normal"] != [-1.0, 0.0, 0.0]:
        raise PartialContact3DContractError("anode outward normal must be -x")
    if cathode["outward_normal"] != [1.0, 0.0, 0.0]:
        raise PartialContact3DContractError("cathode outward normal must be +x")
    for axis in ("y", "z"):
        interval_name = f"{axis}_interval_m"
        if anode[interval_name] != cathode[interval_name]:
            raise PartialContact3DContractError(
                f"anode and cathode {axis} intervals must be identical"
            )
        low, high = anode[interval_name]
        extent = geometry["width_m" if axis == "y" else "depth_m"]
        if not (0.0 < low < high < extent):
            raise PartialContact3DContractError(
                f"contact {axis} interval must be strictly inside the terminal face"
            )
        if not math.isclose(low + high, extent, rel_tol=0.0, abs_tol=1e-21):
            raise PartialContact3DContractError(
                f"contact {axis} interval must be centred"
            )
    area = (anode["y_interval_m"][1] - anode["y_interval_m"][0]) * (
        anode["z_interval_m"][1] - anode["z_interval_m"][0]
    )
    if not math.isclose(area, geometry["contact_area_m2"], rel_tol=1e-15):
        raise PartialContact3DContractError("contact area does not match its bounds")
    terminal_area = geometry["width_m"] * geometry["depth_m"]
    if not math.isclose(
        terminal_area, geometry["terminal_face_area_m2"], rel_tol=1e-15
    ):
        raise PartialContact3DContractError("terminal face area is inconsistent")
    if not math.isclose(
        area / terminal_area,
        geometry["contact_area_fraction"],
        rel_tol=1e-15,
    ):
        raise PartialContact3DContractError("contact area fraction is inconsistent")

    groups = study["topology"]["physical_groups"]
    dimension_tags = [(group["dimension"], group["tag"]) for group in groups.values()]
    if len(set(dimension_tags)) != len(dimension_tags):
        raise PartialContact3DContractError(
            "physical-group tags must be unique within each dimension"
        )

    policies = [study["topology_probe"], *study["mesh_levels"]]
    for policy in policies:
        for key, expected in _expected_counts(policy).items():
            if policy[key] != expected:
                raise PartialContact3DContractError(
                    f"{policy['id']} {key}={policy[key]} but structured topology "
                    f"requires {expected}"
                )
    level_ids = [level["id"] for level in study["mesh_levels"]]
    if level_ids != ["coarse", "medium", "fine"]:
        raise PartialContact3DContractError(
            "mesh levels must be ordered coarse, medium, fine"
        )
    for key in (
        "expected_node_count",
        "expected_tetrahedron_count",
        "expected_unique_x_count",
        "expected_unique_y_count",
    ):
        values = [level[key] for level in study["mesh_levels"]]
        if values != sorted(values) or len(set(values)) != len(values):
            raise PartialContact3DContractError(
                f"mesh refinement must strictly increase {key}"
            )

    units = study["unit_boundary"]
    if not math.isclose(
        units["contact_area_m2"], geometry["contact_area_m2"], rel_tol=0.0
    ):
        raise PartialContact3DContractError(
            "terminal-current unit boundary uses the wrong contact area"
        )
    if (
        "get_contact_current"
        not in study["observable_definitions"]["conservative_terminal_current"]["owner"]
    ):
        raise PartialContact3DContractError(
            "conservative terminal current must remain owned by DEVSIM"
        )

    base_path = _safe_repo_path(ROOT, study["inputs"]["base_benchmark"]["path"])
    if base_path.is_file():
        base = load_json(base_path)
        for name in ("potential_solve", "drift_diffusion_solve"):
            if study["solver"][name] != base["solver"][name]:
                raise PartialContact3DContractError(
                    f"partial-contact {name} changed from the base benchmark"
                )
    source = study["inputs"]["full_face_control"]
    hash_fields = (
        "validation_report_sha256",
        "field_bundle_index_sha256",
        "fine_raw_result_sha256",
        "run_inventory_sha256",
    )
    sentinel = source["unfrozen_hash_sentinel"]
    if any(
        value == sentinel for value in (source[name] for name in hash_fields)
    ) and not all(source[name] == sentinel for name in hash_fields):
        raise PartialContact3DContractError(
            "accepted full-face artifact hashes must be frozen together"
        )
    policy = _execution_policy(study)
    if policy["lane_order"] != study["execution"]["lane_order"]:
        raise PartialContact3DContractError("execution lane order changed")
    for lane in _declared_configs(study):
        timeout_class = lane["timeout_class"]
        if timeout_class not in policy["process_timeouts_s"]:
            raise PartialContact3DContractError(
                f"lane {lane['id']} has no frozen timeout class"
            )
        if timeout_class not in policy["maximum_resident_memory_bytes"]:
            raise PartialContact3DContractError(
                f"lane {lane['id']} has no frozen memory class"
            )


def load_study(path: Path = DEFAULT_STUDY_PATH) -> tuple[dict[str, Any], str]:
    study = load_json(path)
    validator = Draft202012Validator(load_json(SCHEMA_PATH))
    errors = sorted(validator.iter_errors(study), key=lambda error: list(error.path))
    if errors:
        first = errors[0]
        location = ".".join(str(value) for value in first.path) or "<root>"
        raise PartialContact3DContractError(
            f"partial-contact study schema violation at {location}: {first.message}"
        )
    _validate_semantics(study)
    return study, sha256_json(study)


def _safe_repo_path(root: Path, relative: str) -> Path:
    root = root.resolve()
    candidate = (root / relative).resolve()
    if not candidate.is_relative_to(root):
        raise PartialContact3DContractError(
            f"referenced path escapes repository root: {relative}"
        )
    return candidate


def _verify_inventory(run_path: Path, inventory_path: Path) -> dict[str, str]:
    entries: dict[str, str] = {}
    for line in inventory_path.read_text(encoding="utf-8").splitlines():
        try:
            expected, name = line.split("  ", 1)
        except ValueError as error:
            raise PartialContact3DContractError(
                "full-face SHA256SUMS contains a malformed line"
            ) from error
        relative = Path(name)
        artifact = (run_path / relative).resolve()
        if (
            len(expected) != 64
            or any(character not in "0123456789abcdef" for character in expected)
            or relative.is_absolute()
            or not artifact.is_relative_to(run_path.resolve())
            or name in entries
        ):
            raise PartialContact3DContractError(
                "full-face SHA256SUMS contains an unsafe or duplicate entry"
            )
        entries[name] = expected
    actual = {
        str(path.relative_to(run_path))
        for path in run_path.rglob("*")
        if path.is_file() and path.name != "SHA256SUMS"
    }
    if list(entries) != sorted(entries) or set(entries) != actual:
        raise PartialContact3DContractError(
            "full-face SHA256SUMS is unsorted or does not inventory every file"
        )
    for name, expected in entries.items():
        path = run_path / name
        if path.is_symlink() or _sha256_file(path) != expected:
            raise PartialContact3DContractError(
                f"full-face SHA256SUMS mismatch for {name}"
            )
    return entries


def _admit_full_face_source(
    study: dict[str, Any], *, root: Path, run_validator: bool
) -> dict[str, Any]:
    """Admit only the exact, independently reopened accepted v1 artifacts."""

    source = study["inputs"]["full_face_control"]
    sentinel = source["unfrozen_hash_sentinel"]
    hash_fields = {
        "validation_report_path": "validation_report_sha256",
        "field_bundle_index_path": "field_bundle_index_sha256",
        "fine_raw_result_path": "fine_raw_result_sha256",
        "run_inventory_path": "run_inventory_sha256",
    }
    if any(source[hash_name] == sentinel for hash_name in hash_fields.values()):
        raise PartialContact3DContractError(
            "accepted full-face v1 artifact hashes are not frozen in the partial-"
            "contact benchmark"
        )
    run_path = _safe_repo_path(root, source["run_path"])
    artifacts: dict[str, Path] = {}
    for path_name, hash_name in hash_fields.items():
        path = (run_path / source[path_name]).resolve()
        if not path.is_relative_to(run_path) or not path.is_file():
            raise PartialContact3DContractError(
                f"accepted full-face artifact is missing: {source[path_name]}"
            )
        observed = _sha256_file(path)
        if observed != source[hash_name]:
            raise PartialContact3DContractError(
                f"accepted full-face artifact hash mismatch for {source[path_name]}"
            )
        artifacts[path_name] = path

    inventory = _verify_inventory(run_path, artifacts["run_inventory_path"])
    for path_name in (
        "validation_report_path",
        "field_bundle_index_path",
        "fine_raw_result_path",
    ):
        relative = source[path_name]
        if inventory.get(relative) != source[path_name.replace("_path", "_sha256")]:
            raise PartialContact3DContractError(
                f"full-face inventory does not bind {relative} to its frozen hash"
            )

    report = load_json(artifacts["validation_report_path"])
    report_schema = root / "schemas" / "validation-report-3d-symmetry-v1.schema.json"
    _validate_json_artifact(report, report_schema, "accepted full-face report")
    expected_report = {
        "study_id": source["id"],
        "study_sha256": source["study_sha256"],
        "status": source["required_status"],
        "claim_level": source["required_claim_level"],
        "phase": source["required_phase"],
    }
    if any(report.get(name) != expected for name, expected in expected_report.items()):
        raise PartialContact3DContractError(
            "accepted full-face report identity/status/claim changed"
        )
    if not report.get("gates") or any(not gate["passed"] for gate in report["gates"]):
        raise PartialContact3DContractError(
            "accepted full-face report contains a missing or failing gate"
        )

    index = load_json(artifacts["field_bundle_index_path"])
    _validate_json_artifact(
        index, root / "schemas" / "field-bundle-index.schema.json", "full-face index"
    )
    validation = index.get("validation", {})
    linked_report = (
        artifacts["field_bundle_index_path"].parent / validation.get("report_path", "")
    ).resolve()
    if (
        validation.get("status") != source["required_status"]
        or validation.get("claim_level") != source["required_claim_level"]
        or linked_report != artifacts["validation_report_path"]
        or validation.get("report_sha256") != source["validation_report_sha256"]
    ):
        raise PartialContact3DContractError(
            "accepted full-face index/report linkage changed"
        )

    raw = load_json(artifacts["fine_raw_result_path"])
    accepted_ids = study["state_policy"]["accepted_state_ids"]
    if (
        raw.get("id") != "primary-fine-full"
        or raw.get("mesh_level") != "fine"
        or raw.get("precision") != "extended"
        or raw.get("solver_tolerance") != "baseline"
        or [state.get("id") for state in raw.get("states", [])] != accepted_ids
    ):
        raise PartialContact3DContractError(
            "accepted full-face fine raw result identity or state order changed"
        )
    processes = report.get("summaries", {}).get("processes", [])
    matching = [item for item in processes if item.get("id") == "primary-fine-full"]
    if (
        len(matching) != 1
        or not matching[0].get("completed")
        or matching[0].get("output_sha256") != source["fine_raw_result_sha256"]
    ):
        raise PartialContact3DContractError(
            "accepted full-face report does not bind the fine raw process output"
        )

    validator: dict[str, Any] = {"executed": False}
    if run_validator:
        command = shlex.split(source["required_validator_command"])
        completed = subprocess.run(
            command,
            cwd=root,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            check=False,
            timeout=study["execution"]["source_validator_timeout_s"],
            text=True,
        )
        validator = {
            "executed": True,
            "command": command,
            "command_sha256": sha256_json(command),
            "return_code": completed.returncode,
            "output_sha256": hashlib.sha256(
                completed.stdout.encode("utf-8")
            ).hexdigest(),
        }
        if completed.returncode != 0:
            raise PartialContact3DContractError(
                "the exact full-face v1 validator did not accept the frozen source"
            )
    return {
        "status": "admitted",
        "study_sha256": source["study_sha256"],
        "validation_report_sha256": source["validation_report_sha256"],
        "field_bundle_index_sha256": source["field_bundle_index_sha256"],
        "fine_raw_result_sha256": source["fine_raw_result_sha256"],
        "run_inventory_sha256": source["run_inventory_sha256"],
        "validator": validator,
    }


def preflight(
    study_path: Path = DEFAULT_STUDY_PATH,
    *,
    root: Path = ROOT,
    check_dependencies: bool = True,
) -> dict[str, Any]:
    """Check the frozen seam without generating a mesh or creating a PDE."""

    root = root.resolve()
    study, study_sha256 = load_study(study_path)
    checks: list[dict[str, Any]] = []
    blockers: list[str] = []

    for input_name, path_key, hash_key in (
        ("base-benchmark", "path", "sha256"),
        ("full-face-study", "study_path", "study_sha256"),
    ):
        section = (
            study["inputs"]["base_benchmark"]
            if input_name == "base-benchmark"
            else study["inputs"]["full_face_control"]
        )
        path = _safe_repo_path(root, section[path_key])
        if not path.is_file():
            raise PartialContact3DContractError(
                f"required {input_name} is missing: {path}"
            )
        observed = sha256_json(load_json(path))
        if observed != section[hash_key]:
            raise PartialContact3DContractError(
                f"{input_name} canonical SHA-256 mismatch: observed {observed}, "
                f"expected {section[hash_key]}"
            )
        checks.append(
            {"id": f"input:{input_name}:sha256", "status": "passed", "sha256": observed}
        )

    if check_dependencies:
        captured = io.StringIO()
        with contextlib.redirect_stdout(captured), contextlib.redirect_stderr(captured):
            import devsim
            import gmsh

            gmsh_version = gmsh.__version__
            devsim_info = devsim.get_parameter(name="info")
        required_gmsh = study["generator"]["required_version"]
        if gmsh_version != required_gmsh:
            raise PartialContact3DContractError(
                f"Gmsh {required_gmsh} required; found {gmsh_version}"
            )
        devsim_version = devsim_info["version"]
        required_devsim = study["devsim_import"]["required_version"]
        if devsim_version != required_devsim:
            raise PartialContact3DContractError(
                f"DEVSIM {required_devsim} required; found {devsim_version}"
            )
        if not devsim_info.get("extended_precision", False):
            raise PartialContact3DContractError(
                "DEVSIM extended precision is required but unavailable"
            )
        checks.extend(
            [
                {"id": "dependency:gmsh", "status": "passed", "version": gmsh_version},
                {
                    "id": "dependency:devsim",
                    "status": "passed",
                    "version": devsim_version,
                    "pde_solve_performed": False,
                    "dependency_bootstrap_log_sha256": hashlib.sha256(
                        captured.getvalue().encode("utf-8")
                    ).hexdigest(),
                },
            ]
        )

    try:
        admitted = _admit_full_face_source(study, root=root, run_validator=False)
    except (OSError, ValueError, PartialContact3DContractError) as error:
        blockers.append(str(error))
    else:
        checks.append(
            {
                "id": "control:exact-content-addressed-source",
                "status": "passed",
                **{
                    name: value
                    for name, value in admitted.items()
                    if name not in {"status", "validator"}
                },
            }
        )

    return {
        "schema_version": "partial-contact-3d-preflight/v0",
        "study_id": study["id"],
        "study_sha256": study_sha256,
        "contract_status": "passed",
        "solve_admission": "ready" if not blockers else "blocked",
        "checks": checks,
        "blockers": blockers,
        "mesh_generated": False,
        "devsim_device_created": False,
        "pde_models_created": False,
        "pde_solve_performed": False,
        "execution_policy": _execution_policy(study),
        "execution_policy_sha256": sha256_json(_execution_policy(study)),
        "declared_processes": _declared_configs(study),
        "canonical_command": study["execution"]["canonical_command"],
    }


def _mesh_policy(study: dict[str, Any], policy_id: str) -> dict[str, Any]:
    policies = [study["topology_probe"], *study["mesh_levels"]]
    try:
        return next(policy for policy in policies if policy["id"] == policy_id)
    except StopIteration as error:
        raise PartialContact3DContractError(
            f"unknown mesh policy {policy_id!r}"
        ) from error


def _declared_configs(study: dict[str, Any]) -> list[dict[str, Any]]:
    """Return the exact serial lane plan without touching a mesh or solver."""

    screen_ids = study["state_policy"]["screen_state_ids"]
    accepted_ids = study["state_policy"]["accepted_state_ids"]
    configs: list[dict[str, Any]] = []
    for level in ("coarse", "medium", "fine"):
        timeout_class = f"{level}-screen"
        for short, mode in (
            ("partial", "partial-contact"),
            ("control", "full-face-control"),
        ):
            configs.append(
                {
                    "id": f"{short}-{level}-screen",
                    "phase": "screen",
                    "boundary_mode": mode,
                    "mesh_level": level,
                    "state_ids": screen_ids,
                    "precision": "extended",
                    "solver_tolerance": "baseline",
                    "timeout_class": timeout_class,
                }
            )
    for short, mode in (
        ("partial", "partial-contact"),
        ("control", "full-face-control"),
    ):
        configs.append(
            {
                "id": f"{short}-fine-tight",
                "phase": "screen",
                "boundary_mode": mode,
                "mesh_level": "fine",
                "state_ids": screen_ids,
                "precision": "extended",
                "solver_tolerance": "tight",
                "timeout_class": "fine-tight",
            }
        )
    for short, mode in (
        ("partial", "partial-contact"),
        ("control", "full-face-control"),
    ):
        configs.append(
            {
                "id": f"{short}-fine-full",
                "phase": "full",
                "boundary_mode": mode,
                "mesh_level": "fine",
                "state_ids": accepted_ids,
                "precision": "extended",
                "solver_tolerance": "baseline",
                "timeout_class": "fine-full",
            }
        )
    if [config["id"] for config in configs] != study["execution"]["lane_order"]:
        raise PartialContact3DContractError(
            "derived process plan differs from the frozen lane order"
        )
    return configs


def _build_run_config(
    study: dict[str, Any],
    study_hash: str,
    declaration: dict[str, Any],
    mesh_manifest: dict[str, Any],
    source_admission: dict[str, Any],
) -> dict[str, Any]:
    level_entry = mesh_manifest["levels"][declaration["mesh_level"]]
    artifact = level_entry[
        "partial" if declaration["boundary_mode"] == "partial-contact" else "control"
    ]
    timeout_class = declaration["timeout_class"]
    config = {
        "$schema": "../../../schemas/partial-contact-3d-run-config.schema.json",
        "schema_version": "partial-contact-3d-run-config/v0",
        "study": {"id": study["id"], "sha256": study_hash},
        "source_admission": {
            name: source_admission[name]
            for name in (
                "study_sha256",
                "validation_report_sha256",
                "field_bundle_index_sha256",
                "fine_raw_result_sha256",
                "run_inventory_sha256",
            )
        },
        **{
            name: declaration[name]
            for name in (
                "id",
                "phase",
                "boundary_mode",
                "mesh_level",
                "state_ids",
                "precision",
                "solver_tolerance",
            )
        },
        "mesh": {
            name: artifact[name]
            for name in (
                "si_path",
                "si_sha256",
                "native_path",
                "native_sha256",
                "audit_path",
                "audit_sha256",
                "volume_topology_sha256",
            )
        },
        "execution": {
            "timeout_class": timeout_class,
            "timeout_s": study["execution"]["process_timeouts_s"][timeout_class],
            "maximum_resident_memory_bytes": study["execution"][
                "maximum_resident_memory_bytes"
            ][timeout_class],
            "thread_count": study["execution"]["thread_count"],
        },
    }
    _validate_json_artifact(config, RUN_CONFIG_SCHEMA_PATH, "DEVSIM run config")
    _validate_run_config_semantics(config, study, study_hash, mesh_manifest)
    return config


def _validate_run_config_semantics(
    config: dict[str, Any],
    study: dict[str, Any],
    study_hash: str,
    mesh_manifest: dict[str, Any],
) -> None:
    declarations = {item["id"]: item for item in _declared_configs(study)}
    declaration = declarations.get(config.get("id"))
    if declaration is None:
        raise PartialContact3DContractError("run config uses an undeclared lane")
    for name in (
        "phase",
        "boundary_mode",
        "mesh_level",
        "state_ids",
        "precision",
        "solver_tolerance",
    ):
        if config[name] != declaration[name]:
            raise PartialContact3DContractError(
                f"run config {config['id']} changed frozen field {name}"
            )
    timeout_class = declaration["timeout_class"]
    expected_execution = {
        "timeout_class": timeout_class,
        "timeout_s": study["execution"]["process_timeouts_s"][timeout_class],
        "maximum_resident_memory_bytes": study["execution"][
            "maximum_resident_memory_bytes"
        ][timeout_class],
        "thread_count": 1,
    }
    if config["execution"] != expected_execution:
        raise PartialContact3DContractError(
            f"run config {config['id']} changed its resource policy"
        )
    if config["study"] != {"id": study["id"], "sha256": study_hash}:
        raise PartialContact3DContractError("run config study identity changed")
    source = study["inputs"]["full_face_control"]
    expected_source = {
        "study_sha256": source["study_sha256"],
        "validation_report_sha256": source["validation_report_sha256"],
        "field_bundle_index_sha256": source["field_bundle_index_sha256"],
        "fine_raw_result_sha256": source["fine_raw_result_sha256"],
        "run_inventory_sha256": source["run_inventory_sha256"],
    }
    if config["source_admission"] != expected_source:
        raise PartialContact3DContractError("run config source identity changed")
    pair = mesh_manifest["levels"][config["mesh_level"]]
    expected_mesh = pair[
        "partial" if config["boundary_mode"] == "partial-contact" else "control"
    ]
    expected_mesh = {
        name: expected_mesh[name]
        for name in (
            "si_path",
            "si_sha256",
            "native_path",
            "native_sha256",
            "audit_path",
            "audit_sha256",
            "volume_topology_sha256",
        )
    }
    if config["mesh"] != expected_mesh:
        raise PartialContact3DContractError("run config mesh identity changed")


def _configure_gmsh(gmsh: Any) -> None:
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.option.setNumber("General.NumThreads", 1)
    gmsh.option.setNumber("Mesh.MaxNumThreads1D", 1)
    gmsh.option.setNumber("Mesh.MaxNumThreads2D", 1)
    gmsh.option.setNumber("Mesh.MaxNumThreads3D", 1)
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.option.setNumber("Mesh.Binary", 0)
    gmsh.option.setNumber("Mesh.SaveAll", 0)
    gmsh.option.setNumber("Mesh.ElementOrder", 1)
    gmsh.option.setNumber("Mesh.RandomFactor", 0)


def generate_gmsh_mesh(
    study: dict[str, Any],
    policy: dict[str, Any],
    output_path: Path,
    *,
    boundary_mode: str,
) -> str:
    """Generate one declared multiblock mesh; this function never calls DEVSIM."""

    if boundary_mode not in {"partial-contact", "full-face-control"}:
        raise PartialContact3DContractError(
            f"unsupported boundary mode {boundary_mode!r}"
        )
    import gmsh

    required_version = study["generator"]["required_version"]
    if gmsh.__version__ != required_version:
        raise PartialContact3DContractError(
            f"Gmsh {required_version} required; found {gmsh.__version__}"
        )
    output_path.parent.mkdir(parents=True, exist_ok=True)
    gmsh.initialize(["partial-contact-3d-topology"], readConfigFiles=False)
    try:
        _configure_gmsh(gmsh)
        gmsh.model.add(f"{study['id']}-{policy['id']}-{boundary_mode}")
        geometry = study["geometry"]
        contact = geometry["contact_patches"]["anode"]
        xs = [0.0, geometry["junction_x_m"], geometry["length_m"]]
        ys = [
            0.0,
            contact["y_interval_m"][0],
            contact["y_interval_m"][1],
            geometry["width_m"],
        ]
        zs = [
            0.0,
            contact["z_interval_m"][0],
            contact["z_interval_m"][1],
            geometry["depth_m"],
        ]

        points: dict[tuple[int, int, int], int] = {}
        for i, x in enumerate(xs):
            for j, y in enumerate(ys):
                for k, z in enumerate(zs):
                    points[i, j, k] = gmsh.model.geo.addPoint(x, y, z)

        x_lines: dict[tuple[int, int, int], int] = {}
        y_lines: dict[tuple[int, int, int], int] = {}
        z_lines: dict[tuple[int, int, int], int] = {}
        for i in range(2):
            for j in range(4):
                for k in range(4):
                    x_lines[i, j, k] = gmsh.model.geo.addLine(
                        points[i, j, k], points[i + 1, j, k]
                    )
        for i in range(3):
            for j in range(3):
                for k in range(4):
                    y_lines[i, j, k] = gmsh.model.geo.addLine(
                        points[i, j, k], points[i, j + 1, k]
                    )
        for i in range(3):
            for j in range(4):
                for k in range(3):
                    z_lines[i, j, k] = gmsh.model.geo.addLine(
                        points[i, j, k], points[i, j, k + 1]
                    )

        xy_surfaces: dict[tuple[int, int, int], int] = {}
        for i in range(2):
            for j in range(3):
                for k in range(4):
                    loop = gmsh.model.geo.addCurveLoop(
                        [
                            x_lines[i, j, k],
                            y_lines[i + 1, j, k],
                            -x_lines[i, j + 1, k],
                            -y_lines[i, j, k],
                        ]
                    )
                    xy_surfaces[i, j, k] = gmsh.model.geo.addPlaneSurface([loop])
        xz_surfaces: dict[tuple[int, int, int], int] = {}
        for i in range(2):
            for j in range(4):
                for k in range(3):
                    loop = gmsh.model.geo.addCurveLoop(
                        [
                            x_lines[i, j, k],
                            z_lines[i + 1, j, k],
                            -x_lines[i, j, k + 1],
                            -z_lines[i, j, k],
                        ]
                    )
                    xz_surfaces[i, j, k] = gmsh.model.geo.addPlaneSurface([loop])
        yz_surfaces: dict[tuple[int, int, int], int] = {}
        for i in range(3):
            for j in range(3):
                for k in range(3):
                    loop = gmsh.model.geo.addCurveLoop(
                        [
                            y_lines[i, j, k],
                            z_lines[i, j + 1, k],
                            -y_lines[i, j, k + 1],
                            -z_lines[i, j, k],
                        ]
                    )
                    yz_surfaces[i, j, k] = gmsh.model.geo.addPlaneSurface([loop])

        volumes: list[int] = []
        for i in range(2):
            for j in range(3):
                for k in range(3):
                    shell = gmsh.model.geo.addSurfaceLoop(
                        [
                            -yz_surfaces[i, j, k],
                            yz_surfaces[i + 1, j, k],
                            xz_surfaces[i, j, k],
                            -xz_surfaces[i, j + 1, k],
                            -xy_surfaces[i, j, k],
                            xy_surfaces[i, j, k + 1],
                        ]
                    )
                    volumes.append(gmsh.model.geo.addVolume([shell]))

        ratio = policy["horizontal_progression_toward_junction"]
        for (i, _, _), tag in x_lines.items():
            gmsh.model.geo.mesh.setTransfiniteCurve(
                tag,
                policy["x_nodes_per_half"],
                "Progression",
                ratio if i == 0 else 1.0 / ratio,
            )
        for (_, j, _), tag in y_lines.items():
            nodes = (
                policy["contact_span_nodes"]
                if j == 1
                else policy["terminal_margin_nodes"]
            )
            gmsh.model.geo.mesh.setTransfiniteCurve(tag, nodes)
        for (_, _, k), tag in z_lines.items():
            nodes = (
                policy["contact_span_nodes"]
                if k == 1
                else policy["terminal_margin_nodes"]
            )
            gmsh.model.geo.mesh.setTransfiniteCurve(tag, nodes)
        all_surfaces = [
            *xy_surfaces.values(),
            *xz_surfaces.values(),
            *yz_surfaces.values(),
        ]
        for tag in all_surfaces:
            gmsh.model.geo.mesh.setTransfiniteSurface(
                tag, study["generator"]["surface_arrangement"]
            )
        for tag in volumes:
            gmsh.model.geo.mesh.setTransfiniteVolume(tag)

        gmsh.model.geo.synchronize()
        groups = study["topology"]["physical_groups"]
        terminal_anode = [yz_surfaces[0, j, k] for j in range(3) for k in range(3)]
        terminal_cathode = [yz_surfaces[2, j, k] for j in range(3) for k in range(3)]
        contact_anode = yz_surfaces[0, 1, 1]
        contact_cathode = yz_surfaces[2, 1, 1]
        junction = [yz_surfaces[1, j, k] for j in range(3) for k in range(3)]
        sidewalls = [
            *[xy_surfaces[i, j, k] for i in range(2) for j in range(3) for k in (0, 3)],
            *[xz_surfaces[i, j, k] for i in range(2) for j in (0, 3) for k in range(3)],
        ]
        entities: dict[str, list[int]] = {
            "Bulk": volumes,
            "Junction": junction,
            "Sidewalls": sidewalls,
        }
        if boundary_mode == "partial-contact":
            entities.update(
                {
                    "Anode": [contact_anode],
                    "Cathode": [contact_cathode],
                    "AnodeTerminalInsulator": [
                        tag for tag in terminal_anode if tag != contact_anode
                    ],
                    "CathodeTerminalInsulator": [
                        tag for tag in terminal_cathode if tag != contact_cathode
                    ],
                }
            )
        else:
            entities.update({"Anode": terminal_anode, "Cathode": terminal_cathode})
        for name, tags in entities.items():
            definition = groups[name]
            gmsh.model.addPhysicalGroup(
                definition["dimension"], tags, tag=definition["tag"], name=name
            )

        gmsh.model.mesh.generate(3)
        gmsh.write(str(output_path))
    finally:
        gmsh.finalize()
    return required_version


def generate_topology_probe(
    study_path: Path,
    output_path: Path,
    *,
    boundary_mode: str = "partial-contact",
) -> dict[str, Any]:
    study, _ = load_study(study_path)
    policy = study["topology_probe"]
    if policy.get("solve_admissible") is not False:
        raise PartialContact3DContractError(
            "the topology probe must be explicitly non-solve-admissible"
        )
    generate_gmsh_mesh(study, policy, output_path, boundary_mode=boundary_mode)
    return audit_mesh(output_path, study, policy, boundary_mode=boundary_mode)


def _prepare_production_meshes(
    study: dict[str, Any], study_hash: str, output_dir: Path
) -> dict[str, Any]:
    """Generate and bind each paired SI/native mesh before solver execution."""

    from .devsim_3d_adapter import create_solver_native_mesh

    levels: dict[str, Any] = {}
    for policy in study["mesh_levels"]:
        pair: dict[str, Any] = {}
        for short, mode in (
            ("partial", "partial-contact"),
            ("control", "full-face-control"),
        ):
            base_name = f"{policy['id']}.{short}"
            si_path = output_dir / "meshes" / f"{base_name}.si.msh"
            native_path = output_dir / "meshes" / f"{base_name}.native-cm.msh"
            audit_path = output_dir / "meshes" / f"{base_name}.audit.json"
            generate_gmsh_mesh(study, policy, si_path, boundary_mode=mode)
            audit = audit_mesh(si_path, study, policy, boundary_mode=mode)
            write_json(audit_path, audit)
            create_solver_native_mesh(
                si_path,
                native_path,
                study["unit_boundary"]["coordinate_m_to_cm_factor"],
                study["acceptance"]["coordinate_identity_tolerance_m"],
            )
            pair[short] = {
                "boundary_mode": mode,
                "si_path": str(si_path.relative_to(output_dir)),
                "si_sha256": _sha256_file(si_path),
                "native_path": str(native_path.relative_to(output_dir)),
                "native_sha256": _sha256_file(native_path),
                "audit_path": str(audit_path.relative_to(output_dir)),
                "audit_sha256": _sha256_file(audit_path),
                "volume_topology_sha256": audit["volume_topology_sha256"],
                "node_count": audit["metrics"]["node_count"],
                "tetrahedron_count": audit["metrics"]["tetrahedron_count"],
            }
        if (
            pair["partial"]["volume_topology_sha256"]
            != pair["control"]["volume_topology_sha256"]
        ):
            raise PartialContact3DContractError(
                f"{policy['id']} partial/control volume topology differs"
            )
        pair["topology_match"] = True
        levels[policy["id"]] = pair
    manifest = {
        "$schema": "../../schemas/partial-contact-3d-mesh-manifest.schema.json",
        "schema_version": "partial-contact-3d-mesh-manifest/v0",
        "study": {"id": study["id"], "sha256": study_hash},
        "levels": levels,
    }
    _validate_json_artifact(
        manifest, MESH_MANIFEST_SCHEMA_PATH, "partial-contact mesh manifest"
    )
    write_json(output_dir / "mesh-manifest.json", manifest)
    return manifest


def _signed_six_volume(
    nodes: dict[int, tuple[float, float, float]], tetrahedron: MeshElement
) -> float:
    first, second, third, fourth = (nodes[tag] for tag in tetrahedron.node_tags)
    ab = [second[index] - first[index] for index in range(3)]
    ac = [third[index] - first[index] for index in range(3)]
    ad = [fourth[index] - first[index] for index in range(3)]
    return (
        ab[0] * (ac[1] * ad[2] - ac[2] * ad[1])
        - ab[1] * (ac[0] * ad[2] - ac[2] * ad[0])
        + ab[2] * (ac[0] * ad[1] - ac[1] * ad[0])
    )


def _triangle_area(
    nodes: dict[int, tuple[float, float, float]], triangle: MeshElement
) -> float:
    first, second, third = (nodes[tag] for tag in triangle.node_tags)
    ab = [second[index] - first[index] for index in range(3)]
    ac = [third[index] - first[index] for index in range(3)]
    cross = (
        ab[1] * ac[2] - ab[2] * ac[1],
        ab[2] * ac[0] - ab[0] * ac[2],
        ab[0] * ac[1] - ab[1] * ac[0],
    )
    return 0.5 * math.sqrt(sum(value * value for value in cross))


def _cluster_count(values: list[float], tolerance: float) -> int:
    clusters: list[float] = []
    for value in sorted(values):
        if not clusters or value - clusters[-1] > tolerance:
            clusters.append(value)
    return len(clusters)


def _facet_owners(mesh: ParsedMsh22) -> Counter[tuple[int, int, int]]:
    owners: Counter[tuple[int, int, int]] = Counter()
    for element in mesh.elements:
        if element.element_type != 4:
            continue
        for face in itertools.combinations(element.node_tags, 3):
            owners[tuple(sorted(face))] += 1
    return owners


def _volume_topology_sha256(mesh: ParsedMsh22) -> str:
    tetrahedra = []
    for element in mesh.elements:
        if element.element_type != 4:
            continue
        tetrahedra.append(sorted(mesh.nodes[tag] for tag in element.node_tags))
    tetrahedra.sort(key=repr)
    return sha256_json({"tetrahedra_coordinates_m": tetrahedra})


def audit_mesh(
    path: Path,
    study: dict[str, Any],
    policy: dict[str, Any],
    *,
    boundary_mode: str,
) -> dict[str, Any]:
    if boundary_mode not in {"partial-contact", "full-face-control"}:
        raise PartialContact3DContractError(
            f"unsupported boundary mode {boundary_mode!r}"
        )
    try:
        mesh = parse_msh22(path)
    except Mesh3DContractError as error:
        raise PartialContact3DContractError(str(error)) from error
    expected_names = {"Bulk", "Anode", "Cathode", "Junction", "Sidewalls"}
    if boundary_mode == "partial-contact":
        expected_names.update({"AnodeTerminalInsulator", "CathodeTerminalInsulator"})
    actual_groups = {group.name: group for group in mesh.physical_groups}
    if set(actual_groups) != expected_names:
        raise PartialContact3DContractError(
            "physical-group identity mismatch; "
            f"observed={sorted(actual_groups)}, expected={sorted(expected_names)}"
        )
    if len(actual_groups) != len(mesh.physical_groups):
        raise PartialContact3DContractError("duplicate physical-group names")
    definitions = study["topology"]["physical_groups"]
    for name, group in actual_groups.items():
        expected = definitions[name]
        if (group.dimension, group.tag) != (expected["dimension"], expected["tag"]):
            raise PartialContact3DContractError(
                f"physical-group dimension/tag mismatch for {name}"
            )

    tetrahedra = [element for element in mesh.elements if element.element_type == 4]
    group_names = {
        (group.dimension, group.tag): group.name for group in mesh.physical_groups
    }
    grouped: dict[str, list[MeshElement]] = defaultdict(list)
    for element in mesh.elements:
        dimension = 2 if element.element_type == 2 else 3
        try:
            grouped[group_names[dimension, element.physical_tag]].append(element)
        except KeyError as error:
            raise PartialContact3DContractError(
                "mesh element references an undeclared physical group"
            ) from error

    expected_counts = _expected_counts(policy)
    exact = {
        "node_count": len(mesh.nodes),
        "tetrahedron_count": len(tetrahedra),
        "anode_triangle_count": len(grouped["Anode"]),
        "cathode_triangle_count": len(grouped["Cathode"]),
        "junction_triangle_count": len(grouped["Junction"]),
        "sidewall_triangle_count": len(grouped["Sidewalls"]),
    }
    if boundary_mode == "partial-contact":
        exact.update(
            {
                "anode_insulator_triangle_count": len(
                    grouped["AnodeTerminalInsulator"]
                ),
                "cathode_insulator_triangle_count": len(
                    grouped["CathodeTerminalInsulator"]
                ),
            }
        )
        key_map = {
            "node_count": "expected_node_count",
            "tetrahedron_count": "expected_tetrahedron_count",
            "anode_triangle_count": "expected_anode_triangle_count",
            "cathode_triangle_count": "expected_cathode_triangle_count",
            "anode_insulator_triangle_count": "expected_anode_insulator_triangle_count",
            "cathode_insulator_triangle_count": (
                "expected_cathode_insulator_triangle_count"
            ),
            "junction_triangle_count": "expected_junction_triangle_count",
            "sidewall_triangle_count": "expected_sidewall_triangle_count",
        }
    else:
        terminal_total = (
            expected_counts["expected_anode_triangle_count"]
            + expected_counts["expected_anode_insulator_triangle_count"]
        )
        key_map = {
            "node_count": "expected_node_count",
            "tetrahedron_count": "expected_tetrahedron_count",
            "junction_triangle_count": "expected_junction_triangle_count",
            "sidewall_triangle_count": "expected_sidewall_triangle_count",
        }
        if exact["anode_triangle_count"] != terminal_total:
            raise PartialContact3DContractError(
                "full-face control anode does not cover the complete terminal"
            )
        if exact["cathode_triangle_count"] != terminal_total:
            raise PartialContact3DContractError(
                "full-face control cathode does not cover the complete terminal"
            )
    for observed_key, policy_key in key_map.items():
        expected = expected_counts[policy_key]
        if exact[observed_key] != expected:
            raise PartialContact3DContractError(
                f"{observed_key} mismatch: observed {exact[observed_key]}, "
                f"expected {expected}"
            )

    tolerance = study["acceptance"]["coordinate_identity_tolerance_m"]
    coordinates = list(mesh.nodes.values())
    unique_counts = {
        "x": _cluster_count([value[0] for value in coordinates], tolerance),
        "y": _cluster_count([value[1] for value in coordinates], tolerance),
        "z": _cluster_count([value[2] for value in coordinates], tolerance),
    }
    for axis in "xyz":
        expected = expected_counts[f"expected_unique_{axis}_count"]
        if unique_counts[axis] != expected:
            raise PartialContact3DContractError(
                f"unique {axis} count mismatch: observed {unique_counts[axis]}, "
                f"expected {expected}"
            )
    geometry = study["geometry"]
    bounds = {
        "x": (0.0, geometry["length_m"]),
        "y": (0.0, geometry["width_m"]),
        "z": (0.0, geometry["depth_m"]),
    }
    for axis_index, axis in enumerate("xyz"):
        observed = (
            min(value[axis_index] for value in coordinates),
            max(value[axis_index] for value in coordinates),
        )
        if any(
            not math.isclose(value, expected, abs_tol=tolerance)
            for value, expected in zip(observed, bounds[axis], strict=True)
        ):
            raise PartialContact3DContractError(
                f"mesh {axis} bounds mismatch: {observed} vs {bounds[axis]}"
            )

    volumes = [_signed_six_volume(mesh.nodes, element) for element in tetrahedra]
    minimum_volume = min(volumes, default=math.nan)
    if (
        not volumes
        or minimum_volume <= study["acceptance"]["minimum_signed_six_volume_m3"]
    ):
        raise PartialContact3DContractError(
            "tetrahedron orientation/Jacobian must be positive; "
            f"minimum signed six-volume={minimum_volume}"
        )

    owners = _facet_owners(mesh)
    if max(owners.values(), default=0) > 2:
        raise PartialContact3DContractError("non-manifold tetrahedron facet detected")
    triangle_keys: dict[str, set[tuple[int, int, int]]] = {}
    for name, members in grouped.items():
        if not members or members[0].element_type != 2:
            continue
        keys = {tuple(sorted(element.node_tags)) for element in members}
        if len(keys) != len(members):
            raise PartialContact3DContractError(
                f"duplicate triangle in physical group {name}"
            )
        triangle_keys[name] = keys
    outer_names = {"Anode", "Cathode", "Sidewalls"}
    if boundary_mode == "partial-contact":
        outer_names.update({"AnodeTerminalInsulator", "CathodeTerminalInsulator"})
    outer_keys = set().union(*(triangle_keys[name] for name in outer_names))
    if sum(len(triangle_keys[name]) for name in outer_names) != len(outer_keys):
        raise PartialContact3DContractError(
            "exterior physical groups overlap; boundary ownership is not unique"
        )
    if any(owners[key] != 1 for key in outer_keys):
        raise PartialContact3DContractError(
            "an exterior physical triangle does not have exactly one tetrahedron owner"
        )
    expected_outer = {key for key, count in owners.items() if count == 1}
    if outer_keys != expected_outer:
        raise PartialContact3DContractError(
            "named exterior groups do not cover the tetrahedral boundary exactly once"
        )
    if any(owners[key] != 2 for key in triangle_keys["Junction"]):
        raise PartialContact3DContractError(
            "junction triangles must each have two tetrahedron owners"
        )

    areas = {
        name: sum(_triangle_area(mesh.nodes, triangle) for triangle in members)
        for name, members in grouped.items()
        if members and members[0].element_type == 2
    }
    if boundary_mode == "partial-contact":
        for name in ("Anode", "Cathode"):
            if not math.isclose(
                areas[name], geometry["contact_area_m2"], rel_tol=1e-12
            ):
                raise PartialContact3DContractError(
                    f"{name} area {areas[name]} does not match the contact footprint"
                )
        insulating_area = (
            geometry["terminal_face_area_m2"] - geometry["contact_area_m2"]
        )
        for name in ("AnodeTerminalInsulator", "CathodeTerminalInsulator"):
            if not math.isclose(areas[name], insulating_area, rel_tol=1e-12):
                raise PartialContact3DContractError(
                    f"{name} does not cover the terminal remainder"
                )
    else:
        for name in ("Anode", "Cathode"):
            if not math.isclose(
                areas[name], geometry["terminal_face_area_m2"], rel_tol=1e-12
            ):
                raise PartialContact3DContractError(
                    f"{name} does not cover the full terminal face"
                )

    return {
        "schema_version": "partial-contact-3d-topology-audit/v0",
        "status": "topology-probe-passed",
        "boundary_mode": boundary_mode,
        "policy_id": policy["id"],
        "solve_admissible": False if policy["id"] == "topology-probe" else None,
        "metrics": {
            **exact,
            "unique_x_count": unique_counts["x"],
            "unique_y_count": unique_counts["y"],
            "unique_z_count": unique_counts["z"],
            "minimum_signed_six_volume_m3": minimum_volume,
            "physical_group_areas_m2": areas,
        },
        "volume_topology_sha256": _volume_topology_sha256(mesh),
        "pde_models_created": False,
        "pde_solve_performed": False,
    }


def probe_devsim_import(
    path: Path,
    study: dict[str, Any],
    policy: dict[str, Any],
    *,
    boundary_mode: str,
) -> dict[str, Any]:
    """Import region and contacts only; never create equations or call solve."""

    audit_mesh(path, study, policy, boundary_mode=boundary_mode)
    import devsim

    captured = io.StringIO()
    suffix = boundary_mode.replace("-", "_")
    mesh_name = f"partial_contact_3d_import_probe_mesh_{suffix}"
    device_name = f"partial_contact_3d_import_probe_{suffix}"
    created_mesh = False
    created_device = False
    with contextlib.redirect_stdout(captured), contextlib.redirect_stderr(captured):
        required = study["devsim_import"]["required_version"]
        actual = devsim.get_parameter(name="info")["version"]
        if actual != required:
            raise PartialContact3DContractError(
                f"DEVSIM {required} required; found {actual}"
            )
        try:
            devsim.create_gmsh_mesh(mesh=mesh_name, file=str(path))
            created_mesh = True
            probe = study["devsim_import"]
            region = probe["region_name"]
            devsim.add_gmsh_region(
                mesh=mesh_name,
                gmsh_name=probe["region_physical_group"],
                region=region,
                material="Silicon",
            )
            for gmsh_name, contact_name in probe["contact_physical_groups"].items():
                devsim.add_gmsh_contact(
                    mesh=mesh_name,
                    gmsh_name=gmsh_name,
                    name=contact_name,
                    region=region,
                    material="metal",
                )
            devsim.finalize_mesh(mesh=mesh_name)
            devsim.create_device(mesh=mesh_name, device=device_name)
            created_device = True
            regions = sorted(devsim.get_region_list(device=device_name))
            contacts = sorted(devsim.get_contact_list(device=device_name))
            node_count = len(
                devsim.get_node_model_values(
                    device=device_name, region=region, name="x"
                )
            )
            expected_contacts = sorted(probe["contact_physical_groups"].values())
            if regions != [region] or contacts != expected_contacts:
                raise PartialContact3DContractError(
                    f"DEVSIM identity mismatch: regions={regions}, contacts={contacts}"
                )
            if node_count != policy["expected_node_count"]:
                raise PartialContact3DContractError(
                    f"DEVSIM node count {node_count} does not match the mesh contract"
                )
        finally:
            if created_device:
                devsim.delete_device(device=device_name)
            if created_mesh:
                devsim.delete_mesh(mesh=mesh_name)
    return {
        "status": "imported-no-pde",
        "devsim_version": required,
        "boundary_mode": boundary_mode,
        "regions": regions,
        "contacts": contacts,
        "node_count": node_count,
        "pde_models_created": False,
        "pde_solve_performed": False,
        "captured_log": captured.getvalue(),
    }


def _artifact_from_config(run_root: Path, relative: str) -> Path:
    path = (run_root / relative).resolve()
    if not path.is_relative_to(run_root.resolve()):
        raise PartialContact3DContractError("run config artifact path escapes run root")
    return path


def _compact_solve(info: dict[str, Any]) -> dict[str, Any]:
    from .devsim_adapter import _solver_summary

    summary = _solver_summary(info)
    return {
        name: summary[name]
        for name in (
            "converged",
            "iteration_count",
            "final_absolute_error",
            "final_relative_error",
            "number_of_equations",
        )
    }


def _devsim_node_values(devsim: Any, name: str) -> list[float]:
    return [
        float(value)
        for value in devsim.get_node_model_values(
            device=PARTIAL_DEVICE, region=PARTIAL_REGION, name=name
        )
    ]


def _devsim_element_values(devsim: Any, name: str) -> list[float]:
    return [
        float(value)
        for value in devsim.get_element_model_values(
            device=PARTIAL_DEVICE, region=PARTIAL_REGION, name=name
        )
    ]


def _coordinate_key(
    coordinate: tuple[float, float, float], tolerance: float
) -> tuple[int, int, int]:
    return tuple(int(round(value / tolerance)) for value in coordinate)


def _solver_source_mapping(
    devsim: Any, mesh: ParsedMsh22, study: dict[str, Any]
) -> tuple[list[int], list[list[int]], list[int]]:
    """Map DEVSIM node/element order to audited SI source order."""

    tolerance = study["acceptance"]["coordinate_identity_tolerance_m"]
    factor = study["unit_boundary"]["coordinate_m_to_cm_factor"]
    source_tags = sorted(mesh.nodes)
    source_index_by_tag = {tag: index for index, tag in enumerate(source_tags)}
    source_by_key = {
        _coordinate_key(mesh.nodes[tag], tolerance): source_index_by_tag[tag]
        for tag in source_tags
    }
    coordinates = list(
        zip(
            _devsim_node_values(devsim, "x"),
            _devsim_node_values(devsim, "y"),
            _devsim_node_values(devsim, "z"),
            strict=True,
        )
    )
    internal = [
        int(round(value)) for value in _devsim_node_values(devsim, "node_index")
    ]
    if set(internal) != set(range(len(source_tags))):
        raise PartialContact3DContractError(
            "DEVSIM node_index is not a contiguous source-mapping domain"
        )
    source_by_internal = [-1] * len(source_tags)
    for position, internal_index in enumerate(internal):
        coordinate = tuple(value / factor for value in coordinates[position])
        key = _coordinate_key(coordinate, tolerance)
        try:
            source_index = source_by_key[key]
        except KeyError as error:
            raise PartialContact3DContractError(
                "DEVSIM node coordinate has no exact audited SI source node"
            ) from error
        source_by_internal[internal_index] = source_index
    if len(set(source_by_internal)) != len(source_tags) or -1 in source_by_internal:
        raise PartialContact3DContractError(
            "DEVSIM/source node mapping is not bijective"
        )

    source_tetrahedra = [
        [source_index_by_tag[tag] for tag in element.node_tags]
        for element in mesh.elements
        if element.element_type == 4
    ]
    source_tetrahedron_by_key = {
        tuple(sorted(tetrahedron)): index
        for index, tetrahedron in enumerate(source_tetrahedra)
    }
    if len(source_tetrahedron_by_key) != len(source_tetrahedra):
        raise PartialContact3DContractError("source tetrahedron topology is duplicated")
    source_index_by_devsim_element = []
    for nodes in devsim.get_element_node_list(
        device=PARTIAL_DEVICE, region=PARTIAL_REGION
    ):
        key = tuple(sorted(source_by_internal[int(value)] for value in nodes))
        try:
            source_index_by_devsim_element.append(source_tetrahedron_by_key[key])
        except KeyError as error:
            raise PartialContact3DContractError(
                "DEVSIM tetrahedron differs from audited source topology"
            ) from error
    if set(source_index_by_devsim_element) != set(range(len(source_tetrahedra))):
        raise PartialContact3DContractError(
            "DEVSIM/source tetrahedron mapping is not bijective"
        )
    devsim_position_by_source = [-1] * len(source_tetrahedra)
    for position, source_index in enumerate(source_index_by_devsim_element):
        devsim_position_by_source[source_index] = position
    return source_by_internal, source_tetrahedra, devsim_position_by_source


def _source_order_node_field(
    devsim: Any, name: str, source_by_internal: list[int], factor: float
) -> list[float]:
    values = _devsim_node_values(devsim, name)
    internal = [
        int(round(value)) for value in _devsim_node_values(devsim, "node_index")
    ]
    result = [math.nan] * len(values)
    for position, internal_index in enumerate(internal):
        result[source_by_internal[internal_index]] = values[position] * factor
    if any(not math.isfinite(value) for value in result):
        raise PartialContact3DContractError(f"non-finite node field {name}")
    return result


def _determinant3(columns: list[list[float]]) -> float:
    a, b, c = columns
    return (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - b[0] * (a[1] * c[2] - a[2] * c[1])
        + c[0] * (a[1] * b[2] - a[2] * b[1])
    )


def _barycentric_weights(point: list[float], nodes: list[list[float]]) -> list[float]:
    origin = nodes[0]
    columns = [
        [nodes[column][axis] - origin[axis] for axis in range(3)]
        for column in (1, 2, 3)
    ]
    rhs = [point[axis] - origin[axis] for axis in range(3)]
    determinant = _determinant3(columns)
    if determinant == 0.0:
        raise PartialContact3DContractError("zero-volume tetrahedron in line sampler")
    coordinates = []
    for index in range(3):
        replaced = [list(column) for column in columns]
        replaced[index] = rhs
        coordinates.append(_determinant3(replaced) / determinant)
    return [1.0 - sum(coordinates), *coordinates]


def _tetrahedron_sampler(
    mesh: ParsedMsh22, tetrahedra: list[list[int]]
) -> tuple[list[list[float]], Any]:
    source_tags = sorted(mesh.nodes)
    nodes = [list(mesh.nodes[tag]) for tag in source_tags]
    axes = [sorted({node[axis] for node in nodes}) for axis in range(3)]
    rank = [
        {value: index for index, value in enumerate(axis_values)}
        for axis_values in axes
    ]
    by_cell: dict[tuple[int, int, int], list[int]] = defaultdict(list)
    for tetrahedron_index, tetrahedron in enumerate(tetrahedra):
        cell = tuple(
            min(rank[axis][nodes[node_index][axis]] for node_index in tetrahedron)
            for axis in range(3)
        )
        by_cell[cell].append(tetrahedron_index)

    def locate(point: list[float]) -> tuple[int, list[float]]:
        cell = []
        for axis, coordinate in enumerate(point):
            position = bisect.bisect_right(axes[axis], coordinate) - 1
            cell.append(max(0, min(position, len(axes[axis]) - 2)))
        candidates = sorted(by_cell.get(tuple(cell), []))
        accepted = []
        for tetrahedron_index in candidates:
            weights = _barycentric_weights(
                point, [nodes[index] for index in tetrahedra[tetrahedron_index]]
            )
            if min(weights) >= -1e-10 and max(weights) <= 1.0 + 1e-10:
                accepted.append((tetrahedron_index, weights))
        if not accepted:
            raise PartialContact3DContractError(
                f"profile point {point} has no containing tetrahedron"
            )
        return accepted[0]

    return nodes, locate


def _element_edge_vectors(
    devsim: Any, model: str, factor: float
) -> list[list[list[float]]]:
    components = [
        [value * factor for value in _devsim_element_values(devsim, f"{model}_{axis}")]
        for axis in "xyz"
    ]
    if any(len(component) % 6 for component in components):
        raise PartialContact3DContractError(
            f"DEVSIM {model} element-edge cardinality is not six per tetrahedron"
        )
    count = len(components[0]) // 6
    if any(len(component) != 6 * count for component in components):
        raise PartialContact3DContractError(
            f"DEVSIM {model} component cardinalities differ"
        )
    result = []
    for element in range(count):
        result.append(
            [
                [components[axis][6 * element + edge] for axis in range(3)]
                for edge in range(6)
            ]
        )
    if any(
        not math.isfinite(value)
        for element in result
        for vector in element
        for value in vector
    ):
        raise PartialContact3DContractError(f"non-finite DEVSIM {model} vector")
    return result


def _profile_samples(
    study: dict[str, Any],
    mesh: ParsedMsh22,
    tetrahedra: list[list[int]],
    devsim_position_by_source: list[int],
    node_fields: dict[str, list[float]],
    vector_fields: dict[str, list[list[list[float]]]],
) -> list[dict[str, Any]]:
    nodes, locate = _tetrahedron_sampler(mesh, tetrahedra)
    count = study["observable_definitions"]["common_line_sampling_point_count"]
    profiles = []
    vector_names = (
        "electric_field_element_edge_v_per_m",
        "electron_current_density_element_edge_a_per_m2",
        "hole_current_density_element_edge_a_per_m2",
        "total_current_density_element_edge_a_per_m2",
    )
    for line in study["observable_definitions"]["contact_edge_lines"]:
        samples = []
        low, high = line["interval_m"]
        for index in range(count):
            coordinate = low + (high - low) * index / (count - 1)
            point_by_axis = {**line["fixed_coordinates_m"], line["axis"]: coordinate}
            point = [point_by_axis[axis] for axis in "xyz"]
            tetrahedron_index, weights = locate(point)
            tetrahedron = tetrahedra[tetrahedron_index]
            devsim_position = devsim_position_by_source[tetrahedron_index]

            def interpolate(
                name: str,
                *,
                sample_weights: list[float] = weights,
                sample_tetrahedron: list[int] = tetrahedron,
            ) -> float:
                return sum(
                    weight * node_fields[name][node_index]
                    for weight, node_index in zip(
                        sample_weights, sample_tetrahedron, strict=True
                    )
                )

            sample = {
                "coordinate_m": point,
                "containing_tetrahedron_index": tetrahedron_index,
                "barycentric_weights": weights,
                "potential_v": interpolate("Potential"),
                "electron_density_per_m3": interpolate("Electrons"),
                "hole_density_per_m3": interpolate("Holes"),
            }
            for name in vector_names:
                sample[name] = vector_fields[name][devsim_position]
            samples.append(sample)
        profiles.append(
            {
                "id": line["id"],
                "axis": line["axis"],
                "association_contract": (
                    "node-linear scalars; containing-tetrahedron DEVSIM element-"
                    "edge vectors retained as six local-edge samples"
                ),
                "samples": samples,
            }
        )
    return profiles


def _terminal_observables(
    devsim: Any, study: dict[str, Any], boundary_mode: str
) -> dict[str, Any]:
    area = (
        study["geometry"]["contact_area_m2"]
        if boundary_mode == "partial-contact"
        else study["geometry"]["terminal_face_area_m2"]
    )
    result = {}
    for contact, normal in (
        ("anode", [-1.0, 0.0, 0.0]),
        ("cathode", [1.0, 0.0, 0.0]),
    ):
        electron = float(
            devsim.get_contact_current(
                device=PARTIAL_DEVICE,
                contact=contact,
                equation="ElectronContinuityEquation",
            )
        )
        hole = float(
            devsim.get_contact_current(
                device=PARTIAL_DEVICE,
                contact=contact,
                equation="HoleContinuityEquation",
            )
        )
        total = electron + hole
        result[contact] = {
            "outward_normal": normal,
            "electron_current_a": electron,
            "hole_current_a": hole,
            "total_current_a": total,
            "contact_area_m2": area,
            "mean_total_current_density_a_per_m2": total / area,
            "owner": (
                "DEVSIM get_contact_current electron plus hole continuity equations"
            ),
        }
    return result


def solve_run_config(
    study_path: Path, config_path: Path, output_path: Path
) -> dict[str, Any]:
    """Execute one exact DEVSIM worker config; the parent supplies process bounds."""

    study, study_hash = load_study(study_path)
    config = load_json(config_path)
    _validate_json_artifact(config, RUN_CONFIG_SCHEMA_PATH, "DEVSIM run config")
    run_root = config_path.resolve().parent.parent
    manifest_path = run_root / "mesh-manifest.json"
    manifest = load_json(manifest_path)
    _validate_json_artifact(
        manifest, MESH_MANIFEST_SCHEMA_PATH, "partial-contact mesh manifest"
    )
    _validate_run_config_semantics(config, study, study_hash, manifest)
    _admit_full_face_source(study, root=ROOT, run_validator=False)

    artifacts = {
        name: _artifact_from_config(run_root, config["mesh"][f"{name}_path"])
        for name in ("si", "native", "audit")
    }
    for name, path in artifacts.items():
        if not path.is_file() or _sha256_file(path) != config["mesh"][f"{name}_sha256"]:
            raise PartialContact3DContractError(
                f"run config {config['id']} {name} mesh artifact changed"
            )
    policy = _mesh_policy(study, config["mesh_level"])
    persisted_audit = load_json(artifacts["audit"])
    recomputed_audit = audit_mesh(
        artifacts["si"], study, policy, boundary_mode=config["boundary_mode"]
    )
    if sha256_json(persisted_audit) != sha256_json(recomputed_audit):
        raise PartialContact3DContractError(
            "persisted production mesh audit differs from recomputation"
        )
    if (
        recomputed_audit["volume_topology_sha256"]
        != config["mesh"]["volume_topology_sha256"]
    ):
        raise PartialContact3DContractError("run config topology hash changed")

    import devsim
    from devsim.python_packages import model_create, simple_physics

    from .devsim_adapter import (
        _create_equations,
        _enable_drift_diffusion,
        _set_material_and_doping,
        _solve,
    )

    mesh = parse_msh22(artifacts["si"])
    base = load_json(_safe_repo_path(ROOT, study["inputs"]["base_benchmark"]["path"]))
    try:
        for parameter in ("extended_solver", "extended_model", "extended_equation"):
            devsim.set_parameter(name=parameter, value=True)
        solver_info = devsim.get_parameter(name="info")
        if solver_info["version"] != study["solver"][
            "required_version"
        ] or not solver_info.get("extended_precision", False):
            raise PartialContact3DContractError(
                "DEVSIM version or extended-precision capability changed"
            )
        devsim.create_gmsh_mesh(mesh=PARTIAL_MESH, file=str(artifacts["native"]))
        devsim.add_gmsh_region(
            mesh=PARTIAL_MESH,
            gmsh_name="Bulk",
            region=PARTIAL_REGION,
            material="Si",
        )
        for gmsh_name, contact in (("Anode", "anode"), ("Cathode", "cathode")):
            devsim.add_gmsh_contact(
                mesh=PARTIAL_MESH,
                gmsh_name=gmsh_name,
                region=PARTIAL_REGION,
                name=contact,
                material="metal",
            )
        devsim.finalize_mesh(mesh=PARTIAL_MESH)
        devsim.create_device(mesh=PARTIAL_MESH, device=PARTIAL_DEVICE)
        source_by_internal, tetrahedra, devsim_position_by_source = (
            _solver_source_mapping(devsim, mesh, study)
        )
        _set_material_and_doping(
            devsim, model_create, simple_physics, base, PARTIAL_DEVICE, PARTIAL_REGION
        )
        _create_equations(
            devsim, model_create, simple_physics, base, PARTIAL_DEVICE, PARTIAL_REGION
        )
        potential_info = _solve(devsim, study["solver"]["potential_solve"])
        _enable_drift_diffusion(
            devsim, model_create, simple_physics, PARTIAL_DEVICE, PARTIAL_REGION
        )
        model_create.CreateEdgeModel(
            PARTIAL_DEVICE,
            PARTIAL_REGION,
            "TotalCurrent",
            "ElectronCurrent+HoleCurrent",
        )
        for model in (
            "ElectricField",
            "ElectronCurrent",
            "HoleCurrent",
            "TotalCurrent",
        ):
            devsim.element_from_edge_model(
                device=PARTIAL_DEVICE, region=PARTIAL_REGION, edge_model=model
            )

        accepted_ids = study["state_policy"]["accepted_state_ids"]
        biases = [value / 10.0 for value in range(-5, 6)]
        state_by_bias = dict(zip(biases, accepted_ids, strict=True))
        selected = set(config["state_ids"])
        path = (
            [0.0, 0.1]
            if config["phase"] == "screen"
            else study["state_policy"]["continuation_path_v"]
        )
        selected_biases = {
            bias for bias, state_id in state_by_bias.items() if state_id in selected
        }
        last_occurrence = {
            bias: max(index for index, value in enumerate(path) if value == bias)
            for bias in selected_biases
        }
        settings = study["solver"][
            "tight_drift_diffusion_solve"
            if config["solver_tolerance"] == "tight"
            else "drift_diffusion_solve"
        ]
        states: dict[str, dict[str, Any]] = {}
        density_factor = study["unit_boundary"]["node_density_per_cm3_to_per_m3_factor"]
        electric_factor = study["unit_boundary"][
            "electric_field_v_per_cm_to_v_per_m_factor"
        ]
        current_factor = study["unit_boundary"][
            "current_density_a_per_cm2_to_a_per_m2_factor"
        ]
        for path_index, bias in enumerate(path):
            devsim.set_parameter(device=PARTIAL_DEVICE, name="anode_bias", value=bias)
            devsim.set_parameter(device=PARTIAL_DEVICE, name="cathode_bias", value=0.0)
            solve_info = _solve(devsim, settings)
            if bias not in selected_biases or path_index != last_occurrence[bias]:
                continue
            state_id = state_by_bias[bias]
            node_fields = {
                "Potential": _source_order_node_field(
                    devsim, "Potential", source_by_internal, 1.0
                ),
                "Electrons": _source_order_node_field(
                    devsim, "Electrons", source_by_internal, density_factor
                ),
                "Holes": _source_order_node_field(
                    devsim, "Holes", source_by_internal, density_factor
                ),
            }
            vector_fields = {
                "electric_field_element_edge_v_per_m": _element_edge_vectors(
                    devsim, "ElectricField", electric_factor
                ),
                "electron_current_density_element_edge_a_per_m2": (
                    _element_edge_vectors(devsim, "ElectronCurrent", current_factor)
                ),
                "hole_current_density_element_edge_a_per_m2": (
                    _element_edge_vectors(devsim, "HoleCurrent", current_factor)
                ),
                "total_current_density_element_edge_a_per_m2": (
                    _element_edge_vectors(devsim, "TotalCurrent", current_factor)
                ),
            }
            terminals = _terminal_observables(devsim, study, config["boundary_mode"])
            anode = terminals["anode"]["total_current_a"]
            cathode = terminals["cathode"]["total_current_a"]
            states[state_id] = {
                "id": state_id,
                "bias_v": bias,
                "solver": _compact_solve(solve_info),
                "minimum_carrier_density_per_m3": min(
                    min(node_fields["Electrons"]), min(node_fields["Holes"])
                ),
                "terminals": terminals,
                "terminal_balance_relative": abs(anode + cathode)
                / max(abs(anode), abs(cathode), 1e-30),
                "profiles": _profile_samples(
                    study,
                    mesh,
                    tetrahedra,
                    devsim_position_by_source,
                    node_fields,
                    vector_fields,
                ),
            }
        if [state for state in config["state_ids"] if state not in states]:
            raise PartialContact3DContractError(
                "DEVSIM worker did not produce every exact configured state"
            )
        result = {
            "$schema": "../../../schemas/partial-contact-3d-raw-result.schema.json",
            "schema_version": "partial-contact-3d-raw-result/v0",
            "study_id": study["id"],
            "study_sha256": study_hash,
            "config_id": config["id"],
            "config_sha256": _sha256_file(config_path),
            "boundary_mode": config["boundary_mode"],
            "mesh_level": config["mesh_level"],
            "precision": config["precision"],
            "solver_tolerance": config["solver_tolerance"],
            "solver": {
                "name": "DEVSIM",
                "version": solver_info["version"],
                "extended_precision_capability": solver_info["extended_precision"],
            },
            "mesh": {
                "node_count": len(mesh.nodes),
                "tetrahedron_count": len(tetrahedra),
                "si_sha256": config["mesh"]["si_sha256"],
                "native_sha256": config["mesh"]["native_sha256"],
                "volume_topology_sha256": config["mesh"]["volume_topology_sha256"],
            },
            "potential_solve": _compact_solve(potential_info),
            "states": [states[state_id] for state_id in config["state_ids"]],
        }
        _validate_raw_result(
            result,
            config,
            study,
            expected_config_sha256=_sha256_file(config_path),
        )
        write_json(output_path, result)
        return result
    finally:
        if PARTIAL_DEVICE in devsim.get_device_list():
            devsim.delete_device(device=PARTIAL_DEVICE)
        if PARTIAL_MESH in devsim.get_mesh_list():
            devsim.delete_mesh(mesh=PARTIAL_MESH)


def _walk_numbers(value: Any) -> Any:
    if isinstance(value, dict):
        for child in value.values():
            yield from _walk_numbers(child)
    elif isinstance(value, list):
        for child in value:
            yield from _walk_numbers(child)
    elif isinstance(value, float):
        yield value


def _maximum_current_identity_error(result: dict[str, Any]) -> float:
    maximum = 0.0
    for state in result["states"]:
        for profile in state["profiles"]:
            for sample in profile["samples"]:
                electron = sample["electron_current_density_element_edge_a_per_m2"]
                hole = sample["hole_current_density_element_edge_a_per_m2"]
                total = sample["total_current_density_element_edge_a_per_m2"]
                for jn, jp, observed in zip(electron, hole, total, strict=True):
                    for electron_value, hole_value, total_value in zip(
                        jn, jp, observed, strict=True
                    ):
                        expected = electron_value + hole_value
                        maximum = max(
                            maximum,
                            abs(total_value - expected)
                            / max(
                                abs(total_value),
                                abs(expected),
                                abs(electron_value),
                                abs(hole_value),
                                1e-30,
                            ),
                        )
    return maximum


def _validate_raw_result(
    result: dict[str, Any],
    config: dict[str, Any],
    study: dict[str, Any],
    *,
    expected_config_sha256: str | None = None,
) -> None:
    _validate_json_artifact(
        result, RAW_RESULT_SCHEMA_PATH, "partial-contact raw result"
    )
    if any(not math.isfinite(value) for value in _walk_numbers(result)):
        raise PartialContact3DContractError(
            "raw DEVSIM result contains a non-finite value"
        )
    expected_identity = {
        "study_id": study["id"],
        "study_sha256": config["study"]["sha256"],
        "config_id": config["id"],
        "config_sha256": result["config_sha256"],
        "boundary_mode": config["boundary_mode"],
        "mesh_level": config["mesh_level"],
        "precision": config["precision"],
        "solver_tolerance": config["solver_tolerance"],
    }
    for name, expected in expected_identity.items():
        if result.get(name) != expected:
            raise PartialContact3DContractError(
                f"raw DEVSIM result changed configured identity {name}"
            )
    if (
        expected_config_sha256 is not None
        and result["config_sha256"] != expected_config_sha256
    ):
        raise PartialContact3DContractError(
            "raw DEVSIM result changed its exact config hash"
        )
    if [state["id"] for state in result["states"]] != config["state_ids"]:
        raise PartialContact3DContractError("raw DEVSIM state order changed")
    policy = _mesh_policy(study, config["mesh_level"])
    if (
        result["mesh"]["node_count"] != policy["expected_node_count"]
        or result["mesh"]["tetrahedron_count"] != policy["expected_tetrahedron_count"]
        or result["mesh"]["si_sha256"] != config["mesh"]["si_sha256"]
        or result["mesh"]["native_sha256"] != config["mesh"]["native_sha256"]
        or result["mesh"]["volume_topology_sha256"]
        != config["mesh"]["volume_topology_sha256"]
    ):
        raise PartialContact3DContractError("raw DEVSIM mesh identity changed")
    expected_profiles = study["observable_definitions"]["contact_edge_lines"]
    bias_by_id = {
        state_id: value / 10.0
        for state_id, value in zip(
            study["state_policy"]["accepted_state_ids"], range(-5, 6), strict=True
        )
    }
    expected_contact_area = (
        study["geometry"]["contact_area_m2"]
        if config["boundary_mode"] == "partial-contact"
        else study["geometry"]["terminal_face_area_m2"]
    )
    for state in result["states"]:
        if state["bias_v"] != bias_by_id[state["id"]]:
            raise PartialContact3DContractError("raw DEVSIM state bias changed")
        if state["minimum_carrier_density_per_m3"] <= 0.0:
            raise PartialContact3DContractError(
                "raw DEVSIM carrier density is non-positive"
            )
        if [profile["id"] for profile in state["profiles"]] != [
            line["id"] for line in expected_profiles
        ]:
            raise PartialContact3DContractError("raw DEVSIM profile identity changed")
        for profile, definition in zip(
            state["profiles"], expected_profiles, strict=True
        ):
            if profile["axis"] != definition["axis"]:
                raise PartialContact3DContractError("raw DEVSIM profile axis changed")
            for index, sample in enumerate(profile["samples"]):
                expected_coordinate = definition["interval_m"][0] + (
                    definition["interval_m"][1] - definition["interval_m"][0]
                ) * index / (len(profile["samples"]) - 1)
                expected_point = {
                    **definition["fixed_coordinates_m"],
                    definition["axis"]: expected_coordinate,
                }
                for axis, observed in zip("xyz", sample["coordinate_m"], strict=True):
                    if not math.isclose(
                        observed,
                        expected_point[axis],
                        rel_tol=0.0,
                        abs_tol=1e-18,
                    ):
                        raise PartialContact3DContractError(
                            "raw DEVSIM profile sampling grid changed"
                        )
                if not math.isclose(
                    sum(sample["barycentric_weights"]),
                    1.0,
                    rel_tol=0.0,
                    abs_tol=1e-10,
                ):
                    raise PartialContact3DContractError(
                        "raw DEVSIM barycentric weights do not sum to one"
                    )
                if (
                    min(sample["barycentric_weights"]) < -1e-10
                    or max(sample["barycentric_weights"]) > 1.0 + 1e-10
                    or sample["containing_tetrahedron_index"]
                    >= result["mesh"]["tetrahedron_count"]
                ):
                    raise PartialContact3DContractError(
                        "raw DEVSIM containing-tetrahedron evidence is invalid"
                    )
        for contact, terminal in state["terminals"].items():
            expected_normal = (
                [-1.0, 0.0, 0.0] if contact == "anode" else [1.0, 0.0, 0.0]
            )
            if (
                terminal["outward_normal"] != expected_normal
                or terminal["contact_area_m2"] != expected_contact_area
            ):
                raise PartialContact3DContractError(
                    "terminal normal or contact area changed"
                )
            if not math.isclose(
                terminal["total_current_a"],
                terminal["electron_current_a"] + terminal["hole_current_a"],
                rel_tol=1e-13,
                abs_tol=1e-30,
            ):
                raise PartialContact3DContractError(
                    "terminal total current is not electron plus hole current"
                )
            if not math.isclose(
                terminal["mean_total_current_density_a_per_m2"],
                terminal["total_current_a"] / terminal["contact_area_m2"],
                rel_tol=1e-13,
                abs_tol=1e-30,
            ):
                raise PartialContact3DContractError(
                    "terminal mean current density changed its area conversion"
                )


def _gate(
    gate_id: str,
    observed: float,
    threshold: float,
    comparison: str,
    unit: str,
) -> dict[str, Any]:
    if comparison == "<=":
        passed = math.isfinite(observed) and observed <= threshold
    elif comparison == ">=":
        passed = math.isfinite(observed) and observed >= threshold
    elif comparison == "==":
        passed = math.isfinite(observed) and observed == threshold
    else:
        raise PartialContact3DContractError(f"unknown gate comparison {comparison}")
    return {
        "id": gate_id,
        "passed": passed,
        "observed": observed,
        "threshold": threshold,
        "comparison": comparison,
        "unit": unit,
    }


def _local_result_gates(
    result: dict[str, Any], study: dict[str, Any]
) -> list[dict[str, Any]]:
    acceptance = study["acceptance"]
    gates = [
        _gate(
            f"{result['config_id']}:potential-solver-relative-error",
            result["potential_solve"]["final_relative_error"],
            acceptance["solver_final_relative_error_max"],
            "<=",
            "relative",
        ),
        _gate(
            f"{result['config_id']}:total-current-component-identity",
            _maximum_current_identity_error(result),
            acceptance["total_current_component_identity_relative_max"],
            "<=",
            "relative",
        ),
    ]
    for state in result["states"]:
        equilibrium = state["id"] == "equilibrium"
        terminal_observed = (
            max(
                abs(terminal["mean_total_current_density_a_per_m2"])
                for terminal in state["terminals"].values()
            )
            if equilibrium
            else state["terminal_balance_relative"]
        )
        gates.extend(
            [
                _gate(
                    f"{result['config_id']}:{state['id']}:solver-relative-error",
                    state["solver"]["final_relative_error"],
                    acceptance["solver_final_relative_error_max"],
                    "<=",
                    "relative",
                ),
                _gate(
                    f"{result['config_id']}:{state['id']}:positive-carriers",
                    state["minimum_carrier_density_per_m3"],
                    acceptance["positive_carrier_minimum_per_m3"],
                    ">=",
                    "m^-3",
                ),
                _gate(
                    f"{result['config_id']}:{state['id']}:terminal-conservation",
                    terminal_observed,
                    acceptance[
                        "equilibrium_mean_contact_current_density_abs_a_per_m2"
                        if equilibrium
                        else "nonzero_terminal_balance_relative_max"
                    ],
                    "<=",
                    "A/m^2" if equilibrium else "relative",
                ),
            ]
        )
    return gates


def _relative_change(first: list[float], second: list[float], floor: float) -> float:
    if len(first) != len(second):
        raise PartialContact3DContractError("observable grids differ between runs")
    difference = math.sqrt(
        sum((left - right) ** 2 for left, right in zip(first, second, strict=True))
    )
    first_norm = math.sqrt(sum(value * value for value in first))
    second_norm = math.sqrt(sum(value * value for value in second))
    return difference / max(first_norm, second_norm, floor)


def _state_map(result: dict[str, Any]) -> dict[str, dict[str, Any]]:
    return {state["id"]: state for state in result["states"]}


def _profile_change_metrics(
    first: dict[str, Any], second: dict[str, Any], study: dict[str, Any]
) -> dict[str, float]:
    floors = study["observable_definitions"]["refinement_denominator_floors"]
    first_profiles = {profile["id"]: profile for profile in first["profiles"]}
    second_profiles = {profile["id"]: profile for profile in second["profiles"]}
    if set(first_profiles) != set(second_profiles):
        raise PartialContact3DContractError("profile identities differ between runs")
    maximum_potential = 0.0
    maximum_carrier = 0.0
    maximum_vector = 0.0
    for profile_id in sorted(first_profiles):
        left = first_profiles[profile_id]["samples"]
        right = second_profiles[profile_id]["samples"]
        maximum_potential = max(
            maximum_potential,
            _relative_change(
                [sample["potential_v"] for sample in left],
                [sample["potential_v"] for sample in right],
                floors["potential_v"],
            ),
        )
        for name in ("electron_density_per_m3", "hole_density_per_m3"):
            maximum_carrier = max(
                maximum_carrier,
                _relative_change(
                    [math.log10(sample[name]) for sample in left],
                    [math.log10(sample[name]) for sample in right],
                    floors["carrier_log10_decades"],
                ),
            )
        for name in (
            "electric_field_element_edge_v_per_m",
            "electron_current_density_element_edge_a_per_m2",
            "hole_current_density_element_edge_a_per_m2",
            "total_current_density_element_edge_a_per_m2",
        ):
            left_values = [
                value for sample in left for vector in sample[name] for value in vector
            ]
            right_values = [
                value for sample in right for vector in sample[name] for value in vector
            ]
            floor = (
                floors["current_density_a_per_m2"]
                if "current" in name
                else floors["electric_field_v_per_m"]
            )
            maximum_vector = max(
                maximum_vector,
                _relative_change(left_values, right_values, floor),
            )
    left_current = first["terminals"]["anode"]["total_current_a"]
    right_current = second["terminals"]["anode"]["total_current_a"]
    terminal = abs(left_current - right_current) / max(
        abs(left_current), abs(right_current), floors["terminal_current_a"]
    )
    return {
        "potential_relative_change": maximum_potential,
        "carrier_log10_relative_change": maximum_carrier,
        "element_edge_vector_relative_change": maximum_vector,
        "terminal_current_relative_change": terminal,
        "maximum_contact_edge_observable_relative_change": max(
            maximum_potential, maximum_carrier, maximum_vector
        ),
    }


def _linear_value(xs: list[float], values: list[float], position: float) -> float:
    if position < xs[0] or position > xs[-1]:
        raise PartialContact3DContractError("source profile interpolation is outside")
    index = bisect.bisect_right(xs, position) - 1
    if index == len(xs) - 1 or xs[index] == position:
        return values[index]
    fraction = (position - xs[index]) / (xs[index + 1] - xs[index])
    return values[index] + fraction * (values[index + 1] - values[index])


def _control_to_source_metrics(
    control_state: dict[str, Any], source_state: dict[str, Any]
) -> dict[str, float]:
    line = source_state["node_line"]
    potential = 0.0
    carrier = 0.0
    for profile in control_state["profiles"]:
        x = profile["samples"][0]["coordinate_m"][0]
        reference_potential = _linear_value(line["x_m"], line["potential_v"], x)
        reference_electron = _linear_value(line["x_m"], line["electron_per_m3"], x)
        reference_hole = _linear_value(line["x_m"], line["hole_per_m3"], x)
        for sample in profile["samples"]:
            potential = max(potential, abs(sample["potential_v"] - reference_potential))
            carrier = max(
                carrier,
                abs(
                    math.log10(sample["electron_density_per_m3"])
                    - math.log10(reference_electron)
                ),
                abs(
                    math.log10(sample["hole_density_per_m3"])
                    - math.log10(reference_hole)
                ),
            )
    observed_current = control_state["terminals"]["anode"][
        "mean_total_current_density_a_per_m2"
    ]
    reference_current = source_state["current_a_per_m2"]
    current = abs(observed_current - reference_current) / max(
        abs(observed_current), abs(reference_current), 1e-30
    )
    return {
        "potential_max_abs_error_v": potential,
        "carrier_max_abs_log10_error_decades": carrier,
        "terminal_current_relative_error": current,
    }


def analyze_screen_results(
    results: dict[str, dict[str, Any]],
    study: dict[str, Any],
    source_raw: dict[str, Any],
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    required_ids = [
        declaration["id"]
        for declaration in _declared_configs(study)
        if declaration["phase"] == "screen"
    ]
    if set(results) != set(required_ids):
        raise PartialContact3DContractError(
            "screen analysis does not have every exact declared result"
        )
    gates = [
        gate
        for run_id in required_ids
        for gate in _local_result_gates(results[run_id], study)
    ]
    summaries: dict[str, Any] = {
        "mesh_refinement": [],
        "tolerance": [],
        "control_to_accepted_full_face": [],
        "partial_minus_control": [],
    }
    threshold = study["acceptance"][
        "successive_mesh_contact_edge_observable_relative_change_max"
    ]
    current_threshold = study["acceptance"][
        "successive_mesh_terminal_current_relative_change_max"
    ]
    for short in ("partial", "control"):
        for coarser, finer in (("coarse", "medium"), ("medium", "fine")):
            first = _state_map(results[f"{short}-{coarser}-screen"])
            second = _state_map(results[f"{short}-{finer}-screen"])
            for state_id in study["state_policy"]["screen_state_ids"]:
                metrics = _profile_change_metrics(
                    first[state_id], second[state_id], study
                )
                prefix = f"{short}:{coarser}-to-{finer}:{state_id}"
                summaries["mesh_refinement"].append({"id": prefix, **metrics})
                gates.extend(
                    [
                        _gate(
                            f"{prefix}:contact-edge-observables",
                            metrics["maximum_contact_edge_observable_relative_change"],
                            threshold,
                            "<=",
                            "relative",
                        ),
                        _gate(
                            f"{prefix}:terminal-current",
                            metrics["terminal_current_relative_change"],
                            current_threshold,
                            "<=",
                            "relative",
                        ),
                    ]
                )
        baseline = _state_map(results[f"{short}-fine-screen"])
        tight = _state_map(results[f"{short}-fine-tight"])
        for state_id in study["state_policy"]["screen_state_ids"]:
            metrics = _profile_change_metrics(
                baseline[state_id], tight[state_id], study
            )
            prefix = f"{short}:fine-tolerance:{state_id}"
            summaries["tolerance"].append({"id": prefix, **metrics})
            gates.extend(
                [
                    _gate(
                        f"{prefix}:contact-edge-observables",
                        metrics["maximum_contact_edge_observable_relative_change"],
                        study["acceptance"][
                            "tight_tolerance_observable_relative_change_max"
                        ],
                        "<=",
                        "relative",
                    ),
                    _gate(
                        f"{prefix}:terminal-current",
                        metrics["terminal_current_relative_change"],
                        study["acceptance"][
                            "tight_tolerance_observable_relative_change_max"
                        ],
                        "<=",
                        "relative",
                    ),
                ]
            )

    source_states = _state_map(source_raw)
    control = _state_map(results["control-fine-screen"])
    partial = _state_map(results["partial-fine-screen"])
    for state_id in study["state_policy"]["screen_state_ids"]:
        metrics = _control_to_source_metrics(control[state_id], source_states[state_id])
        summaries["control_to_accepted_full_face"].append(
            {"state_id": state_id, **metrics}
        )
        gates.extend(
            [
                _gate(
                    f"control-to-source:{state_id}:potential",
                    metrics["potential_max_abs_error_v"],
                    study["acceptance"]["paired_control_potential_max_abs_error_v"],
                    "<=",
                    "V",
                ),
                _gate(
                    f"control-to-source:{state_id}:carriers",
                    metrics["carrier_max_abs_log10_error_decades"],
                    study["acceptance"][
                        "paired_control_carrier_max_abs_log10_error_decades"
                    ],
                    "<=",
                    "decades",
                ),
            ]
        )
        if state_id != "equilibrium":
            gates.append(
                _gate(
                    f"control-to-source:{state_id}:terminal-current",
                    metrics["terminal_current_relative_error"],
                    study["acceptance"][
                        "paired_control_nonzero_terminal_current_relative_error_max"
                    ],
                    "<=",
                    "relative",
                )
            )
        summaries["partial_minus_control"].append(
            {
                "state_id": state_id,
                "anode_total_current_a": (
                    partial[state_id]["terminals"]["anode"]["total_current_a"]
                    - control[state_id]["terminals"]["anode"]["total_current_a"]
                ),
                "acceptance_role": "report-only-no-minimum-and-no-expected-sign",
            }
        )
    return gates, summaries


def analyze_full_results(
    results: dict[str, dict[str, Any]],
    study: dict[str, Any],
    source_raw: dict[str, Any],
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    required = {"partial-fine-full", "control-fine-full"}
    if set(results) != required:
        raise PartialContact3DContractError("full analysis requires both exact lanes")
    gates = [
        gate
        for run_id in study["execution"]["lane_order"][-2:]
        for gate in _local_result_gates(results[run_id], study)
    ]
    source_states = _state_map(source_raw)
    control = _state_map(results["control-fine-full"])
    partial = _state_map(results["partial-fine-full"])
    summaries: dict[str, Any] = {
        "control_to_accepted_full_face": [],
        "partial_minus_control": [],
    }
    for state_id in study["state_policy"]["accepted_state_ids"]:
        metrics = _control_to_source_metrics(control[state_id], source_states[state_id])
        summaries["control_to_accepted_full_face"].append(
            {"state_id": state_id, **metrics}
        )
        gates.extend(
            [
                _gate(
                    f"full-control-to-source:{state_id}:potential",
                    metrics["potential_max_abs_error_v"],
                    study["acceptance"]["paired_control_potential_max_abs_error_v"],
                    "<=",
                    "V",
                ),
                _gate(
                    f"full-control-to-source:{state_id}:carriers",
                    metrics["carrier_max_abs_log10_error_decades"],
                    study["acceptance"][
                        "paired_control_carrier_max_abs_log10_error_decades"
                    ],
                    "<=",
                    "decades",
                ),
            ]
        )
        if state_id != "equilibrium":
            gates.append(
                _gate(
                    f"full-control-to-source:{state_id}:terminal-current",
                    metrics["terminal_current_relative_error"],
                    study["acceptance"][
                        "paired_control_nonzero_terminal_current_relative_error_max"
                    ],
                    "<=",
                    "relative",
                )
            )
        summaries["partial_minus_control"].append(
            {
                "state_id": state_id,
                "anode_total_current_a": (
                    partial[state_id]["terminals"]["anode"]["total_current_a"]
                    - control[state_id]["terminals"]["anode"]["total_current_a"]
                ),
                "acceptance_role": "report-only-no-minimum-and-no-expected-sign",
            }
        )
    return gates, summaries


def _available_memory_bytes() -> int:
    path = Path("/proc/meminfo")
    if not path.is_file():
        raise PartialContact3DContractError(
            "frozen Linux /proc memory policy is unavailable"
        )
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("MemAvailable:"):
            return int(line.split()[1]) * 1024
    raise PartialContact3DContractError("/proc/meminfo has no MemAvailable value")


def _process_tree_resident_bytes(root_pid: int) -> int:
    parents: dict[int, int] = {}
    resident: dict[int, int] = {}
    for status_path in Path("/proc").glob("[0-9]*/status"):
        try:
            fields = {}
            for line in status_path.read_text(encoding="utf-8").splitlines():
                if ":" in line:
                    name, value = line.split(":", 1)
                    fields[name] = value.strip()
            pid = int(fields["Pid"])
            parents[pid] = int(fields["PPid"])
            resident[pid] = int(fields.get("VmRSS", "0 kB").split()[0]) * 1024
        except (OSError, KeyError, ValueError):
            continue
    members = {root_pid}
    changed = True
    while changed:
        changed = False
        for pid, parent in parents.items():
            if parent in members and pid not in members:
                members.add(pid)
                changed = True
    return sum(resident.get(pid, 0) for pid in members)


def _terminate_process_group(process: subprocess.Popen[Any], grace_s: float) -> None:
    if process.poll() is not None:
        return
    try:
        os.killpg(process.pid, signal.SIGTERM)
    except ProcessLookupError:
        return
    deadline = time.monotonic() + grace_s
    while process.poll() is None and time.monotonic() < deadline:
        time.sleep(0.1)
    if process.poll() is None:
        with contextlib.suppress(ProcessLookupError):
            os.killpg(process.pid, signal.SIGKILL)
    process.wait()


def _worker_command(
    python_executable: str,
    study_path: Path,
    config_path: Path,
    output_path: Path,
) -> list[str]:
    return [
        python_executable,
        "-m",
        "physics_visualisations.partial_contact_3d",
        "solve-config",
        "--study",
        str(study_path.resolve()),
        "--config",
        str(config_path.resolve()),
        "--output",
        str(output_path.resolve()),
    ]


def _run_worker_process(
    study_path: Path,
    study: dict[str, Any],
    output_dir: Path,
    config: dict[str, Any],
    *,
    python_executable: str,
    skip_reason: str | None = None,
) -> tuple[dict[str, Any] | None, dict[str, Any]]:
    run_id = config["id"]
    config_path = output_dir / "solver-inputs" / f"{run_id}.json"
    raw_path = output_dir / "raw" / f"{run_id}.json"
    log_path = output_dir / "logs" / f"{run_id}.log"
    write_json(config_path, config)
    config_hash = _sha256_file(config_path)
    raw_path.parent.mkdir(parents=True, exist_ok=True)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    raw_path.unlink(missing_ok=True)
    command = _worker_command(python_executable, study_path, config_path, raw_path)
    timeout_s = config["execution"]["timeout_s"]
    maximum_rss = config["execution"]["maximum_resident_memory_bytes"]
    outcome = "skipped"
    failure_reason = skip_reason
    return_code: int | None = None
    peak_rss = 0
    if skip_reason is not None:
        log_path.write_text(f"[runner] skipped: {skip_reason}\n", encoding="utf-8")
    else:
        required_available = (
            maximum_rss + study["execution"]["minimum_available_memory_reserve_bytes"]
        )
        observed_available = _available_memory_bytes()
        if observed_available < required_available:
            outcome = "memory-limit"
            failure_reason = (
                f"pre-launch MemAvailable {observed_available} is below lane cap plus "
                f"reserve {required_available}"
            )
            log_path.write_text(f"[runner] {failure_reason}\n", encoding="utf-8")
        else:
            environment = os.environ.copy()
            for name in (
                "OMP_NUM_THREADS",
                "OPENBLAS_NUM_THREADS",
                "MKL_NUM_THREADS",
                "VECLIB_MAXIMUM_THREADS",
            ):
                environment[name] = "1"
            start = time.monotonic()
            try:
                with log_path.open("w", encoding="utf-8") as log:
                    process = subprocess.Popen(
                        command,
                        cwd=ROOT,
                        env=environment,
                        stdout=log,
                        stderr=subprocess.STDOUT,
                        start_new_session=True,
                    )
                    while process.poll() is None:
                        peak_rss = max(
                            peak_rss, _process_tree_resident_bytes(process.pid)
                        )
                        elapsed = time.monotonic() - start
                        if peak_rss > maximum_rss:
                            outcome = "memory-limit"
                            failure_reason = (
                                f"process tree resident memory {peak_rss} exceeded "
                                f"{maximum_rss} bytes"
                            )
                            _terminate_process_group(
                                process, study["execution"]["termination_grace_s"]
                            )
                            break
                        if elapsed > timeout_s:
                            outcome = "timeout"
                            failure_reason = f"solver process exceeded {timeout_s}s"
                            _terminate_process_group(
                                process, study["execution"]["termination_grace_s"]
                            )
                            break
                        time.sleep(study["execution"]["memory_poll_interval_s"])
                    return_code = process.returncode
                if outcome not in {"memory-limit", "timeout"}:
                    if return_code != 0:
                        outcome = "nonzero-exit"
                        failure_reason = f"solver process exited {return_code}"
                    elif not raw_path.is_file():
                        outcome = "output-missing"
                        failure_reason = (
                            "solver process exited zero without its exact raw output"
                        )
                    else:
                        outcome = "completed"
                        failure_reason = None
                else:
                    with log_path.open("a", encoding="utf-8") as log:
                        log.write(f"[runner] {failure_reason}\n")
            except OSError as error:
                outcome = "launch-error"
                failure_reason = f"{type(error).__name__}: {error}"
                log_path.write_text(
                    f"[runner] launch error: {failure_reason}\n", encoding="utf-8"
                )
    metadata = {
        "id": run_id,
        "command": command,
        "command_sha256": sha256_json(command),
        "outcome": outcome,
        "completed": outcome == "completed",
        "failure_reason": failure_reason,
        "return_code": return_code,
        "signal_number": (
            -return_code if return_code is not None and return_code < 0 else None
        ),
        "config_path": str(config_path.relative_to(output_dir)),
        "config_sha256": config_hash,
        "log_path": str(log_path.relative_to(output_dir)),
        "log_sha256": _sha256_file(log_path),
        "output_path": str(raw_path.relative_to(output_dir)),
        "output_sha256": _sha256_file(raw_path) if raw_path.is_file() else None,
        "timeout_class": config["execution"]["timeout_class"],
        "timeout_s": timeout_s,
        "maximum_resident_memory_bytes": maximum_rss,
        "peak_process_tree_resident_memory_bytes": peak_rss,
        "thread_count": 1,
    }
    if outcome != "completed":
        return None, metadata
    try:
        result = load_json(raw_path)
        _validate_raw_result(
            result,
            config,
            study,
            expected_config_sha256=config_hash,
        )
    except (OSError, ValueError, PartialContact3DContractError) as error:
        metadata["outcome"] = "invalid-output"
        metadata["completed"] = False
        metadata["failure_reason"] = f"{type(error).__name__}: {error}"
        return None, metadata
    return result, metadata


def _control_source_gates(
    control_result: dict[str, Any],
    study: dict[str, Any],
    source_raw: dict[str, Any],
    prefix: str,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    gates = []
    summaries = []
    source_states = _state_map(source_raw)
    for state in control_result["states"]:
        metrics = _control_to_source_metrics(state, source_states[state["id"]])
        summaries.append({"state_id": state["id"], **metrics})
        gates.extend(
            [
                _gate(
                    f"{prefix}:{state['id']}:potential",
                    metrics["potential_max_abs_error_v"],
                    study["acceptance"]["paired_control_potential_max_abs_error_v"],
                    "<=",
                    "V",
                ),
                _gate(
                    f"{prefix}:{state['id']}:carriers",
                    metrics["carrier_max_abs_log10_error_decades"],
                    study["acceptance"][
                        "paired_control_carrier_max_abs_log10_error_decades"
                    ],
                    "<=",
                    "decades",
                ),
            ]
        )
        if state["id"] != "equilibrium":
            gates.append(
                _gate(
                    f"{prefix}:{state['id']}:terminal-current",
                    metrics["terminal_current_relative_error"],
                    study["acceptance"][
                        "paired_control_nonzero_terminal_current_relative_error_max"
                    ],
                    "<=",
                    "relative",
                )
            )
    return gates, summaries


def _level_stage_evidence(
    results: dict[str, dict[str, Any]],
    level: str,
    study: dict[str, Any],
    source_raw: dict[str, Any],
    previous_level: str | None,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    partial = results[f"partial-{level}-screen"]
    control = results[f"control-{level}-screen"]
    gates = [*_local_result_gates(partial, study), *_local_result_gates(control, study)]
    source_gates, source_summary = _control_source_gates(
        control, study, source_raw, f"{level}-control-to-source"
    )
    gates.extend(source_gates)
    comparisons = []
    if previous_level is not None:
        for short in ("partial", "control"):
            first = _state_map(results[f"{short}-{previous_level}-screen"])
            second = _state_map(results[f"{short}-{level}-screen"])
            for state_id in study["state_policy"]["screen_state_ids"]:
                metrics = _profile_change_metrics(
                    first[state_id], second[state_id], study
                )
                prefix = f"stage:{short}:{previous_level}-to-{level}:{state_id}"
                comparisons.append({"id": prefix, **metrics})
                gates.extend(
                    [
                        _gate(
                            f"{prefix}:contact-edge-observables",
                            metrics["maximum_contact_edge_observable_relative_change"],
                            study["acceptance"][
                                "successive_mesh_contact_edge_observable_relative_change_max"
                            ],
                            "<=",
                            "relative",
                        ),
                        _gate(
                            f"{prefix}:terminal-current",
                            metrics["terminal_current_relative_change"],
                            study["acceptance"][
                                "successive_mesh_terminal_current_relative_change_max"
                            ],
                            "<=",
                            "relative",
                        ),
                    ]
                )
    return gates, {
        "level": level,
        "control_to_source": source_summary,
        "refinement_from_previous": comparisons,
    }


def _write_environment(output_dir: Path, study: dict[str, Any]) -> dict[str, Any]:
    environment = {
        "python_executable": sys.executable,
        "python_version": platform.python_version(),
        "platform": platform.platform(),
        "lockfile_sha256": _sha256_file(ROOT / "uv.lock"),
        "execution_policy": _execution_policy(study),
        "execution_policy_sha256": sha256_json(_execution_policy(study)),
    }
    write_json(output_dir / "environment.json", environment)
    return environment


def _write_sha256s(output_dir: Path) -> None:
    paths = sorted(
        (
            path
            for path in output_dir.rglob("*")
            if path.is_file() and path.name != "SHA256SUMS"
        ),
        key=lambda path: str(path.relative_to(output_dir)),
    )
    (output_dir / "SHA256SUMS").write_text(
        "".join(
            f"{_sha256_file(path)}  {path.relative_to(output_dir)}\n" for path in paths
        ),
        encoding="utf-8",
    )


def _verify_sha256s(output_dir: Path) -> dict[str, str]:
    inventory_path = output_dir / "SHA256SUMS"
    if not inventory_path.is_file():
        raise PartialContact3DContractError("run bundle is missing SHA256SUMS")
    return _verify_inventory(output_dir, inventory_path)


def _make_execution_report(
    output_dir: Path,
    study: dict[str, Any],
    study_hash: str,
    phase: str,
    source_admission: dict[str, Any],
    mesh_manifest: dict[str, Any] | None,
    processes: list[dict[str, Any]],
    gates: list[dict[str, Any]],
    summaries: dict[str, Any],
) -> dict[str, Any]:
    accepted = phase == "full" and bool(gates) and all(gate["passed"] for gate in gates)
    report = {
        "$schema": "../../schemas/partial-contact-3d-execution-report.schema.json",
        "schema_version": "partial-contact-3d-execution-report/v0",
        "study_id": study["id"],
        "study_sha256": study_hash,
        "status": "accepted" if accepted else "rejected",
        "claim_level": (
            "mesh-refined-partial-contact-3d" if accepted else "characterization-only"
        ),
        "phase": phase,
        "source_admission": source_admission,
        "execution_policy": _execution_policy(study),
        "execution_policy_sha256": sha256_json(_execution_policy(study)),
        "mesh_manifest": (
            {
                "path": "mesh-manifest.json",
                "sha256": _sha256_file(output_dir / "mesh-manifest.json"),
            }
            if mesh_manifest is not None
            else None
        ),
        "processes": processes,
        "gates": gates,
        "summaries": summaries,
        "accepted_result_index_present": accepted,
        "limitations": study["limitations"],
    }
    _validate_json_artifact(
        report, EXECUTION_REPORT_SCHEMA_PATH, "partial-contact execution report"
    )
    return report


def _finish_attempt(
    output_dir: Path,
    study: dict[str, Any],
    report: dict[str, Any],
    completed_results: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    index_path = output_dir / "result-index.json"
    index_path.unlink(missing_ok=True)
    report_path = output_dir / "execution-report.json"
    write_json(report_path, report)
    if report["status"] == "accepted":
        processes = {process["id"]: process for process in report["processes"]}
        index = {
            "$schema": "../../schemas/partial-contact-3d-result-index.schema.json",
            "schema_version": "partial-contact-3d-result-index/v0",
            "study": {"id": study["id"], "sha256": report["study_sha256"]},
            "status": "accepted",
            "claim_level": "mesh-refined-partial-contact-3d",
            "source_admission": report["source_admission"],
            "mesh_manifest": report["mesh_manifest"],
            "validation_report": {
                "path": "execution-report.json",
                "sha256": _sha256_file(report_path),
            },
            "raw_results": {
                run_id: {
                    "path": processes[run_id]["output_path"],
                    "sha256": processes[run_id]["output_sha256"],
                    "config_sha256": completed_results[run_id]["config_sha256"],
                }
                for run_id in ("partial-fine-full", "control-fine-full")
            },
            "viewer_admissible": False,
        }
        _validate_json_artifact(
            index, RESULT_INDEX_SCHEMA_PATH, "accepted result index"
        )
        write_json(index_path, index)
    (output_dir / "README.md").write_text(
        "# Finite-contact 3D p-n junction attempt\n\n"
        f"Status: **{report['status']}**; phase: `{report['phase']}`; "
        f"{sum(gate['passed'] for gate in report['gates'])}/"
        f"{len(report['gates'])} gates passed.\n\n"
        "A result index exists only for a fully accepted attempt and is not yet "
        "a viewer field bundle.\n",
        encoding="utf-8",
    )
    _write_sha256s(output_dir)
    return report


def run_study(study_path: Path, output_dir: Path) -> dict[str, Any]:
    """Run the exact staged study in a fresh directory, or retain rejection."""

    study, study_hash = load_study(study_path)
    if output_dir.exists() and any(output_dir.iterdir()):
        raise PartialContact3DContractError(
            "production output directory must be absent or empty; refusing to mix "
            "or overwrite numerical evidence"
        )
    output_dir.mkdir(parents=True, exist_ok=True)
    write_json(output_dir / "study.json", study)
    environment = _write_environment(output_dir, study)
    admission_log = output_dir / "logs" / "source-admission.log"
    admission_log.parent.mkdir(parents=True, exist_ok=True)
    try:
        source_admission = _admit_full_face_source(study, root=ROOT, run_validator=True)
    except Exception as error:
        admission_log.write_text(traceback.format_exc(), encoding="utf-8")
        source_admission = {
            "status": "rejected",
            "error": f"{type(error).__name__}: {error}",
            "log": str(admission_log.relative_to(output_dir)),
            "log_sha256": _sha256_file(admission_log),
        }
        report = _make_execution_report(
            output_dir,
            study,
            study_hash,
            "admission",
            source_admission,
            None,
            [],
            [_gate("source-admission:accepted-v1", 0.0, 1.0, "==", "boolean")],
            {"scientific_evaluation": "not-run-because-source-admission-failed"},
        )
        return _finish_attempt(output_dir, study, report, {})
    admission_log.write_text(
        json.dumps(source_admission, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )

    try:
        mesh_manifest = _prepare_production_meshes(study, study_hash, output_dir)
    except Exception as error:
        mesh_log = output_dir / "logs" / "mesh-preparation.log"
        mesh_log.write_text(traceback.format_exc(), encoding="utf-8")
        report = _make_execution_report(
            output_dir,
            study,
            study_hash,
            "mesh-preparation",
            source_admission,
            None,
            [],
            [_gate("mesh-preparation:completed", 0.0, 1.0, "==", "boolean")],
            {
                "scientific_evaluation": "not-run-because-mesh-preparation-failed",
                "error": f"{type(error).__name__}: {error}",
                "log": str(mesh_log.relative_to(output_dir)),
                "log_sha256": _sha256_file(mesh_log),
            },
        )
        return _finish_attempt(output_dir, study, report, {})

    source = study["inputs"]["full_face_control"]
    source_raw = load_json(
        _safe_repo_path(ROOT, source["run_path"]) / source["fine_raw_result_path"]
    )
    declarations = _declared_configs(study)
    configs = {
        declaration["id"]: _build_run_config(
            study, study_hash, declaration, mesh_manifest, source_admission
        )
        for declaration in declarations
    }
    results: dict[str, dict[str, Any]] = {}
    processes: list[dict[str, Any]] = []
    stage_summaries = []
    prior_failure: str | None = None
    previous_level: str | None = None
    screen_declarations = [item for item in declarations if item["phase"] == "screen"]
    for declaration in screen_declarations:
        result, metadata = _run_worker_process(
            study_path,
            study,
            output_dir,
            configs[declaration["id"]],
            python_executable=environment["python_executable"],
            skip_reason=prior_failure,
        )
        processes.append(metadata)
        if result is not None:
            results[declaration["id"]] = result
        elif prior_failure is None:
            prior_failure = (
                f"acceptance-gating lane {declaration['id']} ended with "
                f"{metadata['outcome']}"
            )
        if (
            declaration["id"]
            in {
                "control-coarse-screen",
                "control-medium-screen",
                "control-fine-screen",
            }
            and prior_failure is None
        ):
            level = declaration["mesh_level"]
            stage_gates, stage_summary = _level_stage_evidence(
                results, level, study, source_raw, previous_level
            )
            stage_summary["gates"] = stage_gates
            stage_summaries.append(stage_summary)
            if not all(gate["passed"] for gate in stage_gates):
                prior_failure = (
                    f"{level} paired launch gate failed; later levels are forbidden"
                )
            else:
                previous_level = level

    required_screen_ids = [item["id"] for item in screen_declarations]
    process_gates = [
        _gate(
            f"process:{metadata['id']}:completed",
            float(metadata["completed"]),
            1.0,
            "==",
            "boolean",
        )
        for metadata in processes
    ]
    screen_summaries: dict[str, Any] = {
        "launch_stages": stage_summaries,
        "scientific_evaluation": "not-run-because-a-screen-process-or-stage-failed",
    }
    screen_scientific_gates: list[dict[str, Any]] = []
    if set(results) >= set(required_screen_ids):
        try:
            screen_scientific_gates, scientific = analyze_screen_results(
                {run_id: results[run_id] for run_id in required_screen_ids},
                study,
                source_raw,
            )
        except Exception as error:
            screen_scientific_gates = [
                _gate("screen-analysis:completed", 0.0, 1.0, "==", "boolean")
            ]
            screen_summaries.update(
                {
                    "scientific_evaluation": "failed",
                    "analysis_error": f"{type(error).__name__}: {error}",
                }
            )
            prior_failure = prior_failure or "screen analysis failed"
        else:
            screen_summaries.update(
                {"scientific_evaluation": "completed", "scientific": scientific}
            )
            if not all(gate["passed"] for gate in screen_scientific_gates):
                prior_failure = prior_failure or "screen scientific gates failed"
    screen_gates = [*process_gates, *screen_scientific_gates]

    full_declarations = [item for item in declarations if item["phase"] == "full"]
    for declaration in full_declarations:
        result, metadata = _run_worker_process(
            study_path,
            study,
            output_dir,
            configs[declaration["id"]],
            python_executable=environment["python_executable"],
            skip_reason=prior_failure,
        )
        processes.append(metadata)
        if result is not None:
            results[declaration["id"]] = result
        elif prior_failure is None:
            prior_failure = (
                f"acceptance-gating lane {declaration['id']} ended with "
                f"{metadata['outcome']}"
            )

    full_process_gates = [
        _gate(
            f"process:{metadata['id']}:completed",
            float(metadata["completed"]),
            1.0,
            "==",
            "boolean",
        )
        for metadata in processes[len(screen_declarations) :]
    ]
    full_ids = [item["id"] for item in full_declarations]
    if set(results) >= set(full_ids):
        try:
            full_scientific_gates, full_scientific = analyze_full_results(
                {run_id: results[run_id] for run_id in full_ids}, study, source_raw
            )
        except Exception as error:
            full_scientific_gates = [
                _gate("full-analysis:completed", 0.0, 1.0, "==", "boolean")
            ]
            full_scientific_evaluation = "failed"
            full_scientific = {"analysis_error": f"{type(error).__name__}: {error}"}
        else:
            full_scientific_evaluation = "completed"
        phase = "full"
        summaries = {
            "screen": screen_summaries,
            "full_scientific_evaluation": full_scientific_evaluation,
            "full_scientific": full_scientific,
        }
        gates = [
            *screen_gates,
            *full_process_gates,
            *full_scientific_gates,
        ]
    else:
        phase = (
            "full"
            if any(
                process["outcome"] != "skipped"
                for process in processes[len(screen_declarations) :]
            )
            else "screen"
        )
        summaries = {
            "screen": screen_summaries,
            "full_scientific_evaluation": (
                "not-run-because-screen-gates-failed"
                if phase == "screen"
                else "not-run-because-a-full-process-failed"
            ),
            "failure_reason": prior_failure,
        }
        gates = [*screen_gates, *full_process_gates]
    report = _make_execution_report(
        output_dir,
        study,
        study_hash,
        phase,
        source_admission,
        mesh_manifest,
        processes,
        gates,
        summaries,
    )
    return _finish_attempt(output_dir, study, report, results)


def _validate_mesh_manifest_existing(
    output_dir: Path, study: dict[str, Any], study_hash: str
) -> dict[str, Any]:
    path = output_dir / "mesh-manifest.json"
    manifest = load_json(path)
    _validate_json_artifact(
        manifest, MESH_MANIFEST_SCHEMA_PATH, "partial-contact mesh manifest"
    )
    if manifest["study"] != {"id": study["id"], "sha256": study_hash}:
        raise PartialContact3DContractError("mesh manifest study identity changed")
    for policy in study["mesh_levels"]:
        pair = manifest["levels"][policy["id"]]
        for short, mode in (
            ("partial", "partial-contact"),
            ("control", "full-face-control"),
        ):
            artifact = pair[short]
            for name in ("si", "native", "audit"):
                artifact_path = _artifact_from_config(
                    output_dir, artifact[f"{name}_path"]
                )
                if _sha256_file(artifact_path) != artifact[f"{name}_sha256"]:
                    raise PartialContact3DContractError(
                        f"mesh manifest hash mismatch for {policy['id']}:{short}:{name}"
                    )
            audit = load_json(_artifact_from_config(output_dir, artifact["audit_path"]))
            recomputed = audit_mesh(
                _artifact_from_config(output_dir, artifact["si_path"]),
                study,
                policy,
                boundary_mode=mode,
            )
            if sha256_json(audit) != sha256_json(recomputed):
                raise PartialContact3DContractError(
                    f"mesh audit recomputation differs for {policy['id']}:{short}"
                )
            if (
                recomputed["volume_topology_sha256"]
                != artifact["volume_topology_sha256"]
                or recomputed["metrics"]["node_count"] != artifact["node_count"]
                or recomputed["metrics"]["tetrahedron_count"]
                != artifact["tetrahedron_count"]
            ):
                raise PartialContact3DContractError(
                    f"mesh manifest metrics changed for {policy['id']}:{short}"
                )
        if (
            pair["partial"]["volume_topology_sha256"]
            != pair["control"]["volume_topology_sha256"]
            or pair["topology_match"] is not True
        ):
            raise PartialContact3DContractError(
                f"{policy['id']} partial/control topology linkage changed"
            )
    return manifest


def _recompute_scientific_report_sections(
    results: dict[str, dict[str, Any]],
    processes: list[dict[str, Any]],
    study: dict[str, Any],
    source_raw: dict[str, Any],
) -> tuple[str, list[dict[str, Any]], dict[str, Any]]:
    declarations = _declared_configs(study)
    screen_declarations = [item for item in declarations if item["phase"] == "screen"]
    full_declarations = [item for item in declarations if item["phase"] == "full"]
    stage_summaries = []
    prior_failure: str | None = None
    previous_level: str | None = None
    process_by_id = {process["id"]: process for process in processes}
    for declaration in screen_declarations:
        process = process_by_id[declaration["id"]]
        if prior_failure is not None and process["outcome"] != "skipped":
            raise PartialContact3DContractError(
                f"process {process['id']} ran after an acceptance-gating failure"
            )
        if (
            prior_failure is not None
            and process["outcome"] == "skipped"
            and process["failure_reason"] != prior_failure
        ):
            raise PartialContact3DContractError(
                f"process {process['id']} changed its exact skip reason"
            )
        if prior_failure is None and process["outcome"] == "skipped":
            raise PartialContact3DContractError(
                f"process {process['id']} was skipped without a prior failure"
            )
        if not process["completed"] and prior_failure is None:
            prior_failure = (
                f"acceptance-gating lane {declaration['id']} ended with "
                f"{process['outcome']}"
            )
        if (
            declaration["id"]
            in {
                "control-coarse-screen",
                "control-medium-screen",
                "control-fine-screen",
            }
            and prior_failure is None
        ):
            level = declaration["mesh_level"]
            stage_gates, stage_summary = _level_stage_evidence(
                results, level, study, source_raw, previous_level
            )
            stage_summary["gates"] = stage_gates
            stage_summaries.append(stage_summary)
            if not all(gate["passed"] for gate in stage_gates):
                prior_failure = (
                    f"{level} paired launch gate failed; later levels are forbidden"
                )
            else:
                previous_level = level
    screen_ids = [item["id"] for item in screen_declarations]
    screen_process_gates = [
        _gate(
            f"process:{process_by_id[run_id]['id']}:completed",
            float(process_by_id[run_id]["completed"]),
            1.0,
            "==",
            "boolean",
        )
        for run_id in screen_ids
    ]
    screen_scientific_gates: list[dict[str, Any]] = []
    screen_summaries: dict[str, Any] = {
        "launch_stages": stage_summaries,
        "scientific_evaluation": "not-run-because-a-screen-process-or-stage-failed",
    }
    if set(results) >= set(screen_ids):
        try:
            screen_scientific_gates, scientific = analyze_screen_results(
                {run_id: results[run_id] for run_id in screen_ids}, study, source_raw
            )
        except Exception as error:
            screen_scientific_gates = [
                _gate("screen-analysis:completed", 0.0, 1.0, "==", "boolean")
            ]
            screen_summaries.update(
                {
                    "scientific_evaluation": "failed",
                    "analysis_error": f"{type(error).__name__}: {error}",
                }
            )
            prior_failure = prior_failure or "screen analysis failed"
        else:
            screen_summaries.update(
                {"scientific_evaluation": "completed", "scientific": scientific}
            )
            if not all(gate["passed"] for gate in screen_scientific_gates):
                prior_failure = prior_failure or "screen scientific gates failed"
    screen_gates = [*screen_process_gates, *screen_scientific_gates]
    full_ids = [item["id"] for item in full_declarations]
    full_processes = [process_by_id[run_id] for run_id in full_ids]
    full_process_gates = [
        _gate(
            f"process:{process['id']}:completed",
            float(process["completed"]),
            1.0,
            "==",
            "boolean",
        )
        for process in full_processes
    ]
    for process in full_processes:
        if prior_failure is not None and process["outcome"] != "skipped":
            raise PartialContact3DContractError(
                f"full process {process['id']} ran after screen/full failure"
            )
        if (
            prior_failure is not None
            and process["outcome"] == "skipped"
            and process["failure_reason"] != prior_failure
        ):
            raise PartialContact3DContractError(
                f"full process {process['id']} changed its exact skip reason"
            )
        if prior_failure is None and process["outcome"] == "skipped":
            raise PartialContact3DContractError(
                f"full process {process['id']} was skipped without a prior failure"
            )
        if not process["completed"] and prior_failure is None:
            prior_failure = (
                f"acceptance-gating lane {process['id']} ended with "
                f"{process['outcome']}"
            )
    if set(results) >= set(full_ids):
        try:
            full_gates, full_summary = analyze_full_results(
                {run_id: results[run_id] for run_id in full_ids}, study, source_raw
            )
        except Exception as error:
            full_gates = [_gate("full-analysis:completed", 0.0, 1.0, "==", "boolean")]
            full_evaluation = "failed"
            full_summary = {"analysis_error": f"{type(error).__name__}: {error}"}
        else:
            full_evaluation = "completed"
        return (
            "full",
            [*screen_gates, *full_process_gates, *full_gates],
            {
                "screen": screen_summaries,
                "full_scientific_evaluation": full_evaluation,
                "full_scientific": full_summary,
            },
        )
    phase = (
        "full"
        if any(process["outcome"] != "skipped" for process in full_processes)
        else "screen"
    )
    return (
        phase,
        [*screen_gates, *full_process_gates],
        {
            "screen": screen_summaries,
            "full_scientific_evaluation": (
                "not-run-because-screen-gates-failed"
                if phase == "screen"
                else "not-run-because-a-full-process-failed"
            ),
            "failure_reason": prior_failure,
        },
    )


def _validate_process_disposition(process: dict[str, Any]) -> None:
    outcome = process["outcome"]
    completed = process["completed"]
    return_code = process["return_code"]
    output_hash = process["output_sha256"]
    failure_reason = process["failure_reason"]
    if completed != (outcome == "completed"):
        raise PartialContact3DContractError(
            f"process {process['id']} completion/outcome is inconsistent"
        )
    if outcome == "completed" and (
        return_code != 0 or output_hash is None or failure_reason is not None
    ):
        raise PartialContact3DContractError(
            f"completed process {process['id']} has an invalid disposition"
        )
    if outcome == "skipped" and (
        return_code is not None
        or output_hash is not None
        or process["peak_process_tree_resident_memory_bytes"] != 0
        or not failure_reason
    ):
        raise PartialContact3DContractError(
            f"skipped process {process['id']} has execution evidence"
        )
    if outcome == "output-missing" and (return_code != 0 or output_hash is not None):
        raise PartialContact3DContractError(
            f"output-missing process {process['id']} has contradictory evidence"
        )
    if outcome == "nonzero-exit" and (return_code in {None, 0} or not failure_reason):
        raise PartialContact3DContractError(
            f"nonzero process {process['id']} has contradictory evidence"
        )
    if outcome == "launch-error" and (return_code is not None or not failure_reason):
        raise PartialContact3DContractError(
            f"launch-error process {process['id']} has contradictory evidence"
        )
    if outcome in {"timeout", "memory-limit", "invalid-output"} and not failure_reason:
        raise PartialContact3DContractError(
            f"failed process {process['id']} has no failure reason"
        )
    if (
        outcome == "completed"
        and process["peak_process_tree_resident_memory_bytes"]
        > process["maximum_resident_memory_bytes"]
    ):
        raise PartialContact3DContractError(
            f"completed process {process['id']} exceeded its recorded memory cap"
        )
    expected_signal = (
        -return_code if return_code is not None and return_code < 0 else None
    )
    if process["signal_number"] != expected_signal:
        raise PartialContact3DContractError(
            f"process {process['id']} signal evidence is inconsistent"
        )


def validate_existing(study_path: Path, output_dir: Path) -> dict[str, Any]:
    """Reopen hashes and independently recompute every applicable result gate."""

    study, study_hash = load_study(study_path)
    _verify_sha256s(output_dir)
    copied_study = load_json(output_dir / "study.json")
    if sha256_json(copied_study) != study_hash:
        raise PartialContact3DContractError("retained study copy changed")
    environment = load_json(output_dir / "environment.json")
    if (
        environment.get("execution_policy") != _execution_policy(study)
        or environment.get("execution_policy_sha256")
        != sha256_json(_execution_policy(study))
        or environment.get("lockfile_sha256") != _sha256_file(ROOT / "uv.lock")
    ):
        raise PartialContact3DContractError("retained execution environment changed")
    report = load_json(output_dir / "execution-report.json")
    _validate_json_artifact(
        report, EXECUTION_REPORT_SCHEMA_PATH, "partial-contact execution report"
    )
    if (
        report["study_id"] != study["id"]
        or report["study_sha256"] != study_hash
        or report["execution_policy"] != _execution_policy(study)
        or report["execution_policy_sha256"] != sha256_json(_execution_policy(study))
    ):
        raise PartialContact3DContractError("execution report identity changed")

    if report["phase"] in {"admission", "mesh-preparation"}:
        gate_id = (
            "source-admission:accepted-v1"
            if report["phase"] == "admission"
            else "mesh-preparation:completed"
        )
        expected_gate = _gate(gate_id, 0.0, 1.0, "==", "boolean")
        if (
            report["status"] != "rejected"
            or report["claim_level"] != "characterization-only"
            or report["mesh_manifest"] is not None
            or report["processes"]
            or report["gates"] != [expected_gate]
            or report["accepted_result_index_present"] is not False
            or (output_dir / "result-index.json").exists()
        ):
            raise PartialContact3DContractError(
                "failed early attempt exposes an accepted result index"
            )
        if report["phase"] == "mesh-preparation":
            admitted = _admit_full_face_source(study, root=ROOT, run_validator=True)
            for name in (
                "study_sha256",
                "validation_report_sha256",
                "field_bundle_index_sha256",
                "fine_raw_result_sha256",
                "run_inventory_sha256",
            ):
                if report["source_admission"].get(name) != admitted[name]:
                    raise PartialContact3DContractError(
                        "mesh-failure report changed accepted-source identity"
                    )
        return report

    admitted = _admit_full_face_source(study, root=ROOT, run_validator=True)
    for name in (
        "study_sha256",
        "validation_report_sha256",
        "field_bundle_index_sha256",
        "fine_raw_result_sha256",
        "run_inventory_sha256",
    ):
        if report["source_admission"].get(name) != admitted[name]:
            raise PartialContact3DContractError(
                "execution report accepted-source hashes changed"
            )
    manifest = _validate_mesh_manifest_existing(output_dir, study, study_hash)
    if report["mesh_manifest"] != {
        "path": "mesh-manifest.json",
        "sha256": _sha256_file(output_dir / "mesh-manifest.json"),
    }:
        raise PartialContact3DContractError("execution report mesh link changed")

    declarations = _declared_configs(study)
    processes = report["processes"]
    if [process["id"] for process in processes] != [
        declaration["id"] for declaration in declarations
    ]:
        raise PartialContact3DContractError("retained process order changed")
    configs = {
        declaration["id"]: _build_run_config(
            study, study_hash, declaration, manifest, admitted
        )
        for declaration in declarations
    }
    results: dict[str, dict[str, Any]] = {}
    for process in processes:
        _validate_process_disposition(process)
        run_id = process["id"]
        config_path = _artifact_from_config(output_dir, process["config_path"])
        config = load_json(config_path)
        if (
            sha256_json(config) != sha256_json(configs[run_id])
            or _sha256_file(config_path) != process["config_sha256"]
        ):
            raise PartialContact3DContractError(f"process config changed for {run_id}")
        expected_command = _worker_command(
            environment["python_executable"],
            study_path,
            config_path,
            _artifact_from_config(output_dir, process["output_path"]),
        )
        if (
            process["command"] != expected_command
            or process["command_sha256"] != sha256_json(expected_command)
            or process["timeout_class"] != config["execution"]["timeout_class"]
            or process["timeout_s"] != config["execution"]["timeout_s"]
            or process["maximum_resident_memory_bytes"]
            != config["execution"]["maximum_resident_memory_bytes"]
            or process["thread_count"] != 1
        ):
            raise PartialContact3DContractError(
                f"process command/resource policy changed for {run_id}"
            )
        log_path = _artifact_from_config(output_dir, process["log_path"])
        if _sha256_file(log_path) != process["log_sha256"]:
            raise PartialContact3DContractError(f"process log changed for {run_id}")
        output_path = _artifact_from_config(output_dir, process["output_path"])
        observed_output_hash = (
            _sha256_file(output_path) if output_path.is_file() else None
        )
        if observed_output_hash != process["output_sha256"]:
            raise PartialContact3DContractError(f"process output changed for {run_id}")
        if process["completed"]:
            if process["outcome"] != "completed" or observed_output_hash is None:
                raise PartialContact3DContractError(
                    f"process completion disposition changed for {run_id}"
                )
            result = load_json(output_path)
            _validate_raw_result(
                result,
                config,
                study,
                expected_config_sha256=process["config_sha256"],
            )
            results[run_id] = result
        elif process["outcome"] == "completed":
            raise PartialContact3DContractError(
                f"process {run_id} claims completed without valid output"
            )

    source = study["inputs"]["full_face_control"]
    source_raw = load_json(
        _safe_repo_path(ROOT, source["run_path"]) / source["fine_raw_result_path"]
    )
    phase, gates, summaries = _recompute_scientific_report_sections(
        results, processes, study, source_raw
    )
    accepted = phase == "full" and all(gate["passed"] for gate in gates)
    if (
        report["phase"] != phase
        or sha256_json(report["gates"]) != sha256_json(gates)
        or sha256_json(report["summaries"]) != sha256_json(summaries)
        or report["status"] != ("accepted" if accepted else "rejected")
        or report["claim_level"]
        != ("mesh-refined-partial-contact-3d" if accepted else "characterization-only")
        or report["accepted_result_index_present"] is not accepted
    ):
        raise PartialContact3DContractError(
            "execution report differs from independently recomputed evidence"
        )
    index_path = output_dir / "result-index.json"
    if not accepted:
        if index_path.exists():
            raise PartialContact3DContractError(
                "rejected attempt exposes an accepted result index"
            )
        return report
    index = load_json(index_path)
    _validate_json_artifact(index, RESULT_INDEX_SCHEMA_PATH, "accepted result index")
    if (
        index["study"] != {"id": study["id"], "sha256": study_hash}
        or index["source_admission"] != report["source_admission"]
        or index["mesh_manifest"] != report["mesh_manifest"]
        or index["validation_report"]
        != {
            "path": "execution-report.json",
            "sha256": _sha256_file(output_dir / "execution-report.json"),
        }
    ):
        raise PartialContact3DContractError("accepted result index linkage changed")
    return report


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="python -m physics_visualisations.partial_contact_3d"
    )
    commands = parser.add_subparsers(dest="command", required=True)
    preflight_parser = commands.add_parser(
        "preflight", help="check the contract and solve blockers without meshing"
    )
    preflight_parser.add_argument("--study", type=Path, default=DEFAULT_STUDY_PATH)
    probe_parser = commands.add_parser(
        "topology-probe", help="generate only the non-solve 729-node topology probe"
    )
    probe_parser.add_argument("--study", type=Path, default=DEFAULT_STUDY_PATH)
    probe_parser.add_argument("--output", type=Path, required=True)
    probe_parser.add_argument(
        "--boundary-mode",
        choices=("partial-contact", "full-face-control"),
        default="partial-contact",
    )
    audit_parser = commands.add_parser(
        "audit-topology-probe", help="audit an existing non-solve topology probe"
    )
    audit_parser.add_argument("--study", type=Path, default=DEFAULT_STUDY_PATH)
    audit_parser.add_argument("--mesh", type=Path, required=True)
    audit_parser.add_argument(
        "--boundary-mode",
        choices=("partial-contact", "full-face-control"),
        default="partial-contact",
    )
    run_parser = commands.add_parser(
        "run", help="execute the exact staged production study in a fresh directory"
    )
    run_parser.add_argument("--study", type=Path, default=DEFAULT_STUDY_PATH)
    run_parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    solve_parser = commands.add_parser(
        "solve-config", help="internal exact DEVSIM worker invoked by the parent runner"
    )
    solve_parser.add_argument("--study", type=Path, required=True)
    solve_parser.add_argument("--config", type=Path, required=True)
    solve_parser.add_argument("--output", type=Path, required=True)
    validate_parser = commands.add_parser(
        "validate", help="reopen hashes and independently recompute retained evidence"
    )
    validate_parser.add_argument("--study", type=Path, default=DEFAULT_STUDY_PATH)
    validate_parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    if args.command == "preflight":
        result = preflight(args.study)
        print(json.dumps(result, indent=2, sort_keys=True))
        return 0 if result["solve_admission"] == "ready" else 1
    if args.command == "topology-probe":
        result = generate_topology_probe(
            args.study, args.output, boundary_mode=args.boundary_mode
        )
        print(json.dumps(result, indent=2, sort_keys=True))
        return 0
    if args.command == "audit-topology-probe":
        study, _ = load_study(args.study)
        result = audit_mesh(
            args.mesh,
            study,
            study["topology_probe"],
            boundary_mode=args.boundary_mode,
        )
        print(json.dumps(result, indent=2, sort_keys=True))
        return 0
    if args.command == "solve-config":
        solve_run_config(args.study, args.config, args.output)
        return 0
    if args.command == "run":
        result = run_study(args.study, args.output_dir)
        print(
            f"{result['status']}: "
            f"{sum(gate['passed'] for gate in result['gates'])}/"
            f"{len(result['gates'])} gates"
        )
        return 0 if result["status"] == "accepted" else 1
    if args.command == "validate":
        result = validate_existing(args.study, args.output_dir)
        print(
            f"{result['status']}: "
            f"{sum(gate['passed'] for gate in result['gates'])}/"
            f"{len(result['gates'])} gates"
        )
        return 0 if result["status"] == "accepted" else 1
    raise AssertionError(f"unhandled command {args.command}")


if __name__ == "__main__":
    raise SystemExit(main())
