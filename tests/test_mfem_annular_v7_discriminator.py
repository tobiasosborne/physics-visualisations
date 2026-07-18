from __future__ import annotations

import copy
import hashlib
import json
import math
import subprocess
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator
from jsonschema.exceptions import ValidationError

from physics_visualisations.io import load_json, sha256_json
from physics_visualisations.magnetics_oracle import compact_analytic_bz_t
from physics_visualisations.mfem_annular_v7_discriminator import (
    ADAPTER_SOURCE_PATH,
    CONTRACT_PATH,
    CONTRACT_SCHEMA_PATH,
    D0_CONTAINER_EXECUTABLE,
    D0_IMAGE_ID,
    D0_IMAGE_TAG,
    D0_REPORT_SCHEMA_PATH,
    D1_REPORT_SCHEMA_PATH,
    MFEM_IMAGE_ID,
    NATIVE_SCHEMA_PATH,
    V7DiscriminatorError,
    disk_averaged_biot_savart_bz_t,
    load_contract,
    preflight,
    run_d0_container,
    validate_d0_report,
    validate_d1_report,
    validate_native,
)


def _offsets() -> list[dict]:
    return [
        {
            "offset_m": offset,
            "direction": direction,
            "functional_value_si": 1.0,
            "relative_change": 0.0,
        }
        for offset in (1e-8, 1e-6, 1e-4)
        for direction in ("+x", "-x", "+y", "-y")
    ]


def _d0_report() -> dict:
    contract = load_contract()
    diagnostics = []
    for artifact_id in ("fine", "air-large"):
        for path_id in ("axis-z-0", "axis-z-0p1", "axis-z-0p2", "ampere-xz"):
            count = 512 if path_id == "ampere-xz" else 128
            diagnostics.append(
                {
                    "artifact_id": artifact_id,
                    "path_id": path_id,
                    "unit": "A" if path_id == "ampere-xz" else "T",
                    "functional_value_si": 1.0,
                    "samples": [
                        {
                            "sample_index": index,
                            "containing_element_id": index // 16,
                            "containing_element_diameter_m": 0.1,
                        }
                        for index in range(count)
                    ],
                    "unique_element_count": count // 16,
                    "offset_sensitivity": _offsets(),
                }
            )
    return {
        "$schema": "../../schemas/mfem-annular-v7-d0-report.schema.json",
        "schema_version": "mfem-annular-v7-d0-report/v1",
        "benchmark": {"id": contract["id"], "sha256": sha256_json(contract)},
        "producer": {
            "adapter_source_sha256": contract["execution"]["adapter_source"]["sha256"],
            "execution_mode": "host-executable",
            "image_tag": None,
            "image_id": None,
            "executable_path": "/tmp/mfem-annular-v7-discriminator",
            "executable_sha256": "1" * 64,
            "mfem_version": "4.9.0",
            "capability": "read-only-no-magnetostatic-solve",
        },
        "status": "diagnostic-only-no-acceptance",
        "artifacts": [
            {
                "id": artifact["id"],
                "mesh_sha256": artifact["mesh"]["sha256"],
                "h_sha256": artifact["h_grid_function"]["sha256"],
                "b_sha256": artifact["b_grid_function"]["sha256"],
                "metrics_sha256": artifact["metrics"]["sha256"],
            }
            for artifact in contract["d0_existing_artifact_audit"]["artifacts"]
        ],
        "path_diagnostics": diagnostics,
        "h_recovery": {
            "system": "M_H H = F_H(mu^-1 B)",
            "iterations": 10,
            "iteration_limit": 500,
            "exhausted": False,
            "reported_converged": True,
            "relative_residual": 1e-12,
        },
        "identity_audit": {
            "mesh_byte_identical": True,
            "h_byte_identical": True,
            "b_byte_identical": True,
            "metrics_byte_identical": True,
        },
        "operations": {
            "solve": False,
            "mesh_generation": False,
            "projection": False,
            "rescaling": False,
            "acceptance": False,
        },
    }


def _native_d0(artifact_id: str) -> dict:
    report = _d0_report()
    return {
        "schema_version": "mfem-annular-v7-native/v0",
        "mode": "d0-read-only",
        "artifact_id": artifact_id,
        "path_diagnostics": [
            {
                key: copy.deepcopy(value)
                for key, value in diagnostic.items()
                if key != "artifact_id"
            }
            for diagnostic in report["path_diagnostics"]
            if diagnostic["artifact_id"] == artifact_id
        ],
        "h_recovery": copy.deepcopy(report["h_recovery"]),
        "operations": {
            "solve": False,
            "mesh_generation": False,
            "projection": False,
            "rescaling": False,
        },
    }


def _d1_report() -> dict:
    contract = load_contract()
    thresholds = contract["acceptance"]["inherited_v6"]
    source = {
        "field": "discrete-curl-H",
        "association": "internal-face-flux",
        "basis": "Raviart-Thomas H(div)",
        "unit": "A",
        "area_unit": "m^2",
        "positive_normal": [0.0, 1.0, 0.0],
        "area_m2": 0.01,
        "cad_area_m2": 0.01,
        "area_relative_error": 0.0,
        "flux_a": 1.0,
        "quadrature_repeat_flux_a": 1.0,
        "quadrature_repeat_relative_change": 0.0,
        "expected_a": 1.0,
        "relative_error": 0.0,
        "rescaled": False,
    }
    disks = [
        {
            "id": disk["id"],
            "field": "magnetic-flux-density",
            "association": "internal-face-flux",
            "basis": "Raviart-Thomas H(div)",
            "unit": "T",
            "flux_unit": "Wb",
            "area_unit": "m^2",
            "center_m": disk["center_m"],
            "radius_m": disk["radius_m"],
            "positive_normal": [0.0, 0.0, 1.0],
            "flux_wb": 2e-6 * math.pi * disk["radius_m"] ** 2,
            "area_m2": math.pi * disk["radius_m"] ** 2,
            "area_relative_error": 0.0,
            "average_bz_t": 2e-6,
            "oracle_average_bz_t": 2e-6,
            "relative_error": 0.0,
            "rescaled": False,
        }
        for disk in contract["d1_conformal_flux_discriminator"]["observation_disks"]
    ]
    solver = {
        "reported_converged": True,
        "iterations": 17,
        "iteration_limit": 50,
        "final_relative_residual": 1e-12,
        "source_integral_relative_error": 1e-16,
        "source_callback_relative_error": 1e-16,
        "mesh_source_volume_relative_error": 1e-14,
        "source_rhs_gradient_compatibility": 1e-14,
        "mass_riesz_relative_residual": 1e-12,
        "clean_weak_divergence_relative_residual": 1e-14,
        "div_b_relative_l2": 1e-14,
    }
    recovery = {
        "system": "M_H H = F_H(mu^-1 B)",
        "iterations": 20,
        "iteration_limit": 500,
        "exhausted": False,
        "reported_converged": True,
        "relative_residual": 1e-12,
    }
    observations = [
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
        ("mesh-interface-count", 4.0, "==", 4.0),
        ("mesh-outer-boundary-count", 1.0, "==", 1.0),
        ("primary-reported-converged", 1.0, "==", 1.0),
        ("primary-iteration-limit", 17.0, "<=", 50.0),
        ("linear-residual", solver["final_relative_residual"], "<=", 1e-10),
        (
            "source-rhs-gradient-compatibility",
            solver["source_rhs_gradient_compatibility"],
            "<=",
            1e-10,
        ),
        ("mass-riesz-residual", solver["mass_riesz_relative_residual"], "<=", 1e-10),
        (
            "weak-divergence-J",
            solver["clean_weak_divergence_relative_residual"],
            "<=",
            1e-10,
        ),
        ("div-B", solver["div_b_relative_l2"], "<=", 1e-10),
        ("H-recovery-reported-converged", 1.0, "==", 1.0),
        ("H-recovery-not-exhausted", 0.0, "==", 0.0),
        ("H-recovery-residual", recovery["relative_residual"], "<=", 1e-10),
        ("ampere-conformal-flux", 0.0, "<=", 0.02),
        ("ampere-flux-quadrature-repeat", 0.0, "<=", 0.01),
        ("source-cross-section:cad-area", 0.0, "<=", 1e-12),
        ("disk-axis-z-0:cad-area", 0.0, "<=", 1e-12),
        ("disk-axis-z-0p1:cad-area", 0.0, "<=", 1e-12),
        ("disk-axis-z-0p2:cad-area", 0.0, "<=", 1e-12),
        ("disk-axis-z-0:disk-average-Bz", 0.0, "<=", 0.01),
        ("disk-axis-z-0p1:disk-average-Bz", 0.0, "<=", 0.01),
        ("disk-axis-z-0p2:disk-average-Bz", 0.0, "<=", 0.01),
    ]
    gates = [
        {
            "id": identifier,
            "observed": observed,
            "comparison": comparison,
            "threshold": threshold,
            "unit": "1",
            "passed": observed <= threshold
            if comparison == "<="
            else observed == threshold,
        }
        for identifier, observed, comparison, threshold in observations
    ]
    return {
        "$schema": "../../schemas/mfem-annular-v7-d1-report.schema.json",
        "schema_version": "mfem-annular-v7-d1-report/v0",
        "benchmark": {"id": contract["id"], "sha256": sha256_json(contract)},
        "producer": {
            "solver_image_id": MFEM_IMAGE_ID,
            "adapter_source_sha256": contract["execution"]["adapter_source"]["sha256"],
            "adapter_executable_sha256": "2" * 64,
            "mfem_version": "4.9.0",
            "mfem_commit": "d9d6526cc1749980a2ba1da16e2c1ca1e07d82ec",
        },
        "status": "d1-pass-proceed-to-convergence",
        "mesh": {
            "mesh_sha256": "3" * 64,
            "tetrahedra": 10,
            "source_interface_surface_count": 4,
            "outer_boundary_surface_count": 1,
            "conformal_surfaces": [
                {
                    "id": identifier,
                    "face_count": 4,
                    "unique_face_count": 4,
                    "all_faces_have_two_owners": True,
                    "internal_faces_in_boundary": False,
                    "adjacent_region": adjacent,
                    "orientation_dot_min": 1.0,
                }
                for identifier, adjacent in (
                    ("source-cross-section", "source-on-both-sides"),
                    ("disk-axis-z-0", "air-on-both-sides"),
                    ("disk-axis-z-0p1", "air-on-both-sides"),
                    ("disk-axis-z-0p2", "air-on-both-sides"),
                )
            ],
        },
        "solver": solver,
        "h_recovery": recovery,
        "source_section": source,
        "observation_disks": disks,
        "gates": gates,
        "operations": {
            "point_sampling": False,
            "line_sampling": False,
            "rescaling": False,
            "release_acceptance": False,
        },
    }


def test_contract_preflight_is_hash_bound_and_no_solve() -> None:
    contract = load_contract()
    result = preflight()
    assert result["status"] == "ready-to-inspect-container-native-d0"
    assert result["solver_run"] is False
    assert result["mesh_generated"] is False
    assert result["docker_inspected"] is False
    assert result["fine_air_large_byte_identical"] is True
    assert (
        contract["acceptance"]["inherited_v6"]
        == load_json(Path("benchmarks/mfem-annular-loop-v6.json"))["acceptance"]
    )
    assert set(contract["acceptance"]) == {
        "inherited_v6",
        "h_recovery_relative_residual",
    }
    assert contract["acceptance"]["h_recovery_relative_residual"] == 1e-10
    assert (
        contract["execution"]["adapter_source"]["sha256"]
        == __import__("hashlib").sha256(ADAPTER_SOURCE_PATH.read_bytes()).hexdigest()
    )
    assert contract["execution"]["d0_image_tag"] == D0_IMAGE_TAG
    assert contract["execution"]["d0_image_id"] == D0_IMAGE_ID
    assert contract["execution"]["d0_container_executable"] == (D0_CONTAINER_EXECUTABLE)
    adapter_source = ADAPTER_SOURCE_PATH.read_text(encoding="utf-8")
    assert "TeslaSolver" not in adapter_source
    assert ".Solve(" not in adapter_source
    assert "DiscreteLinearOperator" in adapter_source
    assert "GetFaceElements" in adapter_source
    assert "FindPoints" in adapter_source


def test_container_d0_is_identity_bound_and_uses_locked_down_mounts(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    calls: list[list[str]] = []
    executable_bytes = b"mock-elf-bytes-from-the-container"
    output_dir = tmp_path / "d0"
    description = {
        "adapter_contract": "mfem-annular-v7-read-only/v0",
        "mfem_version": "4.9.0",
        "scalar": "float64",
        "solve_capability": False,
        "mesh_generation_capability": False,
        "rescaling_capability": False,
    }

    def fake_run(command: list[str], **_kwargs: object) -> subprocess.CompletedProcess:
        calls.append(command)
        if command[:3] == ["docker", "image", "inspect"]:
            return subprocess.CompletedProcess(
                command, 0, stdout=json.dumps([{"Id": D0_IMAGE_ID}]), stderr=""
            )
        entrypoint = command[command.index("--entrypoint") + 1]
        if entrypoint == "/bin/cat":
            return subprocess.CompletedProcess(
                command, 0, stdout=executable_bytes, stderr=b""
            )
        if command[-2:] == ["--mode", "describe"]:
            return subprocess.CompletedProcess(
                command, 0, stdout=json.dumps(description), stderr=""
            )
        artifact_id = command[command.index("--artifact-id") + 1]
        native_name = Path(command[command.index("--output") + 1]).name
        (output_dir / native_name).write_text(
            json.dumps(_native_d0(artifact_id)), encoding="utf-8"
        )
        return subprocess.CompletedProcess(command, 0, stdout="ok\n", stderr="")

    monkeypatch.setattr(subprocess, "run", fake_run)
    report_path = run_d0_container(
        CONTRACT_PATH,
        D0_IMAGE_TAG,
        D0_IMAGE_ID,
        D0_CONTAINER_EXECUTABLE,
        output_dir,
    )
    report = load_json(report_path)
    validate_d0_report(report)
    assert report["producer"] == {
        "adapter_source_sha256": load_contract()["execution"]["adapter_source"][
            "sha256"
        ],
        "execution_mode": "container-image",
        "image_tag": D0_IMAGE_TAG,
        "image_id": D0_IMAGE_ID,
        "executable_path": D0_CONTAINER_EXECUTABLE,
        "executable_sha256": hashlib.sha256(executable_bytes).hexdigest(),
        "mfem_version": "4.9.0",
        "capability": "read-only-no-magnetostatic-solve",
    }
    assert calls[0] == ["docker", "image", "inspect", D0_IMAGE_TAG]
    run_commands = [command for command in calls if command[:2] == ["docker", "run"]]
    assert len(run_commands) == 4
    for command in run_commands:
        assert command[command.index("--network") + 1] == "none"
        assert "--read-only" in command
        assert D0_IMAGE_ID in command
        assert D0_IMAGE_TAG not in command
        mounts = [
            command[index + 1]
            for index, value in enumerate(command)
            if value == "--mount"
        ]
        assert any("dst=/repo,readonly" in mount for mount in mounts)
        assert any(
            "dst=/output" in mount and "readonly" not in mount for mount in mounts
        )
    d0_commands = [command for command in run_commands if "--artifact-id" in command]
    assert len(d0_commands) == 2
    for command in d0_commands:
        assert command[command.index("--mesh") + 1].startswith("/repo/")
        assert command[command.index("--h-grid-function") + 1].startswith("/repo/")
        assert command[command.index("--b-grid-function") + 1].startswith("/repo/")
        assert command[command.index("--output") + 1].startswith("/output/")


def test_container_d0_rejects_inspected_image_id_mismatch_before_output(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    calls: list[list[str]] = []

    def fake_run(command: list[str], **_kwargs: object) -> subprocess.CompletedProcess:
        calls.append(command)
        return subprocess.CompletedProcess(
            command,
            0,
            stdout=json.dumps([{"Id": "sha256:" + "0" * 64}]),
            stderr="",
        )

    monkeypatch.setattr(subprocess, "run", fake_run)
    output_dir = tmp_path / "must-not-exist"
    with pytest.raises(V7DiscriminatorError, match="image ID"):
        run_d0_container(
            CONTRACT_PATH,
            D0_IMAGE_TAG,
            D0_IMAGE_ID,
            D0_CONTAINER_EXECUTABLE,
            output_dir,
        )
    assert calls == [["docker", "image", "inspect", D0_IMAGE_TAG]]
    assert not output_dir.exists()


def test_contract_threshold_artifact_and_old_observable_mutations_fail(
    tmp_path: Path,
) -> None:
    contract = load_json(CONTRACT_PATH)
    contract["acceptance"]["inherited_v6"]["ampere_current_relative_error"] = 0.2
    path = tmp_path / "mutated.json"
    path.write_text(__import__("json").dumps(contract), encoding="utf-8")
    with pytest.raises(V7DiscriminatorError, match="schema violation|changed"):
        load_contract(path)

    contract = load_json(CONTRACT_PATH)
    contract["d0_existing_artifact_audit"]["artifacts"][0]["mesh"]["sha256"] = "0" * 64
    path.write_text(__import__("json").dumps(contract), encoding="utf-8")
    with pytest.raises(V7DiscriminatorError, match="SHA-256 changed"):
        load_contract(path)

    contract = load_json(CONTRACT_PATH)
    contract["d1_conformal_flux_discriminator"]["probes"] = []
    with pytest.raises(ValidationError):
        Draft202012Validator(load_json(CONTRACT_SCHEMA_PATH)).validate(contract)


def test_all_v7_schemas_are_strict_and_old_fields_are_inadmissible() -> None:
    for schema_path in (
        CONTRACT_SCHEMA_PATH,
        D0_REPORT_SCHEMA_PATH,
        D1_REPORT_SCHEMA_PATH,
        NATIVE_SCHEMA_PATH,
    ):
        Draft202012Validator.check_schema(load_json(schema_path))

    report = _d1_report()
    report["observation_disks"][0]["B_t"] = [0.0, 0.0, 1.0]
    with pytest.raises(ValidationError):
        Draft202012Validator(load_json(D1_REPORT_SCHEMA_PATH)).validate(report)

    native = {
        "schema_version": "mfem-annular-v7-native/v0",
        "mode": "d1-conformal-flux",
        "mesh": {"tetrahedra": 1, "conformal_surfaces": []},
        "h_recovery": {},
        "source_section": {},
        "observation_disks": [],
        "operations": {
            "solve": False,
            "mesh_generation": False,
            "projection": False,
            "rescaling": False,
        },
        "H_a_per_m": [1.0, 0.0, 0.0],
    }
    with pytest.raises(V7DiscriminatorError, match="schema violation"):
        validate_native(native)


def test_d0_report_recomputes_ownership_and_cannot_claim_acceptance() -> None:
    report = _d0_report()
    validate_d0_report(report)

    mutated = copy.deepcopy(report)
    mutated["path_diagnostics"][0]["unique_element_count"] += 1
    with pytest.raises(V7DiscriminatorError, match="unique-element"):
        validate_d0_report(mutated)

    mutated = copy.deepcopy(report)
    mutated["path_diagnostics"][0]["samples"][0]["containing_element_diameter_m"] = 0
    with pytest.raises(V7DiscriminatorError, match="schema violation"):
        validate_d0_report(mutated)

    mutated = copy.deepcopy(report)
    mutated["identity_audit"]["h_byte_identical"] = False
    with pytest.raises(V7DiscriminatorError, match="byte identity"):
        validate_d0_report(mutated)

    mutated = copy.deepcopy(report)
    mutated["artifacts"][0]["mesh_sha256"] = "0" * 64
    with pytest.raises(V7DiscriminatorError, match="artifact identity"):
        validate_d0_report(mutated)

    mutated = copy.deepcopy(report)
    mutated["status"] = "accepted"
    with pytest.raises(V7DiscriminatorError, match="schema violation"):
        validate_d0_report(mutated)

    mutated = copy.deepcopy(report)
    mutated["producer"]["image_id"] = D0_IMAGE_ID
    with pytest.raises(V7DiscriminatorError, match="schema violation"):
        validate_d0_report(mutated)


def test_d1_flux_report_and_topology_orientation_mutations(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(
        "physics_visualisations.mfem_annular_v7_discriminator."
        "disk_averaged_biot_savart_bz_t",
        lambda *_args, **_kwargs: 2e-6,
    )
    report = _d1_report()
    validate_d1_report(report)

    mutated = copy.deepcopy(report)
    mutated["mesh"]["conformal_surfaces"][1]["internal_faces_in_boundary"] = True
    with pytest.raises(V7DiscriminatorError, match="schema violation"):
        validate_d1_report(mutated)

    mutated = copy.deepcopy(report)
    mutated["mesh"]["conformal_surfaces"][1]["all_faces_have_two_owners"] = False
    with pytest.raises(V7DiscriminatorError, match="schema violation"):
        validate_d1_report(mutated)

    mutated = copy.deepcopy(report)
    mutated["mesh"]["conformal_surfaces"][1]["adjacent_region"] = "source-on-both-sides"
    with pytest.raises(V7DiscriminatorError, match="wrong owners"):
        validate_d1_report(mutated)

    mutated = copy.deepcopy(report)
    mutated["mesh"]["conformal_surfaces"][1]["orientation_dot_min"] = 0.0
    with pytest.raises(V7DiscriminatorError, match="schema violation"):
        validate_d1_report(mutated)

    mutated = copy.deepcopy(report)
    mutated["source_section"]["rescaled"] = True
    with pytest.raises(V7DiscriminatorError, match="schema violation"):
        validate_d1_report(mutated)


def test_d1_gate_status_and_recomputed_observable_mutations(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(
        "physics_visualisations.mfem_annular_v7_discriminator."
        "disk_averaged_biot_savart_bz_t",
        lambda *_args, **_kwargs: 2e-6,
    )
    report = _d1_report()
    report["source_section"]["flux_a"] = 0.9
    with pytest.raises(V7DiscriminatorError, match="relative error"):
        validate_d1_report(report)

    report = _d1_report()
    report["gates"][0]["threshold"] = 1.0
    with pytest.raises(V7DiscriminatorError, match="gate policy"):
        validate_d1_report(report)

    report = _d1_report()
    report["status"] = "d1-rejected"
    with pytest.raises(V7DiscriminatorError, match="status"):
        validate_d1_report(report)


def test_elliptic_disk_oracle_zero_radius_is_exact_v6_limit() -> None:
    contract = load_contract()
    v6 = load_json(Path("benchmarks/mfem-annular-loop-v6.json"))
    expected = compact_analytic_bz_t(
        v6["source"],
        permeability_h_per_m=v6["physics"]["permeability_h_per_m"],
        z_m=0.1,
        decimal_digits=80,
    )
    assert (
        disk_averaged_biot_savart_bz_t(contract, center_z_m=0.1, disk_radius_m=0.0)
        == expected
    )
    with pytest.raises(V7DiscriminatorError, match="nonnegative"):
        disk_averaged_biot_savart_bz_t(contract, center_z_m=0.1, disk_radius_m=-0.01)
    with pytest.raises(V7DiscriminatorError, match="reaches"):
        disk_averaged_biot_savart_bz_t(contract, center_z_m=0.1, disk_radius_m=0.2)
