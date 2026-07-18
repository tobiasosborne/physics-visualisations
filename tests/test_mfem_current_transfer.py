from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path

import pytest

from physics_visualisations.io import load_json
from physics_visualisations.mfem_current_transfer import (
    INPUT_SCHEMA_PATH,
    MFEMCurrentTransferError,
    _process_evidence,
    build_mfem_transfer_argv,
    finalize_solver_observables,
    load_mfem_transfer_input,
)

ROOT = Path(__file__).resolve().parents[1]
CONTROL_PATH = (
    ROOT / "tests" / "fixtures" / "closed-circuit-mfem-transfer-preflight-control.json"
)


def _raw_sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _copy_control_root(tmp_path: Path) -> Path:
    files = [
        "benchmarks/pn-junction-closed-circuit-transfer-v0.json",
        "tests/fixtures/closed-circuit-synthetic-1a.json",
        "runs/2026-07-16-closed-circuit-mesh-seam-v1/mesh-manifest.json",
        "runs/2026-07-16-closed-circuit-mesh-seam-v1/closed-circuit-nominal.msh",
    ]
    for relative in files:
        target = tmp_path / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes((ROOT / relative).read_bytes())
    return tmp_path


def _write_mutation(tmp_path: Path, value: dict) -> Path:
    path = tmp_path / "mutated-input.json"
    path.write_text(json.dumps(value), encoding="utf-8")
    return path


def test_synthetic_manifest_is_hash_checked_no_physics_preflight_only():
    prepared = load_mfem_transfer_input(CONTROL_PATH)
    assert prepared.manifest["status"] == "preflight-control-only"
    assert prepared.manifest["activation_allowed"] is False
    assert prepared.source_admission is None
    assert not any(prepared.manifest["claims"].values())
    assert prepared.mesh_manifest["claim_level"] == "no-physics-topology-only"
    assert prepared.manifest_sha256 == _raw_sha256(CONTROL_PATH)
    assert prepared.manifest["transfer"]["project_owned_numerical_core"] is False
    assert prepared.manifest["transfer"]["rescaling_policy"] == (
        "forbidden-before-and-after-solve"
    )
    assert load_json(INPUT_SCHEMA_PATH)["title"].startswith("MFEM closed-circuit")


def test_control_can_emit_reader_preflight_but_cannot_emit_solve_command(
    tmp_path: Path,
):
    prepared = load_mfem_transfer_input(CONTROL_PATH)
    command = build_mfem_transfer_argv(
        prepared,
        executable=Path("/opt/mfem-v4.9/bin/mfem-current-transfer"),
        output_dir=tmp_path,
        preflight_only=True,
    )
    assert command[-1] == "--preflight-only"
    assert "--mesh" in command
    assert "--topology-sha256" in command
    assert "--source-state-chunk-sha256" in command
    assert "0" * 64 in command
    assert "--interface-forward-normals" in command
    metal_value = command[command.index("--metal-attributes") + 1]
    interface_value = command[command.index("--interface-attributes") + 1]
    normal_value = command[command.index("--interface-forward-normals") + 1]
    assert metal_value.split() == [str(value) for value in range(2, 13)]
    assert interface_value.split() == [str(value) for value in range(201, 213)]
    assert len(normal_value.split()) == 36
    assert command[command.index("--interface-attributes") - 1] == metal_value
    assert command[command.index("--interface-forward-normals") - 1] == interface_value
    with pytest.raises(MFEMCurrentTransferError, match="cannot solve"):
        build_mfem_transfer_argv(
            prepared,
            executable=Path("/opt/mfem-v4.9/bin/mfem-current-transfer"),
            output_dir=tmp_path,
            preflight_only=False,
        )
    with pytest.raises(MFEMCurrentTransferError, match="cannot be finalized"):
        finalize_solver_observables(prepared, output_dir=tmp_path)


@pytest.mark.parametrize(
    ("mutator", "message"),
    [
        (
            lambda value: value["mesh"]["artifact"].update({"sha256": "0" * 64}),
            "mesh hash mismatch",
        ),
        (
            lambda value: value["mesh"].update({"topology_sha256": "0" * 64}),
            "mesh topology hash changed",
        ),
        (
            lambda value: value["mesh"]["interface_physical_tags"].update(
                {"semiconductor-to-cathode-contact": 299}
            ),
            "interface physical-tag map changed",
        ),
        (
            lambda value: value["source"]["unit_policy"].update(
                {"current_density": "A/cm^2"}
            ),
            "schema violation",
        ),
        (
            lambda value: value["source"].update(
                {
                    "axis_current_density_a_per_m2": 2e12,
                    "cycle_current_a": 2.0,
                    "terminal_current_density_a_per_m2": {
                        "anode": 2e12,
                        "cathode": -2e12,
                        "unit": "A/m^2",
                    },
                }
            ),
            "synthetic control values changed",
        ),
        (
            lambda value: value["transfer"]["adapter_source"].update(
                {"sha256": "0" * 64}
            ),
            "adapter source hash mismatch",
        ),
    ],
)
def test_hash_unit_tag_current_and_adapter_mutations_fail(
    tmp_path: Path, mutator, message: str
):
    root = _copy_control_root(tmp_path)
    value = copy.deepcopy(load_json(CONTROL_PATH))
    mutator(value)
    path = _write_mutation(root, value)
    with pytest.raises(MFEMCurrentTransferError, match=message):
        load_mfem_transfer_input(path, root=root)


def test_synthetic_source_cannot_be_relabelled_as_solve_ready(tmp_path: Path):
    root = _copy_control_root(tmp_path)
    value = copy.deepcopy(load_json(CONTROL_PATH))
    value["status"] = "ready-to-solve"
    value["activation_allowed"] = True
    path = _write_mutation(root, value)
    with pytest.raises(MFEMCurrentTransferError, match="schema violation"):
        load_mfem_transfer_input(path, root=root)


def test_process_failure_evidence_hashes_both_logs(tmp_path: Path):
    stdout = tmp_path / "stdout.log"
    stderr = tmp_path / "stderr.log"
    stdout.write_text("bounded output\n", encoding="utf-8")
    stderr.write_text("deterministic failure\n", encoding="utf-8")
    evidence = _process_evidence(
        argv=["mfem-current-transfer", "--preflight-only"],
        returncode=17,
        timed_out=False,
        stdout_path=stdout,
        stderr_path=stderr,
    )
    assert evidence["status"] == "failed"
    assert evidence["returncode"] == 17
    assert evidence["stdout"]["sha256"] == _raw_sha256(stdout)
    assert evidence["stderr"]["sha256"] == _raw_sha256(stderr)
    assert evidence["thread_environment"] == {
        "OMP_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
    }
