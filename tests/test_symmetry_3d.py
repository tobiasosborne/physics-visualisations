from __future__ import annotations

import copy
import subprocess
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator, ValidationError

from physics_visualisations import devsim_3d_adapter, symmetry_3d
from physics_visualisations.devsim_3d_adapter import sha256_file
from physics_visualisations.io import load_json, write_json


def test_prepare_meshes_does_not_serialize_internal_parsed_mesh(
    tmp_path: Path, monkeypatch
) -> None:
    study = {
        "id": "pn-junction-3d-symmetry-study-v0",
        "schema_version": "benchmark-3d-symmetry-study/v0",
        "mesh_levels": [{"id": value} for value in ("coarse", "medium", "fine")],
        "unit_boundary": {"coordinate_m_to_cm_factor": 100.0},
        "observable_definitions": {"coordinate_identity_tolerance_m": 1e-15},
    }

    def generate_level_mesh(study, level, output_path):
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text("si mesh\n", encoding="utf-8")
        return (
            {"id": level["id"]},
            {
                "mesh": object(),
                "physical_groups": {
                    name: {
                        "dimension": 3 if name == "Bulk" else 2,
                        "tag": index,
                        "entity_tags": [index],
                        "element_count": 1,
                        "meaning": "test group",
                    }
                    for index, name in enumerate(
                        ("Bulk", "Anode", "Cathode", "Junction", "Sidewalls"),
                        start=1,
                    )
                },
                "metrics": {
                    "node_count": 4,
                    "triangle_count": 4,
                    "tetrahedron_count": 1,
                    "unique_x_count": 3,
                    "unique_y_count": 3,
                    "unique_z_count": 3,
                    "bounding_box_m": {
                        "x": [0.0, 1.0],
                        "y": [0.0, 1.0],
                        "z": [0.0, 1.0],
                    },
                    "junction_left_spacing_m": 0.1,
                    "junction_right_spacing_m": 0.1,
                    "junction_mean_spacing_m": 0.1,
                    "junction_spacing_asymmetry_relative": 0.0,
                    "minimum_signed_six_volume_m3": 0.1,
                    "maximum_signed_six_volume_m3": 0.1,
                },
                "topology_sha256": "1" * 64,
            },
            ["generated"],
        )

    def create_native(source, destination, factor, tolerance):
        destination.write_text("native mesh\n", encoding="utf-8")
        return sha256_file(destination)

    monkeypatch.setattr(symmetry_3d, "generate_level_mesh", generate_level_mesh)
    monkeypatch.setattr(symmetry_3d, "create_solver_native_mesh", create_native)

    manifest = symmetry_3d._prepare_meshes(study, tmp_path / "run")

    audit_path = tmp_path / "run" / "meshes" / "coarse.audit.json"
    audit = audit_path.read_text(encoding="utf-8")
    assert '"mesh"' not in audit
    assert manifest["levels"]["coarse"]["node_count"] == 4
    Draft202012Validator(load_json(symmetry_3d.LEVEL_AUDIT_SCHEMA_PATH)).validate(
        load_json(audit_path)
    )
    Draft202012Validator(load_json(symmetry_3d.MESH_MANIFEST_SCHEMA_PATH)).validate(
        manifest
    )


def test_mesh_preparation_failure_becomes_hashed_failed_screen_evidence(
    tmp_path: Path, monkeypatch
) -> None:
    study = _screen_study()
    study["execution"]["solver_process_timeout_s"] = 17
    study_path = tmp_path / "input-study.json"
    study_path.write_text("{}\n", encoding="utf-8")
    output_dir = tmp_path / "run"

    monkeypatch.setattr(
        symmetry_3d,
        "load_3d_study",
        lambda path: (study, "1" * 64, {}, {}, {"gates": []}),
    )
    monkeypatch.setattr(
        symmetry_3d,
        "_prepare_meshes",
        lambda *args: (_ for _ in ()).throw(TypeError("parsed mesh leaked")),
    )
    monkeypatch.setattr(symmetry_3d.platform, "platform", lambda: "test-platform")

    decision = symmetry_3d.build_study(study_path, output_dir, screen_only=True)

    assert decision["status"] == "failed"
    assert decision["full_sweep_permitted"] is False
    assert decision["gates"][0]["id"] == "mesh-preparation:completed"
    assert decision["gates"][0]["passed"] is False
    assert (
        "TypeError: parsed mesh leaked"
        in decision["summaries"]["mesh_preparation_error"]
    )
    log_path = output_dir / "logs" / "mesh-preparation.log"
    assert decision["summaries"]["log_sha256"] == sha256_file(log_path)
    assert "screen-decision.json" in (output_dir / "SHA256SUMS").read_text(
        encoding="utf-8"
    )
    Draft202012Validator(load_json(symmetry_3d.SCREEN_DECISION_SCHEMA_PATH)).validate(
        decision
    )
    assert symmetry_3d._validate_existing(study_path, output_dir) == decision

    original_log = log_path.read_bytes()
    log_path.write_bytes(original_log + b"tampered\n")
    with pytest.raises(
        symmetry_3d.Symmetry3DContractError, match="SHA256SUMS mismatch"
    ):
        symmetry_3d._validate_existing(study_path, output_dir)
    log_path.write_bytes(original_log)

    unlisted = output_dir / "unlisted.txt"
    unlisted.write_text("not declared\n", encoding="utf-8")
    with pytest.raises(symmetry_3d.Symmetry3DContractError, match="inventory mismatch"):
        symmetry_3d._validate_existing(study_path, output_dir)
    unlisted.unlink()

    mutated = copy.deepcopy(decision)
    mutated["status"] = "passed"
    write_json(output_dir / "screen-decision.json", mutated)
    symmetry_3d._write_sha256s(output_dir)
    with pytest.raises(symmetry_3d.Symmetry3DContractError, match="schema violation"):
        symmetry_3d._validate_existing(study_path, output_dir)


def _screen_study() -> dict:
    return {
        "id": "pn-junction-3d-symmetry-study-v0",
        "schema_version": "benchmark-3d-symmetry-study/v0",
        "mesh_levels": [{"id": value} for value in ("coarse", "medium", "fine")],
        "state_policy": {
            "screen_state_ids": ["equilibrium", "forward-0p1V"],
        },
        "controls": [
            {
                "id": "fine-extended-tight",
                "mesh_level": "fine",
                "state_ids": ["equilibrium", "forward-0p1V"],
                "precision": "extended",
                "solver_tolerance": "tight",
            },
            {
                "id": "fine-double-control",
                "mesh_level": "fine",
                "state_ids": ["equilibrium", "forward-0p1V"],
                "precision": "double",
                "solver_tolerance": "baseline",
            },
        ],
        "execution": {"solver_process_timeout_s": 17},
    }


def test_v1_is_hash_distinct_and_scientifically_identical_to_v0() -> None:
    predecessor = load_json(
        devsim_3d_adapter.ROOT / "benchmarks" / "pn-junction-3d-symmetry-study-v0.json"
    )
    successor = load_json(symmetry_3d.DEFAULT_STUDY_PATH)
    Draft202012Validator(load_json(devsim_3d_adapter.STUDY_V1_SCHEMA_PATH)).validate(
        successor
    )

    permitted_changes = {"$schema", "schema_version", "id", "execution"}
    predecessor_science = {
        key: value for key, value in predecessor.items() if key not in permitted_changes
    }
    successor_science = {
        key: value for key, value in successor.items() if key not in permitted_changes
    }
    assert successor_science == predecessor_science
    assert symmetry_3d.sha256_json(predecessor) == (
        "466e1be3a66519ba79fe6a90c2ad639a14c77c1a643e91dd6c88135735718722"
    )
    assert symmetry_3d.sha256_json(successor) == (
        "c6a653df6cccfa427c4aaa1537b0a214297f2a192416aac7c59b5456ee1a1460"
    )
    assert successor["execution"]["process_timeouts_s"] == {
        "screen": 3600,
        "full": 28800,
    }

    changed_threshold = copy.deepcopy(successor)
    changed_threshold["acceptance"]["terminal_balance_relative_error"] = 2e-6
    with pytest.raises(
        symmetry_3d.Symmetry3DContractError,
        match="frozen scientific or field-delivery policy",
    ):
        devsim_3d_adapter._validate_study_schema_and_successor(changed_threshold)

    changed_policy = copy.deepcopy(successor)
    changed_policy["execution"]["process_timeouts_s"]["screen"] = 3599
    with pytest.raises(ValidationError):
        devsim_3d_adapter._validate_study_schema_and_successor(changed_policy)


def test_v1_process_timeout_classes_are_selected_and_mutations_rejected(
    tmp_path: Path, monkeypatch
) -> None:
    study = load_json(symmetry_3d.DEFAULT_STUDY_PATH)
    observed_timeouts: list[int] = []

    def complete(command, **kwargs):
        observed_timeouts.append(kwargs["timeout"])
        output_path = Path(command[command.index("--output") + 1])
        write_json(output_path, {"id": "synthetic"})
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr(symmetry_3d.subprocess, "run", complete)
    screen_config = symmetry_3d._screen_configs(study)[0]
    _, screen = symmetry_3d._run_level_process(
        symmetry_3d.DEFAULT_STUDY_PATH,
        study,
        tmp_path / "screen",
        screen_config,
        timeout_class="screen",
    )
    full_config = {
        "id": "primary-fine-full",
        "mesh_level": "fine",
        "state_ids": study["state_policy"]["accepted_state_ids"],
        "precision": "extended",
        "solver_tolerance": "baseline",
        "emit_bundle": False,
    }
    _, full = symmetry_3d._run_level_process(
        symmetry_3d.DEFAULT_STUDY_PATH,
        study,
        tmp_path / "full",
        full_config,
        timeout_class="full",
    )

    assert observed_timeouts == [3600, 28800]
    assert (screen["timeout_class"], screen["timeout_s"]) == ("screen", 3600)
    assert (full["timeout_class"], full["timeout_s"]) == ("full", 28800)
    symmetry_3d._assert_process_execution_policy(study, screen, "screen")
    symmetry_3d._assert_process_execution_policy(study, full, "full")

    wrong_timeout = copy.deepcopy(screen)
    wrong_timeout["timeout_s"] = 3599
    with pytest.raises(
        symmetry_3d.Symmetry3DContractError, match="screen timeout changed"
    ):
        symmetry_3d._assert_process_execution_policy(study, wrong_timeout, "screen")
    wrong_class = copy.deepcopy(full)
    wrong_class["timeout_class"] = "screen"
    with pytest.raises(
        symmetry_3d.Symmetry3DContractError, match="timeout class changed"
    ):
        symmetry_3d._assert_process_execution_policy(study, wrong_class, "full")


@pytest.mark.parametrize(
    ("failure_mode", "expected_outcome"),
    [("timeout", "timeout"), ("nonzero", "nonzero-exit")],
)
def test_v1_full_process_failure_writes_rejected_nonrenderable_report(
    tmp_path: Path, monkeypatch, failure_mode: str, expected_outcome: str
) -> None:
    study = load_json(symmetry_3d.DEFAULT_STUDY_PATH)
    study_hash = symmetry_3d.sha256_json(study)
    output_dir = tmp_path / "run"
    manifest_path = output_dir / "mesh-manifest.json"

    monkeypatch.setattr(
        symmetry_3d,
        "load_3d_study",
        lambda path: (study, study_hash, {}, {}, {"gates": []}),
    )
    monkeypatch.setattr(
        symmetry_3d,
        "_prepare_meshes",
        lambda *args: write_json(manifest_path, {"synthetic": True}),
    )
    monkeypatch.setattr(
        symmetry_3d,
        "analyze_screen",
        lambda *args: (
            [symmetry_3d._gate("synthetic-screen", 1.0, 1.0, "==", "boolean")],
            {"synthetic": "passed"},
        ),
    )

    def complete_screen_then_timeout_full(command, **kwargs):
        config = load_json(Path(command[command.index("--config") + 1]))
        if config["id"] == "primary-fine-full":
            index_path = output_dir / "field-bundle" / "field-bundle-index.json"
            write_json(index_path, {"validation": {"status": "accepted"}})
            if failure_mode == "timeout":
                raise subprocess.TimeoutExpired(command, timeout=kwargs["timeout"])
            return subprocess.CompletedProcess(command, 3)
        output_path = Path(command[command.index("--output") + 1])
        write_json(output_path, {"id": config["id"]})
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr(
        symmetry_3d.subprocess, "run", complete_screen_then_timeout_full
    )
    monkeypatch.setattr(symmetry_3d.platform, "platform", lambda: "test-platform")
    report = symmetry_3d.build_study(
        symmetry_3d.DEFAULT_STUDY_PATH,
        output_dir,
        screen_only=False,
    )

    assert report["status"] == "rejected"
    assert report["phase"] == "full"
    assert report["gates"][-1]["id"] == ("full-process:primary-fine-full:completed")
    assert report["gates"][-1]["passed"] is False
    full_process = report["summaries"]["processes"][-1]
    assert all(
        (process["timeout_class"], process["timeout_s"]) == ("screen", 3600)
        for process in report["summaries"]["processes"][:-1]
    )
    assert full_process["outcome"] == expected_outcome
    assert (full_process["timeout_class"], full_process["timeout_s"]) == (
        "full",
        28800,
    )
    disposition = report["summaries"]["failed_full_bundle"]
    assert disposition["canonical_index_removed"] is True
    assert disposition["accepted_or_renderable_index_present"] is False
    assert not (output_dir / disposition["canonical_index_path"]).exists()
    checksum = (output_dir / "SHA256SUMS").read_text(encoding="utf-8")
    assert "validation-report.json" in checksum
    assert "README.md" in checksum
    Draft202012Validator(load_json(symmetry_3d.REPORT_V1_SCHEMA_PATH)).validate(report)
    monkeypatch.setattr(symmetry_3d, "_validate_mesh_evidence", lambda *args: {})
    assert (
        symmetry_3d._validate_existing(symmetry_3d.DEFAULT_STUDY_PATH, output_dir)
        == report
    )

    mutated_report = copy.deepcopy(report)
    mutated_report["summaries"]["processes"][-1]["timeout_s"] = 28799
    write_json(output_dir / "validation-report.json", mutated_report)
    symmetry_3d._write_sha256s(output_dir)
    with pytest.raises(
        symmetry_3d.Symmetry3DContractError, match="full timeout changed"
    ):
        symmetry_3d._validate_existing(symmetry_3d.DEFAULT_STUDY_PATH, output_dir)


def test_nonzero_screen_lane_writes_deterministic_failed_decision(
    tmp_path: Path, monkeypatch
) -> None:
    study = _screen_study()
    study_path = tmp_path / "input-study.json"
    study_path.write_text("{}\n", encoding="utf-8")
    output_dir = tmp_path / "run"

    monkeypatch.setattr(
        symmetry_3d,
        "load_3d_study",
        lambda path: (study, "1" * 64, {}, {}, {"gates": []}),
    )
    monkeypatch.setattr(
        symmetry_3d,
        "_prepare_meshes",
        lambda *args: write_json(output_dir / "mesh-manifest.json", {}),
    )
    monkeypatch.setattr(symmetry_3d.platform, "platform", lambda: "test-platform")
    monkeypatch.setattr(
        symmetry_3d.subprocess,
        "run",
        lambda *args, **kwargs: subprocess.CompletedProcess(args[0], 137),
    )

    decision = symmetry_3d.build_study(study_path, output_dir, screen_only=True)

    assert decision["status"] == "failed"
    assert decision["full_sweep_permitted"] is False
    assert len(decision["processes"]) == 5
    assert decision["processes"][0]["outcome"] == "resource-terminated"
    assert decision["processes"][0]["possible_oom_or_forced_termination"] is True
    assert all(not process["completed"] for process in decision["processes"])
    assert all(process["log_sha256"] for process in decision["processes"])
    assert all(process["outcome"] == "skipped" for process in decision["processes"][1:])
    assert decision["double_control"]["status"] == ("failed-acceptance-gating-control")
    assert (output_dir / "screen-decision.json").is_file()
    assert (output_dir / "environment.json").is_file()
    checksum = (output_dir / "SHA256SUMS").read_text(encoding="utf-8")
    assert "screen-decision.json" in checksum
    assert "environment.json" in checksum
    for process in decision["processes"]:
        log_path = output_dir / "logs" / f"{process['id']}.log"
        assert process["log_sha256"] == sha256_file(log_path)


def test_timeout_screen_lane_is_captured_with_a_hashed_log(
    tmp_path: Path, monkeypatch
) -> None:
    study = _screen_study()
    config = {
        "id": "primary-fine",
        "mesh_level": "fine",
        "state_ids": ["equilibrium", "forward-0p1V"],
        "precision": "extended",
        "solver_tolerance": "baseline",
        "emit_bundle": False,
    }

    def timeout(*args, **kwargs):
        raise subprocess.TimeoutExpired(args[0], timeout=17)

    monkeypatch.setattr(symmetry_3d.subprocess, "run", timeout)
    result, metadata = symmetry_3d._run_level_process(
        tmp_path / "study.json", study, tmp_path / "run", config
    )

    assert result is None
    assert metadata["outcome"] == "timeout"
    assert metadata["completed"] is False
    assert metadata["return_code"] is None
    log_path = tmp_path / "run" / "logs" / "primary-fine.log"
    assert "timeout after 17s" in log_path.read_text(encoding="utf-8")
    assert metadata["log_sha256"] == sha256_file(log_path)


def test_screen_metric_tamper_fails_independent_recomputation(
    tmp_path: Path, monkeypatch
) -> None:
    study = _screen_study()
    study_hash = "2" * 64
    study_path = tmp_path / "study.json"
    study_path.write_text("{}\n", encoding="utf-8")
    output_dir = tmp_path / "run"
    manifest_path = output_dir / "mesh-manifest.json"
    write_json(manifest_path, {"test": True})

    def complete(command, **kwargs):
        config_path = Path(command[command.index("--config") + 1])
        output_path = Path(command[command.index("--output") + 1])
        write_json(output_path, {"id": load_json(config_path)["id"]})
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr(symmetry_3d.subprocess, "run", complete)
    processes = []
    for config in symmetry_3d._screen_configs(study):
        _, metadata = symmetry_3d._run_level_process(
            study_path, study, output_dir, config
        )
        processes.append(metadata)
    scientific_gate = symmetry_3d._gate(
        "synthetic-scientific-metric", 0.5, 1.0, "<=", "relative"
    )
    scientific_summaries = {"synthetic_metric": 0.5}
    monkeypatch.setattr(
        symmetry_3d,
        "analyze_screen",
        lambda *args: ([scientific_gate], copy.deepcopy(scientific_summaries)),
    )
    monkeypatch.setattr(
        symmetry_3d,
        "load_3d_study",
        lambda path: (study, study_hash, {}, {}, {"gates": []}),
    )
    monkeypatch.setattr(symmetry_3d, "_validate_mesh_evidence", lambda *args: {})
    process_gates = [
        symmetry_3d._gate(
            f"screen-process:{process['id']}:completed",
            1.0,
            1.0,
            "==",
            "boolean",
        )
        for process in processes
    ]
    summaries = {
        **scientific_summaries,
        "processes": processes,
        "scientific_evaluation": "completed",
    }
    decision = {
        "$schema": symmetry_3d.SCREEN_DECISION_SCHEMA_URI,
        "schema_version": "screen-decision-3d-symmetry/v0",
        "phase": "screen",
        "status": "passed",
        "study_id": study["id"],
        "study_sha256": study_hash,
        "mesh_manifest": {
            "path": "mesh-manifest.json",
            "sha256": sha256_file(manifest_path),
        },
        "gates": [*process_gates, scientific_gate],
        "summaries": summaries,
        "processes": processes,
        "double_control": {
            "status": "completed",
            "process_id": "fine-double-control",
            "output_sha256": processes[-1]["output_sha256"],
        },
        "full_sweep_permitted": True,
    }
    decision_path = output_dir / "screen-decision.json"
    symmetry_3d._write_screen_decision(decision_path, decision)
    symmetry_3d._write_sha256s(output_dir)
    assert symmetry_3d._validate_existing(study_path, output_dir) == decision

    decision["summaries"]["synthetic_metric"] = 0.25
    symmetry_3d._write_screen_decision(decision_path, decision)
    symmetry_3d._write_sha256s(output_dir)
    with pytest.raises(
        symmetry_3d.Symmetry3DContractError,
        match="differs from independently recomputed evidence",
    ):
        symmetry_3d._validate_existing(study_path, output_dir)
