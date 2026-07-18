from __future__ import annotations

import copy
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator
from jsonschema.exceptions import ValidationError

from physics_visualisations.io import load_json, sha256_bytes
from physics_visualisations.mfem_straight_conductor_mesh_d0 import (
    CONTRACT_SCHEMA_PATH,
    PROBE_SCHEMA_PATH,
    REPORT_SCHEMA_PATH,
    VALIDATION_SCHEMA_PATH,
    MeshD0Error,
    load_contract,
    preflight,
    strip_periodic_section,
)

ROOT = Path(__file__).resolve().parents[1]


def test_mesh_d0_contract_reopens_frozen_v1_and_is_no_solve() -> None:
    contract = load_contract()
    result = preflight()
    assert result["status"] == "ready-for-one-coarse-mesh-api-discriminator"
    assert result["configuration_count"] == 1
    assert result["field_created"] is False
    assert result["finite_element_form_created"] is False
    assert result["solve_performed"] is False
    assert result["tesla_execution_permitted"] is False
    assert contract["gmsh_options"]["Mesh.MinimumCirclePoints"] == 48
    assert contract["acceptance"]["current_disk_area_relative_error"] == 0.005
    assert contract["immutable_v1"]["benchmark"]["sha256"] == sha256_bytes(
        (ROOT / "benchmarks" / "mfem-straight-conductor-v1.json").read_bytes()
    )


def test_mesh_d0_schemas_and_probe_operation_mutation() -> None:
    for schema_path in (
        CONTRACT_SCHEMA_PATH,
        PROBE_SCHEMA_PATH,
        REPORT_SCHEMA_PATH,
        VALIDATION_SCHEMA_PATH,
    ):
        Draft202012Validator.check_schema(load_json(schema_path))
    probe = {
        "schema_version": "mfem-straight-conductor-mesh-api-probe/v0",
        "mode": "read-only-mesh-api",
        "mfem_version": "4.9.0",
        "raw_mesh": _mesh_summary({"1": 2, "2": 1}),
        "observation_surfaces": [_observation(str(index)) for index in range(8)],
        "periodic_mapping": {
            "translation_m": [0, 0, 0.4],
            "input_vertex_count": 8,
            "identified_vertex_count": 2,
        },
        "periodic_before_internal_removal": _mesh_summary({"1": 2, "2": 1}),
        "periodic_after_internal_removal": _mesh_summary({"1": 2}),
        "operations": {
            "mesh_load": True,
            "create_periodic_vertex_mapping": True,
            "make_periodic": True,
            "remove_internal_boundaries": True,
            "finite_element_form": False,
            "field": False,
            "solve": False,
        },
    }
    validator = Draft202012Validator(load_json(PROBE_SCHEMA_PATH))
    validator.validate(probe)
    mutated = copy.deepcopy(probe)
    mutated["operations"]["solve"] = True
    with pytest.raises(ValidationError):
        validator.validate(mutated)


def _mesh_summary(boundary_counts: dict[str, int]) -> dict:
    return {
        "dimension": 3,
        "space_dimension": 3,
        "vertices": 8,
        "elements": 4,
        "faces": 12,
        "boundary_elements": sum(boundary_counts.values()),
        "element_attribute_counts": {"1": 2, "2": 1, "3": 1},
        "boundary_attribute_counts": boundary_counts,
    }


def _observation(identifier: str) -> dict:
    return {
        "id": identifier,
        "face_count": 1,
        "two_owner_count": 1,
        "same_attribute_owner_count": 1,
        "boundary_element_count": 0,
        "owner_attributes": [1],
    }


def test_strip_periodic_section_changes_only_declared_metadata(
    tmp_path: Path,
) -> None:
    raw = tmp_path / "raw.msh"
    sanitized = tmp_path / "mesh.msh"
    raw.write_bytes(
        b"$MeshFormat\n2.2 0 8\n$EndMeshFormat\n"
        b"$Nodes\n1\n1 0 0 0\n$EndNodes\n"
        b"$Periodic\n1\n2 2 1\n0\n1\n1 1\n$EndPeriodic\n"
        b"$Elements\n0\n$EndElements\n"
    )
    result = strip_periodic_section(raw, sanitized)
    assert result["section_count"] == 1
    assert result["node_or_element_record_changed"] is False
    assert sanitized.read_bytes() == (
        b"$MeshFormat\n2.2 0 8\n$EndMeshFormat\n"
        b"$Nodes\n1\n1 0 0 0\n$EndNodes\n"
        b"$Elements\n0\n$EndElements\n"
    )
    with pytest.raises(MeshD0Error, match="expected one"):
        strip_periodic_section(sanitized, tmp_path / "again.msh")


def test_mesh_d0_probe_source_has_no_form_field_api() -> None:
    source = (
        ROOT / "magnetics" / "straight_conductor_v1_mesh_api_probe.cpp"
    ).read_text(encoding="utf-8")
    for forbidden in (
        "BilinearForm",
        "MixedBilinearForm",
        "LinearForm",
        "FiniteElementSpace",
        "GridFunction",
        "TeslaSolver",
    ):
        assert forbidden not in source
    assert "CreatePeriodicVertexMapping" in source
    assert "Mesh::MakePeriodic" in source
    assert "RemoveInternalBoundaries" in source


def test_accepted_mesh_d0_run_is_checksummed_and_bounded() -> None:
    run = ROOT / "runs" / "2026-07-16-mfem-straight-conductor-v1-mesh-d0"
    entries = {}
    for line in (run / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, relative = line.split("  ", 1)
        entries[relative] = digest
    assert set(entries) == {
        "README.md",
        "benchmark.json",
        "command.json",
        "gmsh.log",
        "mesh.gmsh-periodic.msh",
        "mesh.msh",
        "mesh-audit.json",
        "mfem-probe.json",
        "mfem-probe.stderr.log",
        "report.json",
        "validation-report.json",
    }
    for relative, expected in entries.items():
        assert sha256_bytes((run / relative).read_bytes()) == expected
    report = load_json(run / "report.json")
    validation = load_json(run / "validation-report.json")
    assert report["status"] == "accepted-mesh-api-d0"
    assert len(report["gates"]) == 89
    assert all(gate["passed"] for gate in report["gates"])
    assert report["successor_policy"] == {
        "eligible_for_exact_observer_successor": True,
        "field_or_form_successor_implemented": False,
        "tesla_execution_permitted": False,
    }
    assert report["operations"]["field_created"] is False
    assert report["operations"]["finite_element_form_created"] is False
    assert report["operations"]["solve_performed"] is False
    assert report["operations"]["tesla_executed"] is False
    assert validation["status"] == "accepted-independent-reopen"
    assert validation["gate_count"] == 89
    assert validation["checks"]["mfem_probe_rerun"] is True
    audit = load_json(run / "mesh-audit.json")
    assert audit["tetrahedron_count"] == 99637
    assert audit["connectivity"]["nonpositive_orientation_count"] == 0
    assert audit["periodic_nodes"]["matched_count"] == 1145
    assert all(
        observation["two_owner_mismatch_count"] == 0
        and observation["same_attribute_owner_mismatch_count"] == 0
        and observation["boundary_face_count"] == 0
        for observation in audit["observation_surfaces"]
    )
