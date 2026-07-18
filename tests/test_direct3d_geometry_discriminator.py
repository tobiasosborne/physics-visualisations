from __future__ import annotations

import math
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator

from physics_visualisations import direct3d_geometry_discriminator as discriminator
from physics_visualisations.devsim_3d_adapter import create_solver_native_mesh
from physics_visualisations.gmsh_mesh_3d import generate_gmsh_mesh
from physics_visualisations.io import load_json


def test_v2_contract_is_no_solve_and_binds_rejected_v1_evidence() -> None:
    contract, contract_hash = discriminator.load_contract(
        discriminator.DEFAULT_BENCHMARK
    )

    assert len(contract_hash) == 64
    assert contract["execution"]["pde_solve"] is False
    assert contract["retained_v1_evidence"]["required_decision"] == "stop"
    assert contract["precision_successor_policy"]["executed"] is False
    assert (
        contract["precision_successor_policy"]["double"]["potential"]["absolute_error"]
        == 1e-10
    )
    assert (
        contract["precision_successor_policy"]["extended"]["potential"][
            "absolute_error"
        ]
        == 1e-20
    )
    for level in contract["retained_v1_evidence"]["levels"]:
        assert level["outside_circumcenter_count"] * 3 == level["tetrahedron_count"]
        assert math.isclose(level["dual_to_physical_volume_ratio"], 4.0 / 3.0)


def test_right_tetrahedron_circumcentre_is_not_replaced_by_centroid() -> None:
    points = (
        (0.0, 0.0, 0.0),
        (1.0, 0.0, 0.0),
        (0.0, 1.0, 0.0),
        (0.0, 0.0, 1.0),
    )

    centre = discriminator._tetrahedron_circumcentre(points)
    barycentric = discriminator._tetrahedron_barycentric(points, centre)

    assert centre == (0.5, 0.5, 0.5)
    assert barycentric == pytest.approx((-0.5, 0.5, 0.5, 0.5))


def test_report_schema_requires_all_three_builtin_replay_comparisons() -> None:
    schema = load_json(discriminator.REPORT_SCHEMA)
    Draft202012Validator.check_schema(schema)
    required = set(schema["$defs"]["candidate"]["properties"]["dual"]["required"])
    dependency_required = set(schema["properties"]["dependencies"]["required"])

    assert {
        "edge_couple_builtin_replay_max_scaled_error",
        "edge_node_volume_builtin_replay_max_scaled_error",
        "node_volume_builtin_replay_max_scaled_error",
    } <= required
    assert {
        "discriminator_source_sha256",
        "gmsh_adapter_source_sha256",
        "devsim_mesh_adapter_source_sha256",
        "benchmark_schema_sha256",
        "report_schema_sha256",
    } <= dependency_required


@pytest.mark.integration
def test_left_tiny_candidate_is_rejected_before_any_pde_solve(
    tmp_path: Path,
) -> None:
    pytest.importorskip("gmsh")
    pytest.importorskip("devsim")
    contract, _ = discriminator.load_contract(discriminator.DEFAULT_BENCHMARK)
    source_path = tmp_path / "left.si.msh"
    native_path = tmp_path / "left.native-cm.msh"
    generate_gmsh_mesh(discriminator._candidate_spec(contract, "Left"), source_path)
    create_solver_native_mesh(
        source_path,
        native_path,
        contract["unit_boundary"]["coordinate_m_to_cm_factor"],
        contract["mesh"]["coordinate_identity_tolerance_m"],
    )

    candidate, _, _ = discriminator.audit_candidate(
        "Left", source_path, native_path, contract
    )

    assert candidate["status"] == "rejected"
    assert candidate["mesh"]["tetrahedron_count"] == 768
    assert candidate["topology"]["ownership_mismatch_count"] == 0
    assert candidate["circumcentres"]["outside_count"] == 256
    assert candidate["dual"]["dual_to_physical_volume_ratio"] == pytest.approx(
        4.0 / 3.0
    )
    assert (
        candidate["dual"]["edge_node_volume_builtin_replay_max_scaled_error"]
        <= contract["admission"]["builtin_replay_max_scaled_error"]
    )
    failed = {gate["name"] for gate in candidate["gates"] if not gate["passed"]}
    assert {
        "total-dual-volume",
        "x-flux-row-invariance",
        "normalized-coefficient-invariance",
        "quadratic-patch-row-invariance",
    } <= failed
    gate_names = {gate["name"] for gate in candidate["gates"]}
    assert not any("circumcentre" in gate_name for gate_name in gate_names)
    assert not any("automorphism" in gate_name for gate_name in gate_names)
