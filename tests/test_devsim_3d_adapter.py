from __future__ import annotations

import copy
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator

from physics_visualisations.devsim_3d_adapter import (
    DEVICE,
    LEVEL_MESH_SCHEMA_PATH,
    LEVEL_MESH_SCHEMA_URI,
    MESH_NAME,
    REGION,
    Symmetry3DContractError,
    create_solver_native_mesh,
    delete_device_and_mesh,
    extract_topology,
    load_3d_study,
    mesh_spec_for_level,
    topology_hash,
)
from physics_visualisations.gmsh_mesh_3d import parse_msh22
from physics_visualisations.io import load_json, write_json

ROOT = Path(__file__).resolve().parents[1]
STUDY_PATH = ROOT / "benchmarks" / "pn-junction-3d-symmetry-study-v0.json"
SOURCE_MESH = (
    ROOT
    / "runs"
    / "2026-07-16-pn-junction-3d-mesh-seam"
    / "pn-junction-3d-symmetry.msh"
)


def test_loader_content_addresses_dimensional_and_independent_evidence() -> None:
    study, study_hash, base, one_d, independent = load_3d_study(STUDY_PATH)
    assert study_hash == (
        "466e1be3a66519ba79fe6a90c2ad639a14c77c1a643e91dd6c88135735718722"
    )
    assert base["id"] == "pn-junction-1d-v0"
    assert one_d["validation"]["status"] == "accepted"
    assert independent["status"] == "accepted"
    assert len(independent["gates"]) == 149
    assert all(gate["passed"] for gate in independent["gates"])
    assert study["inputs"]["two_dimensional_reference"]["required_status"] == (
        "accepted"
    )


def test_independent_evidence_hash_mutation_fails_before_a_solve(
    tmp_path: Path,
) -> None:
    study = copy.deepcopy(load_json(STUDY_PATH))
    study["inputs"]["independent_reference"]["report_sha256"] = "0" * 64
    path = tmp_path / "mutated-study.json"
    write_json(path, study)
    with pytest.raises(Symmetry3DContractError, match="file hash mismatch"):
        load_3d_study(path)


def test_level_mesh_contract_counts_and_refinement_are_predeclared() -> None:
    study = load_json(STUDY_PATH)
    seam = load_json(ROOT / study["inputs"]["mesh_seam"]["spec_path"])
    expected = {
        "coarse": (6725, 25728, 269, 5, 5),
        "medium": (26313, 115776, 537, 7, 7),
        "fine": (86913, 411648, 1073, 9, 9),
    }
    spacings = []
    level_schema = load_json(LEVEL_MESH_SCHEMA_PATH)
    for level in study["mesh_levels"]:
        spec = mesh_spec_for_level(study, seam, level)
        Draft202012Validator(level_schema).validate(spec)
        assert spec["$schema"] == LEVEL_MESH_SCHEMA_URI
        assert spec["schema_version"] == "mesh-3d-level-spec/v0"
        assert spec["devsim_import_probe"]["region_name"] == REGION
        assert f"{level['y_nodes']} by {level['z_nodes']}" in spec["limitations"][3]
        acceptance = spec["acceptance"]
        assert (
            acceptance["node_count"],
            acceptance["tetrahedron_count"],
            acceptance["unique_x_count"],
            acceptance["unique_y_count"],
            acceptance["unique_z_count"],
        ) == expected[level["id"]]
        spacings.append(acceptance["junction_adjacent_spacing_m"])
    assert spacings[0] > spacings[1] > spacings[2]


def test_level_mesh_schema_drift_fails_before_meshing() -> None:
    study = load_json(STUDY_PATH)
    seam = copy.deepcopy(load_json(ROOT / study["inputs"]["mesh_seam"]["spec_path"]))
    seam["generator"]["undeclared_default"] = "must-not-pass"

    with pytest.raises(Symmetry3DContractError, match="schema violation.*generator"):
        mesh_spec_for_level(study, seam, study["mesh_levels"][0])


@pytest.mark.integration
def test_existing_import_tracer_maps_all_3d_associations_without_a_pde(
    tmp_path: Path,
) -> None:
    study = load_json(STUDY_PATH)
    mesh_spec = load_json(ROOT / study["inputs"]["mesh_seam"]["spec_path"])
    native = tmp_path / "native-cm.msh"
    create_solver_native_mesh(
        SOURCE_MESH,
        native,
        coordinate_factor=study["unit_boundary"]["coordinate_m_to_cm_factor"],
        tolerance_m=study["observable_definitions"]["coordinate_identity_tolerance_m"],
    )

    import devsim

    try:
        devsim.create_gmsh_mesh(mesh=MESH_NAME, file=str(native))
        devsim.add_gmsh_region(
            mesh=MESH_NAME,
            gmsh_name="Bulk",
            region=REGION,
            material="Si",
        )
        for gmsh_name, contact in (("Anode", "anode"), ("Cathode", "cathode")):
            devsim.add_gmsh_contact(
                mesh=MESH_NAME,
                gmsh_name=gmsh_name,
                region=REGION,
                name=contact,
                material="metal",
            )
        devsim.finalize_mesh(mesh=MESH_NAME)
        devsim.create_device(mesh=MESH_NAME, device=DEVICE)
        topology, mapping = extract_topology(
            devsim, parse_msh22(SOURCE_MESH), mesh_spec, study
        )
    finally:
        delete_device_and_mesh(devsim)

    assert len(topology["nodes"]) == 3225
    assert len(topology["edges"]) == 17592
    assert len(topology["tetrahedra"]) == 12288
    assert len(topology["element_edges"]) == 12288
    assert sum(len(value) for value in topology["element_edges"]) == 73728
    assert len(topology["surface_triangles"]) == 4160
    assert len(topology["interface_triangles"]) == 32
    assert len(mapping["source_index_by_internal"]) == 3225
    assert len(mapping["edge_position_by_index"]) == 17592
    assert {boundary["name"] for boundary in topology["boundaries"]} == {
        "Anode",
        "Cathode",
        "Junction",
        "Sidewalls",
    }
    assert all(
        boundary["topology_reference"] == "mesh.arrays.interface_triangles"
        for boundary in topology["boundaries"]
        if boundary["name"] == "Junction"
    )
    assert len(topology_hash(topology)) == 64
