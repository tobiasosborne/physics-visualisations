from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator

from physics_visualisations.current_transfer_mesh import (
    MANIFEST_SCHEMA_PATH,
    SPEC_SCHEMA_PATH,
    ClosedCircuitMeshError,
    audit_closed_circuit_mesh,
    build_closed_circuit_mesh_run,
    load_closed_circuit_mesh_spec,
)
from physics_visualisations.io import load_json

ROOT = Path(__file__).resolve().parents[1]
SPEC_PATH = ROOT / "benchmarks" / "pn-junction-closed-circuit-mesh-v0.json"


@pytest.fixture(scope="module")
def mesh_inputs() -> tuple[dict, dict]:
    spec, contract, _ = load_closed_circuit_mesh_spec(SPEC_PATH)
    return spec, contract


@pytest.fixture(scope="module")
def nominal_run(tmp_path_factory: pytest.TempPathFactory) -> Path:
    output = tmp_path_factory.mktemp("closed-circuit-nominal-mesh")
    build_closed_circuit_mesh_run(SPEC_PATH, output, domain_id="nominal")
    return output


def _raw_sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_mesh_spec_is_schema_valid_content_addressed_and_topology_only(
    mesh_inputs: tuple[dict, dict],
):
    spec, contract = mesh_inputs
    Draft202012Validator(load_json(SPEC_SCHEMA_PATH)).validate(spec)
    contract_path = ROOT / spec["geometry_contract"]["path"]
    assert spec["geometry_contract"]["sha256"] == _raw_sha256(contract_path)
    assert contract["id"] == "pn-junction-closed-circuit-transfer-v0"
    assert spec["export_boundary"] == {
        "consumer": "MFEM Gmsh mesh reader",
        "consumer_version": "4.9",
        "format": "MSH",
        "version": "2.2",
        "encoding": "ascii",
        "save_all": False,
        "coordinate_unit": "m",
        "native_coordinate_interpretation": "numeric coordinates are metres",
        "project_m_to_native_factor": 1.0,
        "internal_interface_triangles": (
            "retained as named physical surfaces for topology audit"
        ),
        "solver_import_probe_performed": False,
    }


@pytest.mark.integration
def test_nominal_mesh_has_exact_groups_positive_tetrahedra_and_shared_interfaces(
    nominal_run: Path, mesh_inputs: tuple[dict, dict]
):
    spec, contract = mesh_inputs
    audit = audit_closed_circuit_mesh(
        nominal_run / "closed-circuit-nominal.msh",
        spec,
        contract,
        domain_id="nominal",
    )
    assert len(audit["physical_groups"]) == 27
    assert audit["topology"] == {
        "conductor_volume_count": 12,
        "air_volume_count": 1,
        "interface_count": 12,
        "all_material_and_boundary_faces_classified": True,
        "internal_interface_triangles_are_shared_tetrahedron_faces": True,
        "current_field_generated": False,
        "magnetic_field_generated": False,
    }
    assert audit["metrics"]["node_count"] == 4462
    assert audit["metrics"]["tetrahedron_count"] == 25086
    assert audit["metrics"]["minimum_signed_six_volume_m3"] > 0.0
    assert audit["metrics"]["bounding_box_m"] == {
        "x": [-25e-6, 29e-6],
        "y": [-27e-6, 21e-6],
        "z": [-21e-6, 21e-6],
    }
    assert [entry["id"] for entry in audit["interface_audit"]] == [
        interface["id"] for interface in contract["topology"]["interfaces"]
    ]
    assert all(
        entry["tetrahedron_owners_per_triangle"] == 2
        and entry["relative_area_error"] <= 1e-10
        for entry in audit["interface_audit"]
    )


@pytest.mark.integration
def test_raw_msh_and_topology_hash_are_deterministic(tmp_path: Path, nominal_run: Path):
    second = tmp_path / "second"
    manifest = build_closed_circuit_mesh_run(SPEC_PATH, second, domain_id="nominal")
    first_mesh = nominal_run / "closed-circuit-nominal.msh"
    second_mesh = second / "closed-circuit-nominal.msh"
    assert first_mesh.read_bytes() == second_mesh.read_bytes()
    first_manifest = load_json(nominal_run / "mesh-manifest.json")
    assert manifest["hashes"]["msh_sha256"] == first_manifest["hashes"]["msh_sha256"]
    assert (
        manifest["hashes"]["topology_sha256"]
        == first_manifest["hashes"]["topology_sha256"]
    )
    assert manifest["metrics"] == first_manifest["metrics"]


@pytest.mark.integration
def test_same_adapter_supports_the_frozen_large_air_domain(
    tmp_path: Path, mesh_inputs: tuple[dict, dict]
):
    spec, contract = mesh_inputs
    output = tmp_path / "large"
    manifest = build_closed_circuit_mesh_run(SPEC_PATH, output, domain_id="large")
    assert manifest["domain"] == {
        "id": "large",
        "bounds_m": {
            "min_m": [-40e-6, -42e-6, -36e-6],
            "max_m": [44e-6, 36e-6, 36e-6],
        },
    }
    audit = audit_closed_circuit_mesh(
        output / "closed-circuit-large.msh",
        spec,
        contract,
        domain_id="large",
    )
    assert audit["metrics"]["node_count"] == 10520
    assert audit["metrics"]["tetrahedron_count"] == 59598
    assert audit["topology"]["interface_count"] == 12


@pytest.mark.integration
def test_manifest_hashes_and_schema_cannot_claim_any_physics(nominal_run: Path):
    manifest = load_json(nominal_run / "mesh-manifest.json")
    Draft202012Validator(load_json(MANIFEST_SCHEMA_PATH)).validate(manifest)
    assert manifest["status"] == "topology-compatible"
    assert manifest["claim_level"] == "no-physics-topology-only"
    assert not any(manifest["claims"].values())
    assert manifest["export_boundary"]["solver_import_probe_performed"] is False
    assert manifest["hashes"]["msh_sha256"] == _raw_sha256(
        nominal_run / "closed-circuit-nominal.msh"
    )
    assert manifest["hashes"]["project_source_sha256"] == {
        name: _raw_sha256(ROOT / "src" / "physics_visualisations" / name)
        for name in (
            "current_transfer.py",
            "current_transfer_mesh.py",
            "gmsh_mesh_3d.py",
            "io.py",
        )
    }
    assert (
        manifest["hashes"]["adapter_sha256"]
        == manifest["hashes"]["project_source_sha256"]["current_transfer_mesh.py"]
    )
    for line in (nominal_run / "SHA256SUMS").read_text().splitlines():
        expected, filename = line.split("  ", 1)
        assert _raw_sha256(nominal_run / filename) == expected


@pytest.mark.integration
def test_format_group_interface_orientation_and_coordinate_mutations_fail(
    tmp_path: Path, nominal_run: Path, mesh_inputs: tuple[dict, dict]
):
    spec, contract = mesh_inputs
    original_path = nominal_run / "closed-circuit-nominal.msh"
    original = original_path.read_text(encoding="utf-8")

    format_path = tmp_path / "format-4.1.msh"
    format_path.write_text(original.replace("2.2 0 8", "4.1 0 8", 1))
    with pytest.raises(ClosedCircuitMeshError, match=r"requires ASCII MSH 2\.2"):
        audit_closed_circuit_mesh(format_path, spec, contract, domain_id="nominal")

    group_path = tmp_path / "misnamed-interface.msh"
    group_path.write_text(
        original.replace(
            '"cc_interface_anode_contact_to_semiconductor"',
            '"cc_interface_wrong"',
            1,
        )
    )
    with pytest.raises(ClosedCircuitMeshError, match="physical-group identity"):
        audit_closed_circuit_mesh(group_path, spec, contract, domain_id="nominal")

    lines = original.splitlines()
    element_start = lines.index("$Elements") + 2
    interface_mutated = list(lines)
    for index in range(element_start, len(interface_mutated)):
        values = interface_mutated[index].split()
        if len(values) > 7 and values[1] == "2" and values[3] == "201":
            values[-1] = "1" if values[-1] != "1" else "2"
            interface_mutated[index] = " ".join(values)
            break
    interface_path = tmp_path / "broken-interface-face.msh"
    interface_path.write_text("\n".join(interface_mutated) + "\n")
    with pytest.raises(ClosedCircuitMeshError, match="not a face"):
        audit_closed_circuit_mesh(interface_path, spec, contract, domain_id="nominal")

    nonmanifold_mutated = list(lines)
    element_count_index = nonmanifold_mutated.index("$Elements") + 1
    element_end = nonmanifold_mutated.index("$EndElements")
    tetrahedron_line = next(
        line
        for line in nonmanifold_mutated[element_start:element_end]
        if line.split()[1] == "4"
    )
    maximum_element_tag = max(
        int(line.split()[0]) for line in nonmanifold_mutated[element_start:element_end]
    )
    duplicate = tetrahedron_line.split()
    duplicate[0] = str(maximum_element_tag + 1)
    nonmanifold_mutated.insert(element_end, " ".join(duplicate))
    nonmanifold_mutated[element_count_index] = str(
        int(nonmanifold_mutated[element_count_index]) + 1
    )
    nonmanifold_path = tmp_path / "nonmanifold-duplicate-tet.msh"
    nonmanifold_path.write_text("\n".join(nonmanifold_mutated) + "\n")
    with pytest.raises(ClosedCircuitMeshError, match="nonmanifold"):
        audit_closed_circuit_mesh(nonmanifold_path, spec, contract, domain_id="nominal")

    orientation_mutated = list(lines)
    for index in range(element_start, len(orientation_mutated)):
        values = orientation_mutated[index].split()
        if len(values) > 8 and values[1] == "4":
            values[-1], values[-2] = values[-2], values[-1]
            orientation_mutated[index] = " ".join(values)
            break
    orientation_path = tmp_path / "reversed-tet.msh"
    orientation_path.write_text("\n".join(orientation_mutated) + "\n")
    with pytest.raises(ClosedCircuitMeshError, match="orientation/Jacobian"):
        audit_closed_circuit_mesh(orientation_path, spec, contract, domain_id="nominal")

    node_mutated = list(lines)
    node_start = node_mutated.index("$Nodes") + 2
    values = node_mutated[node_start].split()
    values[1] = str(float(values[1]) + 1e-7)
    node_mutated[node_start] = " ".join(values)
    coordinate_path = tmp_path / "wrong-coordinate.msh"
    coordinate_path.write_text("\n".join(node_mutated) + "\n")
    with pytest.raises(ClosedCircuitMeshError):
        audit_closed_circuit_mesh(coordinate_path, spec, contract, domain_id="nominal")


def test_geometry_hash_and_acceptance_policy_mutations_fail(tmp_path: Path):
    original = load_json(SPEC_PATH)
    wrong_hash = copy.deepcopy(original)
    wrong_hash["geometry_contract"]["sha256"] = "0" * 64
    wrong_hash_path = tmp_path / "wrong-hash.json"
    wrong_hash_path.write_text(json.dumps(wrong_hash))
    with pytest.raises(ClosedCircuitMeshError, match="hash mismatch"):
        load_closed_circuit_mesh_spec(wrong_hash_path)

    relaxed = copy.deepcopy(original)
    relaxed["acceptance"]["interface_area_relative_tolerance"] = 1.0
    relaxed_path = tmp_path / "relaxed.json"
    relaxed_path.write_text(json.dumps(relaxed))
    with pytest.raises(ClosedCircuitMeshError, match="acceptance policy"):
        load_closed_circuit_mesh_spec(relaxed_path)
