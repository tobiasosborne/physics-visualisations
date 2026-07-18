from __future__ import annotations

import copy
import hashlib
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator

from physics_visualisations.gmsh_mesh_3d import (
    Mesh3DContractError,
    audit_mesh,
    build_run,
    load_mesh_spec,
    probe_devsim_import,
)
from physics_visualisations.io import load_json, sha256_bytes, sha256_json

ROOT = Path(__file__).resolve().parents[1]
SPEC_PATH = ROOT / "benchmarks" / "pn-junction-3d-symmetry-mesh-v0.json"
SPEC_SCHEMA_PATH = ROOT / "schemas" / "mesh-3d-symmetry.schema.json"
MANIFEST_SCHEMA_PATH = ROOT / "schemas" / "mesh-manifest-3d.schema.json"


@pytest.fixture(scope="module")
def spec() -> dict:
    value, _ = load_mesh_spec(SPEC_PATH)
    return value


@pytest.fixture(scope="module")
def generated_run(tmp_path_factory: pytest.TempPathFactory) -> Path:
    output = tmp_path_factory.mktemp("gmsh-mesh-3d-run")
    build_run(SPEC_PATH, output)
    return output


def test_frozen_3d_mesh_spec_matches_schema_and_is_not_a_solve(spec: dict) -> None:
    Draft202012Validator(load_json(SPEC_SCHEMA_PATH)).validate(spec)
    assert spec["generator"]["required_version"] == "4.15.2"
    assert spec["generator"]["msh_file_version"] == "2.2"
    assert spec["topology"]["element_type"] == "tetrahedron"
    assert spec["purpose"].endswith("accepted 3D solve.")


@pytest.mark.integration
def test_generated_mesh_has_frozen_topology_and_groups(
    generated_run: Path, spec: dict
) -> None:
    audit = audit_mesh(generated_run / "pn-junction-3d-symmetry.msh", spec)
    assert audit["metrics"]["node_count"] == 3225
    assert audit["metrics"]["tetrahedron_count"] == 12288
    assert audit["metrics"]["unique_x_count"] == 129
    assert audit["metrics"]["unique_y_count"] == 5
    assert audit["metrics"]["unique_z_count"] == 5
    assert audit["metrics"]["minimum_signed_six_volume_m3"] > 0
    assert {
        name: group["element_count"] for name, group in audit["physical_groups"].items()
    } == {
        "Bulk": 12288,
        "Anode": 32,
        "Cathode": 32,
        "Junction": 32,
        "Sidewalls": 4096,
    }


@pytest.mark.integration
def test_raw_mesh_and_manifest_are_deterministic(
    tmp_path: Path, generated_run: Path
) -> None:
    second_run = tmp_path / "second-run"
    build_run(SPEC_PATH, second_run)
    for filename in (
        "mesh-spec.json",
        "pn-junction-3d-symmetry.msh",
        "mesh-manifest.json",
        "mesh-import.log",
        "environment.json",
        "README.md",
        "SHA256SUMS",
    ):
        assert (second_run / filename).read_bytes() == (
            generated_run / filename
        ).read_bytes()


@pytest.mark.integration
def test_devsim_import_preserves_region_contacts_and_node_count(
    generated_run: Path, spec: dict
) -> None:
    result, log = probe_devsim_import(
        generated_run / "pn-junction-3d-symmetry.msh", spec
    )
    assert result == {
        "status": "imported",
        "version": "2.10.0",
        "mesh_format": "MSH 2.2 ASCII",
        "regions": ["bulk"],
        "contacts": ["anode", "cathode"],
        "region_node_count": 3225,
        "pde_solve_performed": False,
    }
    assert "Physical group name Bulk has 12288 Tetrahedra." in log
    assert "Physical group name Junction has 32 Triangles." in log


@pytest.mark.integration
def test_msh_4_1_header_mutation_fails_before_import(
    tmp_path: Path, generated_run: Path, spec: dict
) -> None:
    original = (generated_run / "pn-junction-3d-symmetry.msh").read_text()
    mutated = tmp_path / "format-4.1.msh"
    mutated.write_text(original.replace("2.2 0 8", "4.1 0 8", 1))
    with pytest.raises(Mesh3DContractError, match=r"requires ASCII MSH 2\.2.*4\.1"):
        probe_devsim_import(mutated, spec)


@pytest.mark.integration
def test_misnamed_junction_group_fails_loudly(
    tmp_path: Path, generated_run: Path, spec: dict
) -> None:
    original = (generated_run / "pn-junction-3d-symmetry.msh").read_text()
    mutated = tmp_path / "misnamed-junction.msh"
    mutated.write_text(original.replace('"Junction"', '"DopingJunction"', 1))
    with pytest.raises(Mesh3DContractError, match="physical-group identity mismatch"):
        audit_mesh(mutated, spec)


@pytest.mark.integration
def test_tetrahedron_orientation_mutation_is_detected(
    tmp_path: Path, generated_run: Path, spec: dict
) -> None:
    lines = (generated_run / "pn-junction-3d-symmetry.msh").read_text().splitlines()
    element_start = lines.index("$Elements") + 2
    for index in range(element_start, len(lines)):
        values = lines[index].split()
        if len(values) > 2 and values[1] == "4":
            values[-1], values[-2] = values[-2], values[-1]
            lines[index] = " ".join(values)
            break
    mutated = tmp_path / "reversed-tetrahedron.msh"
    mutated.write_text("\n".join(lines) + "\n")
    with pytest.raises(Mesh3DContractError, match="orientation/Jacobian"):
        audit_mesh(mutated, spec)


@pytest.mark.integration
def test_junction_spacing_beyond_frozen_coordinate_tolerance_is_rejected(
    generated_run: Path, spec: dict
) -> None:
    mutated_spec = copy.deepcopy(spec)
    tolerance = mutated_spec["acceptance"]["coordinate_deduplication_tolerance_m"]
    spacing = mutated_spec["acceptance"]["junction_adjacent_spacing_m"]
    relative = mutated_spec["acceptance"]["junction_spacing_relative_tolerance"]
    mutated_spec["acceptance"]["junction_adjacent_spacing_m"] += 3.0 * max(
        tolerance, spacing * relative
    )

    with pytest.raises(Mesh3DContractError, match="junction spacing mismatch"):
        audit_mesh(generated_run / "pn-junction-3d-symmetry.msh", mutated_spec)


@pytest.mark.integration
def test_junction_spacing_antisymmetry_mutation_is_rejected(
    tmp_path: Path, generated_run: Path, spec: dict
) -> None:
    mesh_path = generated_run / "pn-junction-3d-symmetry.msh"
    metrics = audit_mesh(mesh_path, spec)["metrics"]
    junction = spec["geometry"]["junction_x_m"]
    left_x = junction - metrics["junction_left_spacing_m"]
    right_x = junction + metrics["junction_right_spacing_m"]
    relative = spec["acceptance"]["junction_spacing_relative_tolerance"]
    delta = 3.0 * metrics["junction_mean_spacing_m"] * relative

    lines = mesh_path.read_text(encoding="utf-8").splitlines()
    nodes_start = lines.index("$Nodes") + 2
    nodes_end = lines.index("$EndNodes")
    changed = 0
    for index in range(nodes_start, nodes_end):
        values = lines[index].split()
        x = float(values[1])
        if min(abs(x - left_x), abs(x - right_x)) <= 1e-20:
            values[1] = f"{x + delta:.17g}"
            lines[index] = " ".join(values)
            changed += 1
    assert (
        changed == 2 * spec["transfinite"]["y_nodes"] * spec["transfinite"]["z_nodes"]
    )
    mutated = tmp_path / "asymmetric-junction-spacing.msh"
    mutated.write_text("\n".join(lines) + "\n", encoding="utf-8")

    with pytest.raises(Mesh3DContractError, match="spacing asymmetry"):
        audit_mesh(mutated, spec)


@pytest.mark.integration
def test_manifest_schema_hashes_and_no_solve_claim(generated_run: Path) -> None:
    manifest = load_json(generated_run / "mesh-manifest.json")
    Draft202012Validator(load_json(MANIFEST_SCHEMA_PATH)).validate(manifest)
    mesh_path = generated_run / "pn-junction-3d-symmetry.msh"
    assert manifest["status"] == "import-compatible"
    assert manifest["devsim_import_probe"]["pde_solve_performed"] is False
    assert manifest["hashes"]["msh_sha256"] == sha256_bytes(mesh_path.read_bytes())
    spec_value, spec_hash = load_mesh_spec(SPEC_PATH)
    assert manifest["hashes"]["mesh_spec_sha256"] == spec_hash
    assert spec_hash == sha256_json(spec_value)
    for line in (generated_run / "SHA256SUMS").read_text().splitlines():
        expected, filename = line.split("  ", 1)
        assert (
            hashlib.sha256((generated_run / filename).read_bytes()).hexdigest()
            == expected
        )
