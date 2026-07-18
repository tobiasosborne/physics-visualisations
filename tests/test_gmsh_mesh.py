from __future__ import annotations

import hashlib
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator

from physics_visualisations.gmsh_mesh import (
    MeshContractError,
    audit_mesh,
    build_run,
    load_mesh_spec,
    probe_devsim_import,
)
from physics_visualisations.io import load_json, sha256_bytes, sha256_json

ROOT = Path(__file__).resolve().parents[1]
SPEC_PATH = ROOT / "benchmarks" / "pn-junction-2d-symmetry-mesh-v0.json"
SPEC_SCHEMA_PATH = ROOT / "schemas" / "mesh-2d-symmetry.schema.json"
MANIFEST_SCHEMA_PATH = ROOT / "schemas" / "mesh-manifest.schema.json"


@pytest.fixture(scope="module")
def spec() -> dict:
    value, _ = load_mesh_spec(SPEC_PATH)
    return value


@pytest.fixture(scope="module")
def generated_run(tmp_path_factory: pytest.TempPathFactory) -> Path:
    output = tmp_path_factory.mktemp("gmsh-mesh-run")
    build_run(SPEC_PATH, output)
    return output


def test_frozen_mesh_spec_matches_its_schema_and_semantics(spec: dict) -> None:
    Draft202012Validator(load_json(SPEC_SCHEMA_PATH)).validate(spec)
    assert spec["generator"]["required_version"] == "4.15.2"
    assert spec["generator"]["msh_file_version"] == "2.2"
    assert spec["purpose"].endswith("accepted 2D solve.")


@pytest.mark.integration
def test_generated_mesh_has_the_frozen_topology_and_groups(
    generated_run: Path, spec: dict
) -> None:
    audit = audit_mesh(generated_run / "pn-junction-2d-symmetry.msh", spec)
    assert audit["metrics"]["node_count"] == 2959
    assert audit["metrics"]["triangle_count"] == 5360
    assert audit["metrics"]["unique_x_count"] == 269
    assert audit["metrics"]["unique_y_count"] == 11
    assert audit["metrics"]["minimum_signed_double_area_m2"] > 0
    assert {
        name: group["element_count"] for name, group in audit["physical_groups"].items()
    } == {
        "Bulk": 5360,
        "Anode": 10,
        "Cathode": 10,
        "Junction": 10,
        "Sidewalls": 536,
    }


@pytest.mark.integration
def test_raw_msh_and_manifest_are_deterministic(
    tmp_path: Path, spec: dict, generated_run: Path
) -> None:
    second_run = tmp_path / "second-run"
    build_run(SPEC_PATH, second_run)
    for filename in (
        "mesh-spec.json",
        "pn-junction-2d-symmetry.msh",
        "mesh-manifest.json",
        "mesh-import.log",
        "environment.json",
        "SHA256SUMS",
    ):
        assert (second_run / filename).read_bytes() == (
            generated_run / filename
        ).read_bytes()


@pytest.mark.integration
def test_devsim_import_probe_preserves_region_contacts_and_node_count(
    generated_run: Path, spec: dict
) -> None:
    result, log = probe_devsim_import(
        generated_run / "pn-junction-2d-symmetry.msh", spec
    )
    assert result == {
        "status": "imported",
        "version": "2.10.0",
        "mesh_format": "MSH 2.2 ASCII",
        "regions": ["bulk"],
        "contacts": ["anode", "cathode"],
        "region_node_count": 2959,
        "pde_solve_performed": False,
    }
    assert "Physical group name Junction has 10 Lines." in log
    assert "Physical group name Sidewalls has 536 Lines." in log


@pytest.mark.integration
def test_msh_4_1_header_mutation_fails_before_import(
    tmp_path: Path, generated_run: Path, spec: dict
) -> None:
    original = (generated_run / "pn-junction-2d-symmetry.msh").read_text()
    mutated = tmp_path / "format-4.1.msh"
    mutated.write_text(original.replace("2.2 0 8", "4.1 0 8", 1))
    with pytest.raises(MeshContractError, match=r"requires ASCII MSH 2\.2.*4\.1"):
        probe_devsim_import(mutated, spec)


@pytest.mark.parametrize("mutation", ["misnamed", "missing"])
@pytest.mark.integration
def test_lost_or_misnamed_physical_group_fails_loudly(
    mutation: str, tmp_path: Path, generated_run: Path, spec: dict
) -> None:
    lines = (generated_run / "pn-junction-2d-symmetry.msh").read_text().splitlines()
    if mutation == "misnamed":
        lines = [line.replace('"Junction"', '"DopingJunction"') for line in lines]
    else:
        physical_start = lines.index("$PhysicalNames")
        lines[physical_start + 1] = "4"
        lines.remove('1 4 "Junction"')
    mutated = tmp_path / f"physical-{mutation}.msh"
    mutated.write_text("\n".join(lines) + "\n")
    with pytest.raises(MeshContractError, match="physical-group identity mismatch"):
        audit_mesh(mutated, spec)


@pytest.mark.integration
def test_triangle_orientation_mutation_is_detected(
    tmp_path: Path, generated_run: Path, spec: dict
) -> None:
    lines = (generated_run / "pn-junction-2d-symmetry.msh").read_text().splitlines()
    element_start = lines.index("$Elements") + 2
    for index in range(element_start, len(lines)):
        values = lines[index].split()
        if len(values) > 2 and values[1] == "2":
            values[-1], values[-2] = values[-2], values[-1]
            lines[index] = " ".join(values)
            break
    mutated = tmp_path / "reversed-triangle.msh"
    mutated.write_text("\n".join(lines) + "\n")
    with pytest.raises(MeshContractError, match="orientation/Jacobian"):
        audit_mesh(mutated, spec)


@pytest.mark.integration
def test_run_manifest_schema_hashes_and_no_solve_claim(generated_run: Path) -> None:
    manifest = load_json(generated_run / "mesh-manifest.json")
    Draft202012Validator(load_json(MANIFEST_SCHEMA_PATH)).validate(manifest)
    mesh_path = generated_run / "pn-junction-2d-symmetry.msh"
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
