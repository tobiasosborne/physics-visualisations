from __future__ import annotations

import copy
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator
from jsonschema.exceptions import ValidationError

from physics_visualisations.io import load_json, sha256_bytes
from physics_visualisations.mfem_current_transfer_reader_v1 import (
    CONTRACT_SCHEMA_PATH,
    NATIVE_SCHEMA_PATH,
    REPORT_SCHEMA_PATH,
    VALIDATION_SCHEMA_PATH,
    load_contract,
    preflight,
)

ROOT = Path(__file__).resolve().parents[1]
RUN = ROOT / "runs" / "2026-07-16-closed-circuit-current-transfer-reader-v1"


def test_reader_v1_reopens_current_contract_and_frozen_evidence() -> None:
    contract = load_contract()
    result = preflight()
    assert result["status"] == "ready-for-reader-api-preflight-only"
    assert result["current_transfer_contract_sha256"] == (
        "bfe1e6f072e31174edfba6161aea8923a31f3e470aaf92767bc38a66c1272c3e"
    )
    assert result["immutable_mesh_seam_reopened"] is True
    assert result["immutable_predecessor_preflight_reopened"] is True
    assert result["submesh_created"] is False
    assert result["grid_function_created"] is False
    assert result["form_created"] is False
    assert result["matrix_created"] is False
    assert result["assembly_performed"] is False
    assert result["solve_performed"] is False
    assert contract["mesh"]["artifact_sha256"] == sha256_bytes(
        (
            ROOT
            / "runs/2026-07-16-closed-circuit-mesh-seam-v1"
            / "closed-circuit-nominal.msh"
        ).read_bytes()
    )


def test_reader_v1_schemas_reject_solve_mutation() -> None:
    for schema_path in (
        CONTRACT_SCHEMA_PATH,
        NATIVE_SCHEMA_PATH,
        REPORT_SCHEMA_PATH,
        VALIDATION_SCHEMA_PATH,
    ):
        Draft202012Validator.check_schema(load_json(schema_path))
    native = load_json(RUN / "reader.json")
    validator = Draft202012Validator(load_json(NATIVE_SCHEMA_PATH))
    validator.validate(native)
    mutated = copy.deepcopy(native)
    mutated["operations"]["solve"] = True
    with pytest.raises(ValidationError):
        validator.validate(mutated)


def test_reader_v1_source_has_only_reader_and_space_api() -> None:
    source = (ROOT / "magnetics" / "closed_circuit_transfer_reader_v1.cpp").read_text(
        encoding="utf-8"
    )
    for required in (
        "Mesh serial_mesh",
        "ParMesh parallel_mesh",
        "RT_FECollection",
        "L2_FECollection",
        "ParFiniteElementSpace",
    ):
        assert required in source
    for forbidden in (
        "BilinearForm",
        "MixedBilinearForm",
        "LinearForm",
        "SparseMatrix",
        "HypreParMatrix",
        "OperatorHandle",
        "ParGridFunction",
        "GridFunction ",
        ".Assemble(",
        ".Mult(",
        "MINRESSolver",
        "CGSolver",
    ):
        assert forbidden not in source


def test_reader_v1_accepted_run_is_checksummed_and_bounded() -> None:
    entries = {}
    for line in (RUN / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, relative = line.split("  ", 1)
        entries[relative] = digest
    assert set(entries) == {
        "README.md",
        "benchmark.json",
        "command.json",
        "mesh-audit.json",
        "reader.json",
        "reader.stderr.log",
        "report.json",
        "validation-report.json",
    }
    for relative, expected in entries.items():
        assert sha256_bytes((RUN / relative).read_bytes()) == expected
    report = load_json(RUN / "report.json")
    validation = load_json(RUN / "validation-report.json")
    native = load_json(RUN / "reader.json")
    assert report["status"] == "accepted-reader-api-preflight"
    assert len(report["gates"]) == 40
    assert all(gate["passed"] for gate in report["gates"])
    assert report["successor_policy"] == {
        "reader_api_compatible": True,
        "transfer_solve_permitted": False,
        "accepted_direct_3d_source_present": False,
    }
    assert native["finite_element_api"]["current_true_dofs"] == 227958
    assert native["finite_element_api"]["multiplier_true_dofs"] == 100344
    assert native["operations"] == {
        "mesh_load": True,
        "parallel_mesh_wrap": True,
        "finite_element_spaces": True,
        "submesh": False,
        "grid_function": False,
        "form": False,
        "matrix": False,
        "operator": False,
        "assembly": False,
        "solve": False,
    }
    assert validation["status"] == "accepted-independent-reader-reopen"
    assert validation["gate_count"] == 40


def test_reader_v1_predecessor_bytes_remain_exact() -> None:
    expected = {
        "README.md": "cb33ae72515951b1dbd360dd338d9aa5e7a8160394515165b62fc85d1bfc5352",
        "SHA256SUMS": (
            "a7e6170f8c4f0dcd91e70ad1c3c9738ff99b3487f8f0edfb19e5acdd82870f56"
        ),
        "environment.json": (
            "a1a1c497af2b9560513d0c3b42cd3b2ad48200862d609e4e0c54261a37a72b1f"
        ),
        "reader-preflight.json": (
            "0842341c5f71f34449fa5a2940271e34f6e3a8d8274616de02518eb082f52227"
        ),
    }
    predecessor = ROOT / "runs/2026-07-16-closed-circuit-current-transfer-api-preflight"
    for relative, digest in expected.items():
        assert sha256_bytes((predecessor / relative).read_bytes()) == digest
