from __future__ import annotations

import copy
import json
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator

from physics_visualisations import mfem_annular_v8_d1_topology_d0_v3 as d0
from physics_visualisations.io import load_json, sha256_bytes, write_json


def test_v3_contract_is_hash_bound_to_quality_only_v2_rejection() -> None:
    contract = d0.load_contract()
    predecessor = contract["predecessor_v2"]
    report = load_json(d0.ROOT / predecessor["report"]["path"])
    validation = load_json(d0.ROOT / predecessor["validation"]["path"])

    assert report["status"] == "rejected-no-solve-evidence"
    assert validation["status"] == "rejected-no-solve-evidence"
    assert [name for name, passed in report["gates"].items() if not passed] == [
        "tetrahedron_quality_within_gate"
    ]
    for name in (
        "benchmark",
        "report",
        "validation",
        "producer_seal",
        "validation_seal",
        "mesh",
    ):
        reference = predecessor[name]
        path = d0.ROOT / reference["path"]
        assert path.stat().st_size == reference["byte_length"]
        assert sha256_bytes(path.read_bytes()) == reference["sha256"]


def test_v3_effective_contract_preserves_v2_except_named_mesh_delta() -> None:
    v3 = d0.load_contract()
    effective = d0.effective_contract(v3)
    v2 = load_json(d0.ROOT / v3["predecessor_v2"]["benchmark"]["path"])

    assert effective["id"] == v3["id"]
    assert effective["mesh_policy"]["observer_transition"] == v3["mesh_correction"]
    del effective["mesh_policy"]["observer_transition"]
    effective["id"] = v2["id"]
    assert effective == v2


def test_v3_mesh_delta_is_exact_supported_gmsh_policy() -> None:
    correction = d0.load_contract()["mesh_correction"]
    assert correction == {
        "owner": "Gmsh-4.15.2-native-background-fields",
        "distance_field": {
            "type": "Distance",
            "physical_surface_attributes": [101, 102, 103, 104],
            "sampling": 100,
        },
        "threshold_field": {
            "type": "Threshold",
            "size_min_m": 0.0025,
            "size_max_m": 0.1,
            "distance_min_m": 0.0,
            "distance_max_m": 0.1,
            "sigmoid": False,
            "stop_at_distance_max": False,
        },
        "background_min": "Min(v2-background, observer-threshold)",
        "post_generation_optimizer": "none",
        "physics_changed": False,
        "acceptance_gate_changed": False,
    }


def test_v3_schema_rejects_surface_omission_and_gate_weakening() -> None:
    contract = load_json(d0.CONTRACT_PATH)
    schema = load_json(d0.CONTRACT_SCHEMA_PATH)
    Draft202012Validator.check_schema(schema)
    Draft202012Validator(schema).validate(contract)

    omitted = copy.deepcopy(contract)
    omitted["mesh_correction"]["distance_field"]["physical_surface_attributes"] = [
        102,
        103,
        104,
    ]
    assert list(Draft202012Validator(schema).iter_errors(omitted))

    weakened = copy.deepcopy(contract)
    weakened["acceptance"]["tetrahedron_mean_ratio_minimum"] = 0.01
    assert list(Draft202012Validator(schema).iter_errors(weakened))


def test_v3_runtime_source_uses_no_post_generation_optimizer() -> None:
    source = Path(d0.__file__).read_text(encoding="utf-8")
    compile_only_source = source.split("def generate_mesh", maxsplit=1)[1].split(
        "def quality_diagnostics", maxsplit=1
    )[0]
    assert "_install_observer_threshold" in compile_only_source
    assert "v2.generate_mesh" in compile_only_source
    assert ".optimize(" not in source
    assert "Netgen" not in source
    assert "Relocate3D" not in source
    assert "MeshSizeExtendFromBoundary" not in source
    assert "Algorithm3D" not in source


def test_v3_runner_and_schemas_are_exactly_bound() -> None:
    contract = load_json(d0.CONTRACT_PATH)
    for name in ("runner", "contract_schema", "report_schema", "validation_schema"):
        reference = contract["execution"][name]
        path = d0.ROOT / reference["path"]
        assert path.stat().st_size == reference["byte_length"]
        assert sha256_bytes(path.read_bytes()) == reference["sha256"]


def test_v3_make_path_is_bounded_and_has_no_d1_target() -> None:
    makefile = (d0.ROOT / "Makefile").read_text(encoding="utf-8")
    for target in (
        "mfem-annular-v8-d1-d0-v3-preflight:",
        "mfem-annular-v8-d1-d0-v3-build:",
        "mfem-annular-v8-d1-d0-v3-validate:",
        "mfem-annular-v8-d1-d0-v3-reopen:",
    ):
        assert target in makefile
    assert "timeout --signal=TERM --kill-after=10s 610s" in makefile
    assert "prlimit --as=12884901888" in makefile
    assert "mfem-annular-v8-d1-v3-run" not in makefile


def test_v3_build_rejects_existing_output_before_worker(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    output = tmp_path / "existing"
    output.mkdir()
    monkeypatch.setattr(d0, "load_contract", lambda _path: {})
    monkeypatch.setattr(d0, "effective_contract", lambda _contract: {})
    monkeypatch.setattr(d0, "_predecessor", lambda _contract: ({}, {}))
    with pytest.raises(d0.D1TopologyError, match="must be fresh"):
        d0.build(output, Path("unused.json"))


def test_v3_contract_json_remains_finite(tmp_path: Path) -> None:
    contract = load_json(d0.CONTRACT_PATH)
    json.dumps(contract, allow_nan=False)
    snapshot = tmp_path / "snapshot.json"
    write_json(snapshot, contract)
    assert load_json(snapshot) == contract
