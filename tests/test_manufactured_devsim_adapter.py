import copy
from pathlib import Path
from types import SimpleNamespace

import pytest
from jsonschema import Draft202012Validator, ValidationError

from physics_visualisations.io import load_json, sha256_bytes, sha256_json, write_json
from physics_visualisations.manufactured_devsim_adapter import (
    FAILURE_SCHEMA,
    INPUT_SCHEMA,
    LEVEL_RESULT_SCHEMA,
    ManufacturedDevsimContractError,
    assembly_probe,
    main,
    run_study,
    validate_input_record,
    validate_level_result,
    validate_run_bundle,
)
from physics_visualisations.manufactured_verification import (
    dual_cell_continuity_residual_map,
    manufactured_values,
)

ROOT = Path(__file__).resolve().parents[1]
V0_SPEC_PATH = ROOT / "benchmarks" / "semiconductor-manufactured-operators-v0.json"
V1_SPEC_PATH = ROOT / "benchmarks" / "semiconductor-manufactured-operators-v1.json"
V2_SPEC_PATH = ROOT / "benchmarks" / "semiconductor-manufactured-operators-v2.json"
SPEC_PATH = V2_SPEC_PATH


def _spec() -> dict:
    return load_json(SPEC_PATH)


def _synthetic_field(
    association: str, unit: str, values: list[float]
) -> dict[str, object]:
    return {
        "association": association,
        "basis_order": 1 if association == "node" else 0,
        "unit": unit,
        "value_type": "float64",
        "values": values,
    }


def _write_synthetic_converged_level(
    spec: dict, level_id: str, level_dir: Path
) -> None:
    record = assembly_probe(spec, level_id)
    level_dir.mkdir(parents=True)
    input_hash = write_json(level_dir / "solver-input.json", record)
    (level_dir / "solver.log").write_text(
        "synthetic test fixture; no nonlinear solve performed\n", encoding="utf-8"
    )
    coordinates_m = [value / 100.0 for value in record["mesh"]["coordinates_cm"]]
    edges = record["mesh"]["edges"]
    exact_nodes = [manufactured_values(spec, x_m) for x_m in coordinates_m]
    exact_edges = [
        manufactured_values(spec, 0.5 * (coordinates_m[node0] + coordinates_m[node1]))
        for node0, node1 in edges
    ]
    residual = dual_cell_continuity_residual_map(
        edges=edges,
        edge_current_density_a_per_m2=[0.0] * len(edges),
        edge_interface_measure_m2=[1.0] * len(edges),
        dual_cell_volume_m3=[1.0] * len(coordinates_m),
        integrated_node_source_a=[0.0] * len(coordinates_m),
        boundary_outward_current_a=[0.0] * len(coordinates_m),
        normalisation_floor_a=1e-30,
    )
    electron_map_hash = write_json(level_dir / "electron-residual-map.json", residual)
    hole_map_hash = write_json(level_dir / "hole-residual-map.json", residual)
    level_index = ["coarse", "medium", "fine"].index(level_id)
    relative_l2_errors = {
        "potential": 4e-4 / 4**level_index,
        "electron_density": 3e-4 / 4**level_index,
        "hole_density": 3e-4 / 4**level_index,
        "electron_current_density": 1.6e-2 / 2**level_index,
        "hole_current_density": 1.6e-2 / 2**level_index,
    }
    residual_reference = {
        "maximum_local_relative": 0.0,
        "global_relative": 0.0,
    }
    contact_rows = {
        "semantics": "dirichlet-constraint-rows-not-continuity-pde-rows",
        "potential_maximum_abs_v": 1e-14,
        "electron_maximum_relative": 1e-14,
        "hole_maximum_relative": 1e-14,
        "terminal_current_mapping_maximum_relative": 0.0,
    }
    if spec["id"] == "semiconductor-manufactured-operators-v2":
        replay_records = []
        for equation, edge_model, analytic_key in (
            (
                "ElectronContinuityEquation",
                "ElectronCurrent",
                "electron_current_density_a_per_m2",
            ),
            (
                "HoleContinuityEquation",
                "HoleCurrent",
                "hole_current_density_a_per_m2",
            ),
        ):
            values = [value[analytic_key] for value in exact_edges]
            for contact, edge_index, sign, role, x_m in (
                ("x_min", 0, 1.0, "head-node0", coordinates_m[0]),
                (
                    "x_max",
                    len(edges) - 1,
                    -1.0,
                    "tail-node1",
                    coordinates_m[-1],
                ),
            ):
                edge_native = values[edge_index] * 1e-4
                analytic_native = manufactured_values(spec, x_m)[analytic_key] * 1e-4
                expected = sign * edge_native
                replay_records.append(
                    {
                        "equation": equation,
                        "edge_model": edge_model,
                        "contact": contact,
                        "edge_index": edge_index,
                        "contact_edge_node_role": role,
                        "edge_current_density_native": edge_native,
                        "edge_couple": 1.0,
                        "analytic_current_density_native": analytic_native,
                        "analytic_expected_api_current_native": (
                            sign * analytic_native
                        ),
                        "expected_api_current_native": expected,
                        "observed_api_current_native": expected,
                        "region_outward_current_native": -expected,
                        "mapping_relative_error": 0.0,
                    }
                )
        contact_rows["terminal_current_replay"] = {
            "api_orientation": "positive-from-contact-into-region",
            "analytic_current_orientation": (
                "positive-conventional-current-density-is-plus-x"
            ),
            "edge_orientation": "edge-node-0-at-x-min-to-node-1-at-x-max",
            "region_outward_relation": "I_region_outward=-I_contact",
            "native_quantity": "edge-current-model-times-EdgeCouple",
            "records": replay_records,
        }

    result = {
        "$schema": "../../schemas/manufactured-devsim-level-result.schema.json",
        "schema_version": (
            "manufactured-devsim-level-result/v1"
            if spec["id"] == "semiconductor-manufactured-operators-v2"
            else "manufactured-devsim-level-result/v0"
        ),
        "status": "converged",
        "benchmark": {"id": spec["id"], "sha256": sha256_json(spec)},
        "input_sha256": input_hash,
        "level": next(
            level
            for level in spec["mesh_refinement"]["levels"]
            if level["id"] == level_id
        ),
        "solver": {
            "name": "DEVSIM",
            "version": "2.10.0",
            "solve_performed": True,
            "converged": True,
            "iteration_count": 4,
            "final_relative_error": 1e-13,
            "raw_info": {},
        },
        "mesh": {
            "node_count": len(coordinates_m),
            "coordinates_m": coordinates_m,
            "edges": edges,
        },
        "fields": {
            "potential": _synthetic_field(
                "node", "V", [value["potential_v"] for value in exact_nodes]
            ),
            "electron_density": _synthetic_field(
                "node",
                "m^-3",
                [value["electron_density_per_m3"] for value in exact_nodes],
            ),
            "hole_density": _synthetic_field(
                "node",
                "m^-3",
                [value["hole_density_per_m3"] for value in exact_nodes],
            ),
            "electron_current_density": _synthetic_field(
                "edge",
                "A/m^2",
                [value["electron_current_density_a_per_m2"] for value in exact_edges],
            ),
            "hole_current_density": _synthetic_field(
                "edge",
                "A/m^2",
                [value["hole_current_density_a_per_m2"] for value in exact_edges],
            ),
        },
        "relative_l2_errors": relative_l2_errors,
        "assembly_audit": {"maximum_relative_difference": 1e-14, "passed": True},
        "contact_rows": contact_rows,
        "continuity_residuals": {
            "source_rows": (
                "bulk-pde-nodes-only-contact-node-source-omitted-because-"
                "contact-row-replaces-bulk-row"
            ),
            "electron_map": {
                "path": f"levels/{level_id}/electron-residual-map.json",
                "sha256": electron_map_hash,
                **residual_reference,
            },
            "hole_map": {
                "path": f"levels/{level_id}/hole-residual-map.json",
                "sha256": hole_map_hash,
                **residual_reference,
            },
        },
    }
    validate_level_result(spec, result)
    write_json(level_dir / "level-result.json", result)


@pytest.mark.integration
def test_assembly_probe_maps_native_weights_and_never_calls_solve(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import devsim

    def forbidden_solve(**_: object) -> None:
        raise AssertionError("assembly probe called a nonlinear solve")

    monkeypatch.setattr(devsim, "solve", forbidden_solve)
    spec = _spec()
    record = assembly_probe(spec, "coarse")
    Draft202012Validator(load_json(INPUT_SCHEMA)).validate(record)
    validate_input_record(spec, record)

    assert record["solve_performed"] is False
    assert record["assembly_audit"]["nonlinear_solve_called"] is False
    assert record["mesh"]["node_count"] == 161
    assert record["mesh"]["edge_couple"] == [1.0] * 160
    assert record["mesh"]["node_volume_cm"][0] == pytest.approx(6.25e-7)
    assert record["mesh"]["node_volume_cm"][1] == pytest.approx(1.25e-6)
    assert record["assembly_audit"]["maximum_relative_difference"] < 1e-12
    for rows in record["assembly_audit"]["equation_rows"].values():
        assert rows["row_kinds"][0] == "dirichlet-contact"
        assert rows["row_kinds"][-1] == "dirichlet-contact"
        assert set(rows["row_kinds"][1:-1]) == {"bulk-pde"}


@pytest.mark.integration
def test_tabulated_sources_have_exact_si_to_native_sign_and_unit_mapping() -> None:
    spec = _spec()
    record = assembly_probe(spec, "coarse")
    models = {model["name"]: model for model in record["models"]}
    unit = spec["dependencies"]["devsim"]["native_unit_boundary"]
    for index, x_cm in enumerate(record["mesh"]["coordinates_cm"]):
        exact = manufactured_values(spec, x_cm / unit["coordinate_cm_per_m"])
        assert models["PoissonNodeSource"]["values"][index] == pytest.approx(
            -exact["poisson_charge_density_c_per_m3"]
            * unit["charge_density_c_per_cm3_per_c_per_m3"],
            rel=2e-15,
            abs=1e-30,
        )
        assert models["ElectronNodeSource"]["values"][index] == pytest.approx(
            exact["electron_generation_charge_density_a_per_m3"]
            * unit["charge_source_a_per_cm3_per_a_per_m3"],
            rel=2e-15,
        )
        assert models["HoleNodeSource"]["values"][index] == pytest.approx(
            exact["hole_generation_charge_density_a_per_m3"]
            * unit["charge_source_a_per_cm3_per_a_per_m3"],
            rel=2e-15,
        )

    equation_sources = {
        equation["name"]: equation["node_model"] for equation in record["equations"]
    }
    assert equation_sources == {
        "PotentialEquation": "PoissonNodeSource",
        "ElectronContinuityEquation": "ElectronNodeSource",
        "HoleContinuityEquation": "HoleNodeSource",
    }


@pytest.mark.parametrize(
    "mutator,match",
    [
        (
            lambda record: record["models"][3]["values"].__setitem__(
                5, -record["models"][3]["values"][5]
            ),
            "PoissonNodeSource",
        ),
        (
            lambda record: record["contacts"][0]["boundary_values_native"].__setitem__(
                "Electrons",
                record["contacts"][0]["boundary_values_native"]["Electrons"] * 2,
            ),
            "contact mapping",
        ),
        (
            lambda record: record["equations"][1].__setitem__(
                "node_model", "HoleNodeSource"
            ),
            "equation mapping",
        ),
        (
            lambda record: record["contacts"][0]["equations"][0].__setitem__(
                "edge_flux_role", "current"
            ),
            "contact flux role",
        ),
        (
            lambda record: next(
                model for model in record["models"] if model["name"] == "HoleCurrent"
            ).__setitem__(
                "equation",
                "ElectronCharge*mu_p*EdgeInverseLength*V_t",
            ),
            "HoleCurrent",
        ),
        (
            lambda record: record["parameters"].__setitem__(
                "CrossSectionAreaCm2",
                record["parameters"]["CrossSectionAreaCm2"] * 100.0,
            ),
            "cross-section",
        ),
    ],
)
@pytest.mark.integration
def test_source_sign_equation_and_contact_mutations_are_rejected(
    mutator: object, match: str
) -> None:
    spec = _spec()
    record = assembly_probe(spec, "coarse")
    mutator(record)  # type: ignore[operator]
    with pytest.raises(ManufacturedDevsimContractError, match=match):
        validate_input_record(spec, record)


@pytest.mark.integration
def test_unit_and_solve_claim_mutations_fail_the_strict_input_schema() -> None:
    spec = _spec()
    record = assembly_probe(spec, "coarse")
    record["native_unit_boundary"]["coordinate_cm_per_m"] = 1.0
    with pytest.raises(ValidationError):
        validate_input_record(spec, record)

    record = assembly_probe(spec, "coarse")
    record["assembly_audit"]["nonlinear_solve_called"] = True
    with pytest.raises(ValidationError):
        validate_input_record(spec, record)


@pytest.mark.integration
def test_all_frozen_mesh_levels_prepare_fresh_without_a_solve() -> None:
    spec = _spec()
    expected_counts = {"coarse": 161, "medium": 321, "fine": 641}
    for level_id, node_count in expected_counts.items():
        record = assembly_probe(spec, level_id)
        assert record["level"]["id"] == level_id
        assert record["mesh"]["node_count"] == node_count
        assert record["solve_performed"] is False


@pytest.mark.parametrize("spec_path", [V0_SPEC_PATH, V1_SPEC_PATH, V2_SPEC_PATH])
@pytest.mark.integration
def test_input_schema_preserves_exact_versioned_benchmark_identity(
    spec_path: Path,
) -> None:
    spec = load_json(spec_path)
    record = assembly_probe(spec, "coarse")
    Draft202012Validator(load_json(INPUT_SCHEMA)).validate(record)
    assert record["benchmark"] == {
        "id": spec["id"],
        "sha256": sha256_json(spec),
    }
    spec_argument = record["canonical_command"][
        record["canonical_command"].index("--spec") + 1
    ]
    assert spec_argument.endswith(f"{spec['id']}.json")

    record["benchmark"]["id"] = (
        "semiconductor-manufactured-operators-v0"
        if spec["id"] != "semiconductor-manufactured-operators-v0"
        else "semiconductor-manufactured-operators-v2"
    )
    with pytest.raises(ValidationError):
        Draft202012Validator(load_json(INPUT_SCHEMA)).validate(record)


def test_wrong_hash_admission_writes_schema_valid_deterministic_failure_without_child(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def forbidden_subprocess(*_: object, **__: object) -> None:
        raise AssertionError("hash rejection launched a child process")

    monkeypatch.setattr(
        "physics_visualisations.manufactured_devsim_adapter.subprocess.run",
        forbidden_subprocess,
    )
    first_dir = tmp_path / "first"
    second_dir = tmp_path / "second"
    assert run_study(SPEC_PATH, first_dir, "0" * 64) == 1
    assert run_study(SPEC_PATH, second_dir, "0" * 64) == 1
    first = load_json(first_dir / "execution-failure.json")
    second = load_json(second_dir / "execution-failure.json")
    Draft202012Validator(load_json(FAILURE_SCHEMA)).validate(first)
    assert first == second
    assert first["stage"] == "admission"
    assert first["reason"] == "benchmark-hash-mismatch"
    assert first["completed_level_ids"] == []
    inventory = (first_dir / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    assert [line.split("  ", 1)[1] for line in inventory] == [
        "README.md",
        "benchmark.json",
        "execution-failure.json",
    ]
    reopened = validate_run_bundle(SPEC_PATH, first_dir)
    assert reopened["status"] == "verified"
    assert reopened["outcome"] == "rejected"
    assert reopened["accepted_report_present"] is False


@pytest.mark.integration
def test_v1_rejection_inventories_parent_and_child_logs_and_solver_input(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    spec = _spec()

    def failed_child(command: list[str], **_: object) -> SimpleNamespace:
        level_id = command[command.index("--level-id") + 1]
        level_dir = Path(command[command.index("--output-dir") + 1])
        record = assembly_probe(spec, level_id)
        level_dir.mkdir(parents=True)
        write_json(level_dir / "solver-input.json", record)
        (level_dir / "solver.log").write_text(
            "retained child solver diagnostics\n", encoding="utf-8"
        )
        return SimpleNamespace(returncode=1, stdout="retained parent child output\n")

    monkeypatch.setattr(
        "physics_visualisations.manufactured_devsim_adapter.subprocess.run",
        failed_child,
    )
    output_dir = tmp_path / "rejected"
    assert run_study(SPEC_PATH, output_dir, sha256_json(spec)) == 1
    inventory_names = [
        line.split("  ", 1)[1]
        for line in (output_dir / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    ]
    assert inventory_names == sorted(inventory_names)
    assert inventory_names == [
        "README.md",
        "benchmark.json",
        "coarse.log",
        "execution-failure.json",
        "levels/coarse/solver-input.json",
        "levels/coarse/solver.log",
    ]
    failure = load_json(output_dir / "execution-failure.json")
    assert failure["artifacts"] == {
        name: sha256_bytes((output_dir / name).read_bytes())
        for name in inventory_names
        if name != "execution-failure.json"
    }
    reopened = validate_run_bundle(SPEC_PATH, output_dir)
    assert reopened["outcome"] == "rejected"
    assert reopened["checked_level_ids"] == []
    assert reopened["accepted_report_present"] is False


@pytest.mark.integration
def test_v1_success_inventory_is_independently_reopened(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    spec = _spec()

    def successful_child(command: list[str], **_: object) -> SimpleNamespace:
        level_id = command[command.index("--level-id") + 1]
        level_dir = Path(command[command.index("--output-dir") + 1])
        _write_synthetic_converged_level(spec, level_id, level_dir)
        return SimpleNamespace(returncode=0, stdout=f"{level_id} child accepted\n")

    monkeypatch.setattr(
        "physics_visualisations.manufactured_devsim_adapter.subprocess.run",
        successful_child,
    )
    output_dir = tmp_path / "accepted"
    assert run_study(SPEC_PATH, output_dir, sha256_json(spec)) == 0
    assert not (output_dir / "execution-failure.json").exists()
    reopened = validate_run_bundle(SPEC_PATH, output_dir)
    assert reopened["status"] == "verified"
    assert reopened["outcome"] == "accepted"
    assert reopened["checked_level_ids"] == ["coarse", "medium", "fine"]
    assert reopened["accepted_report_present"] is True
    assert (
        reopened["file_count"]
        == len([path for path in output_dir.rglob("*") if path.is_file()]) - 1
    )


@pytest.mark.integration
def test_v2_contact_current_replay_is_explicit_and_sign_mutation_is_rejected(
    tmp_path: Path,
) -> None:
    spec = _spec()
    level_dir = tmp_path / "levels" / "coarse"
    _write_synthetic_converged_level(spec, "coarse", level_dir)
    result = load_json(level_dir / "level-result.json")
    replay = result["contact_rows"]["terminal_current_replay"]
    assert replay["api_orientation"] == "positive-from-contact-into-region"
    assert [
        (record["contact"], record["contact_edge_node_role"])
        for record in replay["records"][:2]
    ] == [("x_min", "head-node0"), ("x_max", "tail-node1")]
    assert all(record["mapping_relative_error"] == 0.0 for record in replay["records"])

    replay["records"][0]["expected_api_current_native"] *= -1.0
    with pytest.raises(
        ManufacturedDevsimContractError, match="replay numerical reconstruction"
    ):
        validate_level_result(spec, result)


def test_retained_v1_rejection_reopens_after_v2_adapter_selection() -> None:
    reopened = validate_run_bundle(
        V1_SPEC_PATH,
        ROOT / "runs" / "2026-07-16-semiconductor-manufactured-operators-v1",
    )
    assert reopened["outcome"] == "rejected"
    assert reopened["checked_level_ids"] == ["coarse", "medium", "fine"]


def test_accepted_v2_run_reopens_after_adapter_source_moves_forward() -> None:
    reopened = validate_run_bundle(
        V2_SPEC_PATH,
        ROOT / "runs" / "2026-07-16-semiconductor-manufactured-operators-v2",
    )
    assert reopened["outcome"] == "accepted"
    assert reopened["checked_level_ids"] == ["coarse", "medium", "fine"]
    assert reopened["accepted_report_present"] is True


def test_run_reopen_rejects_unlisted_and_tampered_files(
    tmp_path: Path,
) -> None:
    output_dir = tmp_path / "rejected"
    assert run_study(SPEC_PATH, output_dir, "0" * 64) == 1
    extra = output_dir / "unlisted.log"
    extra.write_text("not inventoried\n", encoding="utf-8")
    with pytest.raises(ManufacturedDevsimContractError, match="inventory mismatch"):
        validate_run_bundle(SPEC_PATH, output_dir)
    extra.unlink()
    (output_dir / "benchmark.json").write_text("{}\n", encoding="utf-8")
    with pytest.raises(ManufacturedDevsimContractError, match="SHA256SUMS mismatch"):
        validate_run_bundle(SPEC_PATH, output_dir)


def test_retained_v0_failure_remains_schema_valid_and_content_addressed() -> None:
    run_dir = ROOT / "runs" / "2026-07-16-semiconductor-manufactured-operators-v0"
    failure = load_json(run_dir / "execution-failure.json")
    Draft202012Validator(load_json(FAILURE_SCHEMA)).validate(failure)
    assert failure["benchmark"] == {
        "id": "semiconductor-manufactured-operators-v0",
        "sha256": "53361508258886423bccc754c76cda1127135b61e817c3befabc74269faa778c",
    }
    assert failure["stage"] == "solve"
    assert failure["level_id"] == "coarse"
    assert failure["reason"] == "nonzero-exit"
    assert failure["completed_level_ids"] == []
    assert (
        sha256_bytes((run_dir / "coarse.log").read_bytes())
        == failure["artifacts"]["coarse.log"]
    )


def test_internal_level_command_rejects_hash_before_solve(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def forbidden_level(*_: object, **__: object) -> None:
        raise AssertionError("wrong-hash run-level entered solve_level")

    monkeypatch.setattr(
        "physics_visualisations.manufactured_devsim_adapter.solve_level",
        forbidden_level,
    )
    with pytest.raises(ManufacturedDevsimContractError, match="hash admission"):
        main(
            [
                "run-level",
                "--spec",
                str(SPEC_PATH),
                "--level-id",
                "coarse",
                "--benchmark-sha256",
                "0" * 64,
                "--output-dir",
                str(tmp_path / "forbidden"),
            ]
        )
    assert not (tmp_path / "forbidden").exists()


def test_level_result_schema_is_closed_even_without_running_a_solver() -> None:
    spec = load_json(V1_SPEC_PATH)
    sha = sha256_json(spec)
    field_node_v = {
        "association": "node",
        "basis_order": 1,
        "unit": "V",
        "value_type": "float64",
        "values": [0.0, 1.0, 0.0],
    }
    field_node_density = {
        **field_node_v,
        "unit": "m^-3",
        "values": [1.0, 1.0, 1.0],
    }
    field_edge = {
        "association": "edge",
        "basis_order": 0,
        "unit": "A/m^2",
        "value_type": "float64",
        "values": [1.0, 1.0],
    }
    result = {
        "$schema": "../../schemas/manufactured-devsim-level-result.schema.json",
        "schema_version": "manufactured-devsim-level-result/v0",
        "status": "converged",
        "benchmark": {"id": spec["id"], "sha256": sha},
        "input_sha256": sha,
        "level": {"id": "coarse", "maximum_spacing_m": 1e-7},
        "solver": {
            "name": "DEVSIM",
            "version": "2.10.0",
            "solve_performed": True,
            "converged": True,
            "iteration_count": 1,
            "final_relative_error": 1e-13,
            "raw_info": {},
        },
        "mesh": {
            "node_count": 3,
            "coordinates_m": [0.0, 1e-6, 2e-6],
            "edges": [[0, 1], [1, 2]],
        },
        "fields": {
            "potential": field_node_v,
            "electron_density": field_node_density,
            "hole_density": copy.deepcopy(field_node_density),
            "electron_current_density": field_edge,
            "hole_current_density": copy.deepcopy(field_edge),
        },
        "relative_l2_errors": {
            name: 1e-5
            for name in (
                "potential",
                "electron_density",
                "hole_density",
                "electron_current_density",
                "hole_current_density",
            )
        },
        "assembly_audit": {"maximum_relative_difference": 1e-14, "passed": True},
        "contact_rows": {
            "semantics": "dirichlet-constraint-rows-not-continuity-pde-rows",
            "potential_maximum_abs_v": 1e-14,
            "electron_maximum_relative": 1e-14,
            "hole_maximum_relative": 1e-14,
            "terminal_current_mapping_maximum_relative": 1e-14,
        },
        "continuity_residuals": {
            "source_rows": (
                "bulk-pde-nodes-only-contact-node-source-omitted-because-"
                "contact-row-replaces-bulk-row"
            ),
            "electron_map": {
                "path": "levels/coarse/electron-residual-map.json",
                "sha256": sha,
                "maximum_local_relative": 1e-12,
                "global_relative": 1e-13,
            },
            "hole_map": {
                "path": "levels/coarse/hole-residual-map.json",
                "sha256": sha,
                "maximum_local_relative": 1e-12,
                "global_relative": 1e-13,
            },
        },
    }
    validator = Draft202012Validator(load_json(LEVEL_RESULT_SCHEMA))
    validator.validate(result)
    validate_level_result(spec, result)

    cardinality_mutation = copy.deepcopy(result)
    cardinality_mutation["fields"]["electron_density"]["values"].pop()
    with pytest.raises(ManufacturedDevsimContractError, match="cardinality"):
        validate_level_result(spec, cardinality_mutation)

    result["unreviewed"] = True
    assert list(validator.iter_errors(result))


def test_canonical_study_command_requires_exact_current_spec_hash() -> None:
    spec = _spec()
    assert (
        "--admit-benchmark-sha256 <exact-spec-sha256>"
        in spec["execution"]["production_solver_command"]
    )
    assert len(sha256_json(spec)) == 64
    assert spec["execution"]["production_solver_status"] == "adapter-ready-not-run"
