from __future__ import annotations

import copy
from pathlib import Path

import pytest

from physics_visualisations.partial_contact_3d import (
    PartialContact3DContractError,
    _build_run_config,
    _declared_configs,
    _local_result_gates,
    _validate_raw_result,
    _validate_run_config_semantics,
    audit_mesh,
    generate_gmsh_mesh,
    generate_topology_probe,
    load_study,
    preflight,
    probe_devsim_import,
    run_study,
    validate_existing,
)

ROOT = Path(__file__).resolve().parents[1]
STUDY_PATH = ROOT / "benchmarks" / "pn-junction-3d-partial-contact-study-v0.json"


@pytest.fixture(scope="module")
def study() -> dict:
    value, _ = load_study(STUDY_PATH)
    return value


@pytest.fixture(scope="module")
def topology_meshes(tmp_path_factory: pytest.TempPathFactory) -> dict[str, Path]:
    root = tmp_path_factory.mktemp("partial-contact-topology")
    paths = {
        "partial-contact": root / "partial.msh",
        "full-face-control": root / "control.msh",
    }
    for mode, path in paths.items():
        generate_topology_probe(STUDY_PATH, path, boundary_mode=mode)
    return paths


def test_study_freezes_units_geometry_and_no_solve_claim(study: dict) -> None:
    assert study["coordinate_system"]["unit"] == "m"
    assert study["geometry"]["contact_area_m2"] == 2.5e-13
    assert study["geometry"]["contact_area_fraction"] == 0.25
    assert study["unit_boundary"]["contact_area_m2"] == 2.5e-13
    assert study["generator"]["required_version"] == "4.15.2"
    assert study["generator"]["msh_file_version"] == "2.2"
    assert study["devsim_import"]["required_version"] == "2.10.0"
    assert study["execution"]["production_mesh_or_solve_command_implemented"] is True
    assert study["execution"]["thread_count"] == 1
    assert study["execution"]["process_timeouts_s"]["fine-full"] == 86400
    assert study["execution"]["maximum_resident_memory_bytes"]["fine-full"] == (
        28991029248
    )
    assert study["topology_probe"]["solve_admissible"] is False
    assert study["acceptance"]["partial_control_effect_threshold"] == (
        "none-report-exact-differences"
    )


def test_contact_geometry_semantic_mutation_is_rejected(study: dict) -> None:
    mutated = copy.deepcopy(study)
    mutated["geometry"]["contact_patches"]["cathode"]["y_interval_m"] = [
        2e-7,
        7.5e-7,
    ]
    with pytest.raises(
        PartialContact3DContractError, match="study schema violation|interval"
    ):
        # Write-free semantic validation is exercised through the private-load
        # path by validating a temporary schema-compatible copy below.
        from physics_visualisations.partial_contact_3d import _validate_semantics

        _validate_semantics(mutated)


def test_unit_conversion_schema_mutation_is_rejected(
    tmp_path: Path, study: dict
) -> None:
    from physics_visualisations.io import write_json

    mutated = copy.deepcopy(study)
    mutated["unit_boundary"]["current_density_a_per_cm2_to_a_per_m2_factor"] = 1.0
    path = tmp_path / "bad-units.json"
    write_json(path, mutated)
    with pytest.raises(PartialContact3DContractError, match="schema violation"):
        load_study(path)


def test_structured_count_mutation_is_rejected(study: dict) -> None:
    from physics_visualisations.partial_contact_3d import _validate_semantics

    mutated = copy.deepcopy(study)
    mutated["mesh_levels"][0]["expected_tetrahedron_count"] += 1
    with pytest.raises(PartialContact3DContractError, match="structured topology"):
        _validate_semantics(mutated)


def test_preflight_is_no_mesh_no_solve_and_blocks_on_full_face_control() -> None:
    result = preflight(STUDY_PATH)
    assert result["contract_status"] == "passed"
    assert result["solve_admission"] == "blocked"
    assert result["mesh_generated"] is False
    assert result["devsim_device_created"] is False
    assert result["pde_models_created"] is False
    assert result["pde_solve_performed"] is False
    assert any("full-face" in blocker for blocker in result["blockers"])
    assert {check["id"] for check in result["checks"]} >= {
        "input:base-benchmark:sha256",
        "input:full-face-study:sha256",
        "dependency:gmsh",
        "dependency:devsim",
    }


def _content_addressed_study(study: dict) -> dict:
    frozen = copy.deepcopy(study)
    source = frozen["inputs"]["full_face_control"]
    for index, name in enumerate(
        (
            "validation_report_sha256",
            "field_bundle_index_sha256",
            "fine_raw_result_sha256",
            "run_inventory_sha256",
        ),
        start=1,
    ):
        source[name] = f"{index:x}" * 64
    return frozen


def _synthetic_manifest(study: dict, study_hash: str) -> dict:
    levels = {}
    for level in study["mesh_levels"]:
        pair = {}
        for short, mode, character in (
            ("partial", "partial-contact", "a"),
            ("control", "full-face-control", "b"),
        ):
            pair[short] = {
                "boundary_mode": mode,
                "si_path": f"meshes/{level['id']}.{short}.si.msh",
                "si_sha256": character * 64,
                "native_path": f"meshes/{level['id']}.{short}.native-cm.msh",
                "native_sha256": character * 64,
                "audit_path": f"meshes/{level['id']}.{short}.audit.json",
                "audit_sha256": character * 64,
                "volume_topology_sha256": "c" * 64,
                "node_count": level["expected_node_count"],
                "tetrahedron_count": level["expected_tetrahedron_count"],
            }
        pair["topology_match"] = True
        levels[level["id"]] = pair
    return {
        "$schema": "../../schemas/partial-contact-3d-mesh-manifest.schema.json",
        "schema_version": "partial-contact-3d-mesh-manifest/v0",
        "study": {"id": study["id"], "sha256": study_hash},
        "levels": levels,
    }


def test_process_plan_and_config_are_exact_and_resource_bound(study: dict) -> None:
    frozen = _content_addressed_study(study)
    from physics_visualisations.io import sha256_json

    study_hash = sha256_json(frozen)
    manifest = _synthetic_manifest(frozen, study_hash)
    source = frozen["inputs"]["full_face_control"]
    admission = {
        "study_sha256": source["study_sha256"],
        "validation_report_sha256": source["validation_report_sha256"],
        "field_bundle_index_sha256": source["field_bundle_index_sha256"],
        "fine_raw_result_sha256": source["fine_raw_result_sha256"],
        "run_inventory_sha256": source["run_inventory_sha256"],
    }
    declarations = _declared_configs(frozen)
    assert [item["id"] for item in declarations] == frozen["execution"]["lane_order"]
    full = declarations[-2]
    config = _build_run_config(frozen, study_hash, full, manifest, admission)
    assert config["id"] == "partial-fine-full"
    assert config["state_ids"] == frozen["state_policy"]["accepted_state_ids"]
    assert config["execution"] == {
        "timeout_class": "fine-full",
        "timeout_s": 86400,
        "maximum_resident_memory_bytes": 28991029248,
        "thread_count": 1,
    }
    mutated = copy.deepcopy(config)
    mutated["execution"]["timeout_s"] += 1
    with pytest.raises(PartialContact3DContractError, match="resource policy"):
        _validate_run_config_semantics(mutated, frozen, study_hash, manifest)


def _synthetic_raw_result(config: dict, study: dict) -> dict:
    zero_vectors = [[0.0, 0.0, 0.0] for _ in range(6)]

    def state(state_id: str, bias: float) -> dict:
        profiles = []
        for line in study["observable_definitions"]["contact_edge_lines"]:
            samples = []
            for index in range(257):
                coordinate = index * 1e-6 / 256
                point = dict(line["fixed_coordinates_m"])
                point[line["axis"]] = coordinate
                samples.append(
                    {
                        "coordinate_m": [point[axis] for axis in "xyz"],
                        "containing_tetrahedron_index": 0,
                        "barycentric_weights": [1.0, 0.0, 0.0, 0.0],
                        "potential_v": bias,
                        "electron_density_per_m3": 1e22,
                        "hole_density_per_m3": 1e16,
                        "electric_field_element_edge_v_per_m": copy.deepcopy(
                            zero_vectors
                        ),
                        "electron_current_density_element_edge_a_per_m2": (
                            copy.deepcopy(zero_vectors)
                        ),
                        "hole_current_density_element_edge_a_per_m2": copy.deepcopy(
                            zero_vectors
                        ),
                        "total_current_density_element_edge_a_per_m2": copy.deepcopy(
                            zero_vectors
                        ),
                    }
                )
            profiles.append(
                {
                    "id": line["id"],
                    "axis": line["axis"],
                    "association_contract": (
                        "node-linear scalars; containing-tetrahedron DEVSIM "
                        "element-edge vectors retained as six local-edge samples"
                    ),
                    "samples": samples,
                }
            )
        current = 0.0 if state_id == "equilibrium" else 1e-12

        def terminal(sign: float, normal: list[float]) -> dict:
            total = sign * current
            return {
                "outward_normal": normal,
                "electron_current_a": 0.6 * total,
                "hole_current_a": 0.4 * total,
                "total_current_a": total,
                "contact_area_m2": 2.5e-13,
                "mean_total_current_density_a_per_m2": total / 2.5e-13,
                "owner": (
                    "DEVSIM get_contact_current electron plus hole continuity equations"
                ),
            }

        return {
            "id": state_id,
            "bias_v": bias,
            "solver": {
                "converged": True,
                "iteration_count": 1,
                "final_absolute_error": 0.0,
                "final_relative_error": 0.0,
                "number_of_equations": 3,
            },
            "minimum_carrier_density_per_m3": 1e16,
            "terminals": {
                "anode": terminal(1.0, [-1.0, 0.0, 0.0]),
                "cathode": terminal(-1.0, [1.0, 0.0, 0.0]),
            },
            "terminal_balance_relative": 0.0,
            "profiles": profiles,
        }

    policy = next(
        level for level in study["mesh_levels"] if level["id"] == config["mesh_level"]
    )
    bias_by_id = {
        state_id: value / 10
        for state_id, value in zip(
            study["state_policy"]["accepted_state_ids"], range(-5, 6), strict=True
        )
    }
    return {
        "$schema": "../../../schemas/partial-contact-3d-raw-result.schema.json",
        "schema_version": "partial-contact-3d-raw-result/v0",
        "study_id": study["id"],
        "study_sha256": config["study"]["sha256"],
        "config_id": config["id"],
        "config_sha256": "d" * 64,
        "boundary_mode": config["boundary_mode"],
        "mesh_level": config["mesh_level"],
        "precision": "extended",
        "solver_tolerance": config["solver_tolerance"],
        "solver": {
            "name": "DEVSIM",
            "version": "2.10.0",
            "extended_precision_capability": True,
        },
        "mesh": {
            "node_count": policy["expected_node_count"],
            "tetrahedron_count": policy["expected_tetrahedron_count"],
            "si_sha256": config["mesh"]["si_sha256"],
            "native_sha256": config["mesh"]["native_sha256"],
            "volume_topology_sha256": config["mesh"]["volume_topology_sha256"],
        },
        "potential_solve": {
            "converged": True,
            "iteration_count": 1,
            "final_absolute_error": 0.0,
            "final_relative_error": 0.0,
            "number_of_equations": 1,
        },
        "states": [
            state(state_id, bias_by_id[state_id]) for state_id in config["state_ids"]
        ],
    }


def test_raw_result_rejects_terminal_mutation_and_gates_vector_identity(
    study: dict,
) -> None:
    frozen = _content_addressed_study(study)
    from physics_visualisations.io import sha256_json

    study_hash = sha256_json(frozen)
    manifest = _synthetic_manifest(frozen, study_hash)
    source = frozen["inputs"]["full_face_control"]
    admission = {
        name: source[name]
        for name in (
            "study_sha256",
            "validation_report_sha256",
            "field_bundle_index_sha256",
            "fine_raw_result_sha256",
            "run_inventory_sha256",
        )
    }
    declaration = _declared_configs(frozen)[0]
    config = _build_run_config(frozen, study_hash, declaration, manifest, admission)
    result = _synthetic_raw_result(config, frozen)
    _validate_raw_result(result, config, frozen, expected_config_sha256="d" * 64)
    mutated = copy.deepcopy(result)
    mutated["states"][1]["terminals"]["anode"]["total_current_a"] *= 2
    with pytest.raises(PartialContact3DContractError, match="electron plus hole"):
        _validate_raw_result(mutated, config, frozen)
    current_mutation = copy.deepcopy(result)
    current_mutation["states"][0]["profiles"][0]["samples"][0][
        "total_current_density_element_edge_a_per_m2"
    ][0][0] = 1.0
    gates = _local_result_gates(current_mutation, frozen)
    identity = next(gate for gate in gates if "component-identity" in gate["id"])
    assert identity["passed"] is False


def test_blocked_run_packages_deterministic_rejected_evidence(
    tmp_path: Path,
) -> None:
    output_dir = tmp_path / "blocked-attempt"
    result = run_study(STUDY_PATH, output_dir)
    assert result["status"] == "rejected"
    assert result["phase"] == "admission"
    assert result["accepted_result_index_present"] is False
    assert not (output_dir / "result-index.json").exists()
    assert (output_dir / "SHA256SUMS").is_file()
    inventory = (output_dir / "SHA256SUMS").read_text(encoding="utf-8")
    assert "execution-report.json" in inventory
    assert "logs/source-admission.log" in inventory
    reopened = validate_existing(STUDY_PATH, output_dir)
    assert reopened == result
    (output_dir / "README.md").write_text("tampered\n", encoding="utf-8")
    with pytest.raises(PartialContact3DContractError, match="SHA256SUMS mismatch"):
        validate_existing(STUDY_PATH, output_dir)


@pytest.mark.integration
def test_partial_topology_probe_has_exact_groups_areas_and_ownership(
    topology_meshes: dict[str, Path], study: dict
) -> None:
    audit = audit_mesh(
        topology_meshes["partial-contact"],
        study,
        study["topology_probe"],
        boundary_mode="partial-contact",
    )
    assert audit["status"] == "topology-probe-passed"
    assert audit["solve_admissible"] is False
    expected = {
        "node_count": 729,
        "tetrahedron_count": 3072,
        "anode_triangle_count": 32,
        "cathode_triangle_count": 32,
        "anode_insulator_triangle_count": 96,
        "cathode_insulator_triangle_count": 96,
        "junction_triangle_count": 128,
        "sidewall_triangle_count": 512,
    }
    assert {key: audit["metrics"][key] for key in expected} == expected
    assert audit["metrics"]["minimum_signed_six_volume_m3"] > 0.0
    areas = audit["metrics"]["physical_group_areas_m2"]
    assert areas["Anode"] == pytest.approx(2.5e-13, rel=1e-12)
    assert areas["Cathode"] == pytest.approx(2.5e-13, rel=1e-12)
    assert areas["AnodeTerminalInsulator"] == pytest.approx(7.5e-13, rel=1e-12)
    assert areas["CathodeTerminalInsulator"] == pytest.approx(7.5e-13, rel=1e-12)


@pytest.mark.integration
def test_paired_control_changes_only_boundary_ownership(
    topology_meshes: dict[str, Path], study: dict
) -> None:
    partial = audit_mesh(
        topology_meshes["partial-contact"],
        study,
        study["topology_probe"],
        boundary_mode="partial-contact",
    )
    control = audit_mesh(
        topology_meshes["full-face-control"],
        study,
        study["topology_probe"],
        boundary_mode="full-face-control",
    )
    assert partial["volume_topology_sha256"] == control["volume_topology_sha256"]
    assert control["metrics"]["anode_triangle_count"] == 128
    assert control["metrics"]["cathode_triangle_count"] == 128
    assert control["metrics"]["physical_group_areas_m2"]["Anode"] == pytest.approx(
        1e-12, rel=1e-12
    )


@pytest.mark.integration
def test_devsim_import_preserves_partial_surface_contacts_without_pde(
    topology_meshes: dict[str, Path], study: dict
) -> None:
    result = probe_devsim_import(
        topology_meshes["partial-contact"],
        study,
        study["topology_probe"],
        boundary_mode="partial-contact",
    )
    assert result["status"] == "imported-no-pde"
    assert result["devsim_version"] == "2.10.0"
    assert result["regions"] == ["bulk"]
    assert result["contacts"] == ["anode", "cathode"]
    assert result["node_count"] == 729
    assert result["pde_models_created"] is False
    assert result["pde_solve_performed"] is False


@pytest.mark.integration
def test_msh_4_1_mutation_fails_before_devsim_import(
    tmp_path: Path, topology_meshes: dict[str, Path], study: dict
) -> None:
    source = topology_meshes["partial-contact"].read_text(encoding="utf-8")
    mutated = tmp_path / "format-4.1.msh"
    mutated.write_text(source.replace("2.2 0 8", "4.1 0 8", 1), encoding="utf-8")
    with pytest.raises(PartialContact3DContractError, match=r"requires ASCII MSH 2\.2"):
        audit_mesh(
            mutated,
            study,
            study["topology_probe"],
            boundary_mode="partial-contact",
        )


@pytest.mark.integration
def test_contact_group_mutation_is_rejected(
    tmp_path: Path, topology_meshes: dict[str, Path], study: dict
) -> None:
    source = topology_meshes["partial-contact"].read_text(encoding="utf-8")
    mutated = tmp_path / "misnamed-contact.msh"
    mutated.write_text(source.replace('"Anode"', '"AnodePatch"', 1), encoding="utf-8")
    with pytest.raises(PartialContact3DContractError, match="physical-group identity"):
        audit_mesh(
            mutated,
            study,
            study["topology_probe"],
            boundary_mode="partial-contact",
        )


@pytest.mark.integration
def test_tetrahedron_orientation_mutation_is_rejected(
    tmp_path: Path, topology_meshes: dict[str, Path], study: dict
) -> None:
    lines = topology_meshes["partial-contact"].read_text(encoding="utf-8").splitlines()
    start = lines.index("$Elements") + 2
    for index in range(start, len(lines)):
        values = lines[index].split()
        if len(values) > 2 and values[1] == "4":
            values[-1], values[-2] = values[-2], values[-1]
            lines[index] = " ".join(values)
            break
    mutated = tmp_path / "reversed-tetrahedron.msh"
    mutated.write_text("\n".join(lines) + "\n", encoding="utf-8")
    with pytest.raises(PartialContact3DContractError, match="orientation/Jacobian"):
        audit_mesh(
            mutated,
            study,
            study["topology_probe"],
            boundary_mode="partial-contact",
        )


@pytest.mark.integration
def test_surface_diagonal_mutation_exposes_nonconformal_boundary_ownership(
    tmp_path: Path, study: dict
) -> None:
    mutated = copy.deepcopy(study)
    mutated["generator"]["surface_arrangement"] = "AlternateRight"
    mesh_path = tmp_path / "alternate-right.msh"
    generate_gmsh_mesh(
        mutated,
        mutated["topology_probe"],
        mesh_path,
        boundary_mode="partial-contact",
    )
    with pytest.raises(
        PartialContact3DContractError,
        match="exterior physical triangle does not have exactly one tetrahedron owner",
    ):
        audit_mesh(
            mesh_path,
            mutated,
            mutated["topology_probe"],
            boundary_mode="partial-contact",
        )
