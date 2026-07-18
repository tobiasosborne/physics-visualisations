from __future__ import annotations

from pathlib import Path

from jsonschema import Draft202012Validator

from physics_visualisations import (
    charge_transport_3d_equilibrium_v4_evidence as evidence,
)
from physics_visualisations.io import load_json, sha256_bytes, write_json

ROOT = Path(__file__).resolve().parents[1]

BENCHMARK = ROOT / "benchmarks/pn-junction-charge-transport-3d-equilibrium-v4.json"
SCHEMA = ROOT / "schemas/benchmark-charge-transport-3d-equilibrium-v4.schema.json"
V3_BENCHMARK = ROOT / "benchmarks/pn-junction-charge-transport-3d-equilibrium-v3.json"


def test_v4_contract_is_hash_bound_and_changes_only_adapter_boundary_policy() -> None:
    contract = load_json(BENCHMARK)
    schema = load_json(SCHEMA)
    Draft202012Validator.check_schema(schema)
    Draft202012Validator(schema).validate(contract)

    for item in ("support", "preflight", "runner"):
        evidence = contract["integration_mechanics"][item]
        path = ROOT / evidence["path"]
        assert sha256_bytes(path.read_bytes()) == evidence["sha256"]
        assert path.stat().st_size == evidence["byte_length"]
    source = contract["source_evidence"]
    source_path = ROOT / source["path"]
    assert sha256_bytes(source_path.read_bytes()) == source["sha256"]
    assert source_path.stat().st_size == source["byte_length"]
    for evidence in contract["schemas"].values():
        path = ROOT / evidence["path"]
        assert sha256_bytes(path.read_bytes()) == evidence["sha256"]
        assert path.stat().st_size == evidence["byte_length"]

    assert contract["adapter_correction"] == {
        "contact_regions": [1, 2],
        "predecessor_sidewall_region": 0,
        "sidewall_region": 3,
        "sidewall_boundary_type": "InterfaceNone",
        "tensor_bregions": [3, 2, 3, 1, 3, 3],
        "no_zero_boundary_regions": True,
        "set_contact_interface_none_noop_required": True,
        "upstream_patch": False,
    }


def test_v4_preserves_v3_physics_mesh_solver_and_execution_policy() -> None:
    v3 = load_json(V3_BENCHMARK)
    v4 = load_json(BENCHMARK)

    assert v4["geometry"] == v3["geometry"]
    for name, value in v3["mesh"].items():
        assert v4["mesh"][name] == value
    assert v4["state"] == v3["state"]
    assert v4["solver_control"] == v3["solver_control"]
    assert v4["environment"] == v3["environment"]
    assert v4["execution"]["julia_threads"] == v3["execution"]["julia_threads"]
    assert (
        v4["execution"]["process_timeout_s"] == (v3["execution"]["process_timeout_s"])
    )
    assert (
        v4["execution"]["julia_compile_policy"]
        == (v3["execution"]["julia_compile_policy"])
    )
    assert (
        v4["execution"]["network_permitted"] == (v3["execution"]["network_permitted"])
    )


def test_v4_preflight_is_system_api_only_and_probes_exact_interface_none() -> None:
    preflight = (
        ROOT / "references" / "charge_transport" / "direct3d_tracer" / "preflight_v4.jl"
    ).read_text(encoding="utf-8")
    support = (
        ROOT / "references" / "charge_transport" / "direct3d_tracer" / "v4_support.jl"
    ).read_text(encoding="utf-8")

    assert "const BREGION_SIDEWALL = 3" in support
    assert "data.boundaryType[BREGION_SIDEWALL] === InterfaceNone" in support
    assert "BREGION_SIDEWALL" in support
    assert "zero_region_count == 0" in support
    assert "set_contact!(system, BREGION_SIDEWALL; Δu = 0.0)" in preflight
    assert 'pde_solve_performed" => false' in preflight
    assert "equilibrium_solve!" not in preflight
    assert "solve!" not in preflight


def test_v4_runner_is_typed_3d_equilibrium_only() -> None:
    runner = (
        ROOT
        / "references"
        / "charge_transport"
        / "direct3d_tracer"
        / "run_equilibrium_v4.jl"
    ).read_text(encoding="utf-8")
    support = (
        ROOT / "references" / "charge_transport" / "direct3d_tracer" / "v4_support.jl"
    ).read_text(encoding="utf-8")

    assert "struct TracerConfig" in support
    assert "function build_system_3d(config::TracerConfig)" in support
    assert runner.count("equilibrium_solve!(") == 1
    assert "vacancyEnergyCalculation = false" in runner
    assert "checkpoint-system-built.json" in runner
    assert "checkpoint-equilibrium.json" in runner
    assert "get_current_val" not in runner
    assert "integrate_∇TxFlux" not in runner
    assert "evaluate_residual_and_jacobian" not in runner
    assert "forward-0p1V" not in runner


def test_v4_terminal_sealer_publishes_and_reopens_finite_success(
    tmp_path: Path,
) -> None:
    contract = load_json(BENCHMARK)
    preflight = load_json(evidence.DEFAULT_PREFLIGHT_DIR / "preflight.json")
    run_root = tmp_path / "screen"
    (run_root / "logs").mkdir(parents=True)
    (run_root / "raw").mkdir()
    (run_root / "logs" / "solver.stdout.log").write_bytes(b"")
    (run_root / "logs" / "solver.stderr.log").write_text(
        "stage=package-config-load complete\n"
        "stage=build-system-3d start\n"
        "stage=build-system-3d complete\n"
        "stage=equilibrium-3d start\n"
        "stage=equilibrium-3d complete\n"
        "\tElapsed (wall clock) time (h:mm:ss or m:ss): 1:04.25\n"
        "\tExit status: 0\n",
        encoding="utf-8",
    )
    benchmark_sha256 = sha256_bytes(BENCHMARK.read_bytes())
    checkpoint = {
        "schema_version": "charge-transport-direct3d-checkpoint/v4",
        "stage": "system-built",
        "benchmark_sha256": benchmark_sha256,
        "base_benchmark_sha256": contract["base_benchmark"]["sha256"],
        "mesh_owner": "ExtendableGrids.simplexgrid",
        "custom_connectivity": False,
        "boundary_audit": preflight["boundary_audit"],
        "boundary_type_inventory": preflight["boundary_type_inventory"],
        "equation_system_created": True,
        "pde_solve_started": False,
    }
    result = {
        "schema_version": "charge-transport-direct3d-equilibrium/v4",
        "status": "backend-finite-equilibrium",
        "claim_level": "backend-finite-equilibrium-only-not-physics-acceptance",
        "benchmark_sha256": benchmark_sha256,
        "base_benchmark_sha256": contract["base_benchmark"]["sha256"],
        "mesh_owner": "ExtendableGrids.simplexgrid",
        "boundary_audit": preflight["boundary_audit"],
        "boundary_type_inventory": preflight["boundary_type_inventory"],
        "value_type": "Float64",
        "vacancy_energy_calculation": False,
        "finite_active_unknown_count": 204,
        "total_active_unknown_count": 204,
        "potential_min_v": -0.5,
        "potential_max_v": 0.5,
        "biased_state_solved": False,
        "current_evaluated": False,
        "residual_recomputed": False,
    }
    write_json(run_root / "raw" / "checkpoint-system-built.json", checkpoint)
    write_json(run_root / "raw" / "checkpoint-equilibrium.json", result)
    write_json(run_root / "raw" / "result.json", result)

    report = evidence.seal_screen(BENCHMARK, run_root)
    reopened = evidence.validate_screen(BENCHMARK, run_root / "report.json")

    assert report["status"] == "backend-finite-equilibrium"
    assert reopened == report
    assert report["execution"]["elapsed_wall_s"] == 64.25
    assert (run_root / "SHA256SUMS").is_file()
