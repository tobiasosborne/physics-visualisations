include(joinpath(@__DIR__, "v4_support.jl"))

function main()
    length(ARGS) == 3 || error("usage: run_equilibrium_v4.jl CONTRACT BASE OUTPUT_DIR")
    contract_bytes = read(ARGS[1])
    benchmark_bytes = read(ARGS[2])
    contract = JSON3.read(contract_bytes)
    benchmark = JSON3.read(benchmark_bytes)
    require_contract(contract, benchmark)
    config = load_config(contract, benchmark)
    println(stderr, "stage=package-config-load complete")
    flush(stderr)
    ispath(ARGS[3]) && error("refusing to use existing output directory: $(ARGS[3])")
    mkdir(ARGS[3])

    println(stderr, "stage=build-system-3d start")
    flush(stderr)
    system, grid, audit = build_system_3d(config)
    write_atomic(
        joinpath(ARGS[3], "checkpoint-system-built.json"),
        Dict(
            "schema_version" => "charge-transport-direct3d-checkpoint/v4",
            "stage" => "system-built",
            "benchmark_sha256" => bytes2hex(sha256(contract_bytes)),
            "base_benchmark_sha256" => bytes2hex(sha256(benchmark_bytes)),
            "mesh_owner" => "ExtendableGrids.simplexgrid",
            "custom_connectivity" => false,
            "boundary_audit" => audit,
            "boundary_type_inventory" => boundary_type_inventory(system),
            "equation_system_created" => true,
            "pde_solve_started" => false,
        ),
    )
    println(stderr, "stage=build-system-3d complete")
    println(stderr, "stage=equilibrium-3d start")
    flush(stderr)

    solution = equilibrium_solve!(
        system;
        control = solver_control(contract),
        nonlinear_steps = Float64(contract.solver_control.equilibrium_homotopy_steps),
        vacancyEnergyCalculation = false,
    )
    finite_count = count(isfinite, solution)
    total_count = length(solution)
    finite_count == total_count || error("non-finite active equilibrium unknown")
    potential = solution[system.fvmsys.physics.data.index_psi, :]
    minimum_potential = minimum(potential)
    maximum_potential = maximum(potential)
    isfinite(minimum_potential) || error("non-finite minimum potential")
    isfinite(maximum_potential) || error("non-finite maximum potential")
    result = Dict(
        "schema_version" => "charge-transport-direct3d-equilibrium/v4",
        "status" => "backend-finite-equilibrium",
        "claim_level" => "backend-finite-equilibrium-only-not-physics-acceptance",
        "benchmark_sha256" => bytes2hex(sha256(contract_bytes)),
        "base_benchmark_sha256" => bytes2hex(sha256(benchmark_bytes)),
        "mesh_owner" => "ExtendableGrids.simplexgrid",
        "boundary_audit" => audit,
        "boundary_type_inventory" => boundary_type_inventory(system),
        "value_type" => "Float64",
        "vacancy_energy_calculation" => false,
        "finite_active_unknown_count" => finite_count,
        "total_active_unknown_count" => total_count,
        "potential_min_v" => Float64(minimum_potential),
        "potential_max_v" => Float64(maximum_potential),
        "biased_state_solved" => false,
        "current_evaluated" => false,
        "residual_recomputed" => false,
    )
    write_atomic(joinpath(ARGS[3], "checkpoint-equilibrium.json"), result)
    write_atomic(joinpath(ARGS[3], "result.json"), result)
    println(stderr, "stage=equilibrium-3d complete")
    flush(stderr)
    return nothing
end

main()
