include(joinpath(@__DIR__, "v6_support.jl"))

function main()
    length(ARGS) == 3 || error("usage: run_tracer_v6.jl CONTRACT BASE OUTPUT_DIR")
    contract_bytes = read(ARGS[1])
    benchmark_bytes = read(ARGS[2])
    contract = JSON3.read(contract_bytes)
    benchmark = JSON3.read(benchmark_bytes)
    require_contract_v6(contract, benchmark)
    config = load_config(contract, benchmark)
    println(stderr, "stage=package-config-load complete")
    flush(stderr)
    ispath(ARGS[3]) && error("refusing to use existing output directory: $(ARGS[3])")
    mkdir(ARGS[3])

    println(stderr, "stage=build-system-3d start")
    flush(stderr)
    system, grid, audit, _ = build_system_double64_3d(config)
    assert_density_region_equivalence(system)
    write_atomic(
        joinpath(ARGS[3], "checkpoint-system-built.json"),
        Dict(
            "schema_version" => "charge-transport-direct3d-checkpoint/v6",
            "stage" => "system-built",
            "benchmark_sha256" => bytes2hex(sha256(contract_bytes)),
            "base_benchmark_sha256" => bytes2hex(sha256(benchmark_bytes)),
            "mesh_owner" => "ExtendableGrids.simplexgrid",
            "custom_connectivity" => false,
            "boundary_audit" => audit,
            "boundary_type_inventory" => boundary_type_inventory(system),
            "equation_system_created" => true,
            "pde_solve_started" => false,
            "value_type" => "Double64",
        ),
    )
    println(stderr, "stage=build-system-3d complete")
    println(stderr, "stage=equilibrium-3d start")
    flush(stderr)
    control = solver_control(contract)
    equilibrium = equilibrium_solve!(
        system;
        control,
        nonlinear_steps = Float64(contract.solver_control.equilibrium_homotopy_steps),
        vacancyEnergyCalculation = false,
    )
    all(isfinite, equilibrium) || error("non-finite equilibrium unknown")
    equilibrium_state = extract_state_double64_3d(
        "equilibrium",
        0.0,
        equilibrium,
        system,
        grid,
        config,
    )
    write_atomic(
        joinpath(ARGS[3], "checkpoint-equilibrium.json"),
        Dict(
            "schema_version" => "charge-transport-direct3d-state-checkpoint/v6",
            "benchmark_sha256" => bytes2hex(sha256(contract_bytes)),
            "state" => equilibrium_state,
            "biased_state_solved" => false,
        ),
    )
    println(stderr, "stage=equilibrium-3d complete")
    println(stderr, "stage=forward-0p1V-3d start")
    flush(stderr)

    set_contact!(system, BREGION_ANODE; Δu = 0.1)
    set_contact!(system, BREGION_CATHODE; Δu = 0.0)
    forward = ChargeTransport.solve(system; inival = equilibrium, control)
    all(isfinite, forward) || error("non-finite forward unknown")
    forward_state = extract_state_double64_3d(
        "forward-0p1V",
        0.1,
        forward,
        system,
        grid,
        config,
    )
    result = Dict(
        "schema_version" => "charge-transport-direct3d-tracer-result/v6",
        "status" => "solver-finite-biased-tracer",
        "claim_level" => "bounded-single-mesh-biased-direct3d-tracer",
        "benchmark_sha256" => bytes2hex(sha256(contract_bytes)),
        "base_benchmark_sha256" => bytes2hex(sha256(benchmark_bytes)),
        "mesh_owner" => "ExtendableGrids.simplexgrid",
        "boundary_audit" => audit,
        "boundary_type_inventory" => boundary_type_inventory(system),
        "value_type" => "Double64",
        "precision_policy" => Dict(
            "unknown_assembly_algebra" => "Double64",
            "physical_parameter_source" => "Float64",
            "json_scientific_export" => "Float64 rounded once after diagnostics",
            "double64_is_ieee_binary128" => false,
        ),
        "vacancy_energy_calculation" => false,
        "current_unit_policy" => Dict(
            "integrated" => "A",
            "density" => "A/m^2",
            "area_m2" => config.width_m * config.depth_m,
            "density_conversion" =>
                "integrated current divided exactly once by width_m*depth_m",
        ),
        "states" => [equilibrium_state, forward_state],
    )
    write_atomic(joinpath(ARGS[3], "checkpoint-forward-0p1V.json"), result)
    write_atomic(joinpath(ARGS[3], "result.json"), result)
    println(stderr, "stage=forward-0p1V-3d complete")
    flush(stderr)
    return nothing
end

main()
