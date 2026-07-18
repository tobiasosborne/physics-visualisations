include(joinpath(@__DIR__, "v4_support.jl"))

function main()
    length(ARGS) == 3 || error("usage: preflight_v4.jl CONTRACT BASE OUTPUT")
    ispath(ARGS[3]) && error("refusing to overwrite preflight output: $(ARGS[3])")
    contract_bytes = read(ARGS[1])
    benchmark_bytes = read(ARGS[2])
    contract = JSON3.read(contract_bytes)
    benchmark = JSON3.read(benchmark_bytes)
    require_contract(contract, benchmark)
    config = load_config(contract, benchmark)
    println(stderr, "stage=package-config-load complete")
    flush(stderr)

    println(stderr, "stage=build-system-3d start")
    flush(stderr)
    system, grid, audit = build_system_3d(config)
    println(stderr, "stage=build-system-3d complete")
    flush(stderr)

    grid[NumBFaceRegions] == 3 || error("boundary region count changed")
    sort!(unique(grid[BFaceRegions])) == [1, 2, 3] ||
        error("boundary region inventory changed")
    count(==(0), grid[BFaceRegions]) == 0 || error("zero boundary region retained")
    length(system.data.boundaryType) == 3 || error("boundaryType length changed")
    system.data.boundaryType[BREGION_ANODE] === OhmicContact ||
        error("anode is not OhmicContact")
    system.data.boundaryType[BREGION_CATHODE] === OhmicContact ||
        error("cathode is not OhmicContact")
    system.data.boundaryType[BREGION_SIDEWALL] === InterfaceNone ||
        error("sidewall is not InterfaceNone")

    contact_voltage_before = copy(system.data.params.contactVoltage)
    boundary_type_before = copy(system.data.boundaryType)
    set_contact!(system, BREGION_SIDEWALL; Δu = 0.0)
    system.data.params.contactVoltage == contact_voltage_before ||
        error("InterfaceNone set_contact! changed contact voltage")
    system.data.boundaryType == boundary_type_before ||
        error("InterfaceNone set_contact! changed boundary type")
    println(stderr, "stage=interface-none-api-probe complete")
    flush(stderr)

    write_atomic(
        ARGS[3],
        Dict(
            "schema_version" => "charge-transport-direct3d-preflight/v4",
            "status" => "passed-no-solve-api-preflight",
            "claim_level" => "system-and-boundary-api-only-no-pde-solve",
            "benchmark_sha256" => bytes2hex(sha256(contract_bytes)),
            "base_benchmark_sha256" => bytes2hex(sha256(benchmark_bytes)),
            "mesh_owner" => "ExtendableGrids.simplexgrid",
            "custom_connectivity" => false,
            "equation_system_created" => true,
            "pde_solve_performed" => false,
            "boundary_audit" => audit,
            "boundary_type_inventory" => boundary_type_inventory(system),
            "interface_none_set_contact_noop" => true,
            "vacancy_energy_calculation" => false,
            "biased_state_solved" => false,
            "current_evaluated" => false,
            "residual_recomputed" => false,
        ),
    )
    println(stderr, "stage=preflight-output complete")
    flush(stderr)
    return nothing
end

main()
