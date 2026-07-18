include(joinpath(@__DIR__, "v6_support.jl"))

function main()
    length(ARGS) == 3 || error("usage: preflight_v6.jl CONTRACT BASE OUTPUT")
    contract_bytes = read(ARGS[1])
    benchmark_bytes = read(ARGS[2])
    contract = JSON3.read(contract_bytes)
    benchmark = JSON3.read(benchmark_bytes)
    require_contract_v6(contract, benchmark)
    config = load_config(contract, benchmark)
    println(stderr, "stage=double64-system-preflight start")
    flush(stderr)
    system, _, audit, snapshot = build_system_double64_3d(config)
    assert_density_region_equivalence(system)
    initial = VoronoiFVM.unknowns(system.fvmsys)
    eltype(initial) == Double64 || error("Double64 unknown storage not active")
    output = Dict(
        "schema_version" => "charge-transport-direct3d-double64-preflight/v6",
        "status" => "passed-no-solve-preflight",
        "benchmark_sha256" => bytes2hex(sha256(contract_bytes)),
        "base_benchmark_sha256" => bytes2hex(sha256(benchmark_bytes)),
        "value_type" => "Double64",
        "unknown_value_type" => string(eltype(initial)),
        "active_unknown_count" => length(initial),
        "unknown_storage_type" => string(typeof(initial)),
        "physical_data_rewrap_idempotent" => true,
        "physical_snapshot_sha256" => bytes2hex(sha256(codeunits(repr(snapshot)))),
        "systems_constructed" => ["Float64 unsolved scaffold", "Double64 target"],
        "solved_system" => nothing,
        "boundary_audit" => audit,
        "boundary_type_inventory" => boundary_type_inventory(system),
        "equation_system_created" => true,
        "pde_solve_performed" => false,
    )
    write_atomic(ARGS[3], output)
    println(stderr, "stage=double64-system-preflight complete")
    flush(stderr)
    return nothing
end

main()
