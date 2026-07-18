include(joinpath(@__DIR__, "v6_evidence_v1_audit.jl"))

function main()
    length(ARGS) == 3 ||
        error("usage: preflight_v6_evidence_v1.jl V6_CONTRACT BASE OUTPUT")
    contract_bytes = read(ARGS[1])
    benchmark_bytes = read(ARGS[2])
    contract = JSON3.read(contract_bytes)
    benchmark = JSON3.read(benchmark_bytes)
    require_contract_v6(contract, benchmark)
    config = load_config(contract, benchmark)
    println(stderr, "stage=complete-double64-evidence-preflight start")
    flush(stderr)
    audit = build_system_double64_evidence_v1(config)
    output = Dict(
        "schema_version" =>
            "charge-transport-direct3d-double64-evidence-preflight/v1",
        "status" => "passed-complete-no-solve-preflight",
        "benchmark_sha256" => bytes2hex(sha256(contract_bytes)),
        "base_benchmark_sha256" => bytes2hex(sha256(benchmark_bytes)),
        "pde_solve_performed" => false,
        "audit" => audit,
    )
    write_atomic(ARGS[3], output)
    println(stderr, "stage=complete-double64-evidence-preflight complete")
    flush(stderr)
    return nothing
end

main()
