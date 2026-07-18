using ChargeTransport
using JSON3
using SHA
using Test
using VoronoiFVM

const HERE = dirname(@__DIR__)
const ROOT = normpath(joinpath(HERE, "..", ".."))
const REFERENCE_PATH = joinpath(HERE, "output", "reference-samples.json")
const REPORT_PATH = joinpath(HERE, "output", "comparison-report.json")
const BENCHMARK_PATH = joinpath(ROOT, "benchmarks", "pn-junction-1d-v0.json")

@testset "pinned environment" begin
    @test VERSION == v"1.12.5"
    @test Base.pkgversion(ChargeTransport) == v"1.8.0"
    @test Base.pkgversion(VoronoiFVM) == v"3.5.0"
end

@testset "reference artifact integrity and semantics" begin
    reference = JSON3.read(read(REFERENCE_PATH))
    @test reference.schema_version == "charge-transport-reference-samples/v0"
    @test reference.benchmark.id == "pn-junction-1d-v0"
    @test reference.benchmark.source_sha256 == bytes2hex(sha256(read(BENCHMARK_PATH)))
    @test reference.environment.julia_threads == 1
    @test reference.environment.packages.ChargeTransport == "1.8.0"
    @test reference.environment.packages.VoronoiFVM == "3.5.0"
    @test reference.model_mapping.units == "SI at benchmark, solver, and output boundaries"
    @test length(reference.states) == 2
    @test length(reference.unpolished_states) == 2

    for state in reference.states
        fields = state.fields
        @test state.solver_converged
        @test length(fields.x_m) == reference.mesh.node_count
        @test length(fields.edge_x_m) == reference.mesh.cell_count
        @test length(fields.total_current_density_a_per_m2) == reference.mesh.cell_count
        @test all(isfinite, fields.potential_v)
        @test all(value -> isfinite(value) && value > 0, fields.electron_density_per_m3)
        @test all(value -> isfinite(value) && value > 0, fields.hole_density_per_m3)
        @test all(isfinite, fields.total_current_density_a_per_m2)
    end

    gate_pass = all(gate -> gate.passed, reference.local_validation.gates)
    @test reference.local_validation.passed == gate_pass
    @test (reference.status == "reference-local-gates-passed-comparison-pending") == gate_pass
end

@testset "comparison report is honest" begin
    report = JSON3.read(read(REPORT_PATH))
    @test report.schema_version == "cross-solver-comparison/v0"
    @test report.benchmark_id == "pn-junction-1d-v0"
    @test report.common_grid.count == 201
    @test report.status == (all(gate -> gate.passed, report.gates) ? "accepted" : "rejected")
    @test any(gate -> gate.id == "forward-0p1V-total-current-profile", report.gates)
end
