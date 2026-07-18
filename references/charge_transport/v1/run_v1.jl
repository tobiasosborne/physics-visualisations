using DoubleFloats

include(joinpath(@__DIR__, "..", "run_reference.jl"))

const V1_ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))
const BASE_BENCHMARK_PATH = joinpath(V1_ROOT, "benchmarks", "pn-junction-1d-v0.json")
const SWEEP_SPEC_PATH = joinpath(V1_ROOT, "benchmarks", "pn-junction-1d-dc-sweep-v0.json")
const PRODUCTION_SWEEP_PATH = joinpath(
    V1_ROOT,
    "runs",
    "2026-07-16-pn-junction-dc-sweep-v0",
    "field-bundle.json",
)
const OUTPUT_DIR = joinpath(@__DIR__, "output")

const MESH_LEVELS = [
    (id = "coarse", spacing_scale = 0.5),
    (id = "medium", spacing_scale = 0.25),
    (id = "fine", spacing_scale = 0.125),
]

function v1_control()
    control = ChargeTransport.SolverControl()
    control.verbose = ""
    control.abstol = 1.0e-12
    control.reltol = 1.0e-12
    control.maxiters = 100
    control.tol_round = 1.0e-8
    control.max_round = 5
    control.damp_initial = 0.5
    return control
end

function v1_equilibrium_correction_control()
    control = v1_control()
    control.abstol = 1.0e-14
    control.reltol = 1.0e-14
    control.tol_round = 1.0e-12
    control.max_round = 50
    control.tol_mono = 1.0e-6
    return control
end

function declared_cuts(length_m, junction_m)
    global_cuts = [length_m * (index + 0.5) / 80 for index in 0:79]
    junction_cuts = collect((junction_m - 5.0e-7):1.0e-8:(junction_m + 5.0e-7))
    micro_offsets = [-5.0e-9, -2.0e-9, -1.0e-9, -5.0e-10, 0.0, 5.0e-10, 1.0e-9, 2.0e-9, 5.0e-9]
    micro_cuts = junction_m .+ micro_offsets
    return sort!(unique(filter(x -> 0.0 < x < length_m, vcat(global_cuts, junction_cuts, micro_cuts))))
end

function cut_current_profiles(ctsys, solution, coord, cuts)
    value_type = eltype(solution)
    test_function = zeros(value_type, length(coord))
    jn = zeros(Float64, length(cuts))
    jp = zeros(Float64, length(cuts))
    for (icut, position) in enumerate(cuts)
        edge = clamp(searchsortedlast(coord, position), 1, length(coord) - 1)
        fill!(test_function, zero(value_type))
        test_function[(edge + 1):end] .= one(value_type)
        integrated = VoronoiFVM.integrate_∇TxFlux(ctsys.fvmsys, test_function, solution)
        jn[icut] = -Float64(integrated[IPHIN])
        jp[icut] = -Float64(integrated[IPHIP])
    end
    return jn, jp
end

function assembled_residual_metric(ctsys, solution, current_scale)
    residual, _ = VoronoiFVM.evaluate_residual_and_jacobian(
        ctsys.fvmsys,
        solution;
        embed = 1.0,
    )
    total = residual[IPHIN, 2:(end - 1)] .+ residual[IPHIP, 2:(end - 1)]
    maximum_absolute = maximum(abs, total)
    return Dict(
        "interior_total_carrier_residual_max_abs" => Float64(maximum_absolute),
        "interior_total_carrier_residual_relative" => Float64(maximum_absolute / current_scale),
        "definition" => "max interior abs(assembled electron residual + assembled hole residual) / current scale",
    )
end

function v1_extract_state(state, solution, ctsys, coord, benchmark, cuts)
    data = ctsys.fvmsys.physics.data
    psi = collect(Float64, solution[data.index_psi, :])
    n = collect(Float64, carrier_density(solution, ctsys, IPHIN))
    p = collect(Float64, carrier_density(solution, ctsys, IPHIP))
    jn, jp = cut_current_profiles(ctsys, solution, coord, cuts)
    total = jn .+ jp
    terminal = -Float64(get_current_val(ctsys, solution))
    scale = max(maximum(abs, total), abs(terminal), floatmin(Float64))
    residual = assembled_residual_metric(ctsys, solution, scale)
    return Dict(
        "id" => String(state.id),
        "bias" => Dict(
            "anode_v" => Float64(state.anode_bias_v),
            "cathode_v" => Float64(state.cathode_bias_v),
            "definition" => "V_anode_minus_V_cathode",
        ),
        "solver_converged" => true,
        "fields" => Dict(
            "x_m" => coord,
            "potential_v" => psi,
            "electron_density_per_m3" => n,
            "hole_density_per_m3" => p,
            "cut_x_m" => cuts,
            "electron_current_density_a_per_m2" => jn,
            "hole_current_density_a_per_m2" => jp,
            "total_current_density_a_per_m2" => total,
        ),
        "terminal_current_density_a_per_m2" => terminal,
        "diagnostics" => Dict(
            "minimum_electron_density_per_m3" => minimum(n),
            "minimum_hole_density_per_m3" => minimum(p),
            "cut_current_max_abs_a_per_m2" => maximum(abs, total),
            "cut_current_uniformity_relative" => (maximum(total) - minimum(total)) / scale,
            "terminal_to_cut_mean_relative" => abs(terminal - sum(total) / length(total)) / scale,
            "assembled_residual" => residual,
        ),
    )
end

function solve_states(benchmark, states; value_type, spacing_scale)
    ctsys, coord = build_system(benchmark; valuetype = value_type, spacing_scale)
    cuts = declared_cuts(
        Float64(benchmark.geometry.length_m),
        Float64(benchmark.geometry.junction_position_m),
    )
    control = v1_control()
    equilibrium = equilibrium_solve!(ctsys; control, nonlinear_steps = 20.0)
    equilibrium = correction_solves(
        ctsys,
        equilibrium,
        v1_equilibrium_correction_control();
        passes = 4,
    )
    all(isfinite, equilibrium) || error("non-finite equilibrium solution")

    by_bias = Dict(Float64(state.anode_bias_v) => state for state in states)
    haskey(by_bias, 0.0) || error("state set must contain equilibrium")
    extracted_by_bias = Dict{Float64, Any}(
        0.0 => v1_extract_state(by_bias[0.0], equilibrium, ctsys, coord, benchmark, cuts),
    )

    function solve_branch!(targets, direction)
        previous = equilibrium
        current_bias = 0.0
        for target_bias in targets
            while direction > 0 ? current_bias < target_bias : current_bias > target_bias
                next_bias = direction > 0 ?
                    min(target_bias, current_bias + 0.1) :
                    max(target_bias, current_bias - 0.1)
                println(
                    "solve value_type=$value_type nodes=$(length(coord)) " *
                    "continuation_bias_v=$next_bias target_bias_v=$target_bias",
                )
                set_contact!(ctsys, BREGION_ANODE; Δu = next_bias)
                set_contact!(ctsys, BREGION_CATHODE; Δu = 0.0)
                try
                    previous = ChargeTransport.solve(ctsys; inival = previous, control)
                catch err
                    error(
                        "solve failed for value_type=$value_type nodes=$(length(coord)) " *
                        "at continuation bias $next_bias V toward $target_bias V: " *
                        sprint(showerror, err),
                    )
                end
                all(isfinite, previous) || error("non-finite solution at $next_bias V")
                current_bias = next_bias
            end
            extracted_by_bias[target_bias] = v1_extract_state(
                by_bias[target_bias],
                previous,
                ctsys,
                coord,
                benchmark,
                cuts,
            )
        end
    end

    solve_branch!(sort(filter(>(0.0), collect(keys(by_bias)))), 1)
    solve_branch!(sort(filter(<(0.0), collect(keys(by_bias))); rev = true), -1)

    extracted = [extracted_by_bias[Float64(state.anode_bias_v)] for state in states]
    return Dict(
        "precision" => string(value_type),
        "mesh" => Dict(
            "generator" => "independent mirrored geometric 1D recipe",
            "spacing_scale_from_v0" => spacing_scale,
            "node_count" => length(coord),
            "cell_count" => length(coord) - 1,
            "minimum_spacing_m" => minimum(diff(coord)),
            "maximum_spacing_m" => maximum(diff(coord)),
            "junction_aligned" => any(==(Float64(benchmark.geometry.junction_position_m)), coord),
        ),
        "cut_recipe" => Dict(
            "count" => length(cuts),
            "global" => "80 uniform cell-centre cuts",
            "junction" => "10 nm spacing from junction +/-0.5 um plus sub-5 nm offsets",
            "current_source" => "VoronoiFVM.integrate_∇TxFlux",
        ),
        "solver_policy" => Dict(
            "equilibrium_homotopy_steps" => 20,
            "equilibrium_correction_passes" => 4,
            "equilibrium_correction_absolute_tolerance" => 1.0e-14,
            "equilibrium_correction_relative_tolerance" => 1.0e-14,
            "bias_continuation_max_step_v" => 0.1,
        ),
        "states" => extracted,
    )
end

function interpolate(x, values, sample)
    index = clamp(searchsortedlast(x, sample), 1, length(x) - 1)
    weight = (sample - x[index]) / (x[index + 1] - x[index])
    return values[index] + weight * (values[index + 1] - values[index])
end

function compare_state_levels(coarser_state, finer_state, length_m)
    common = [length_m * index / 200 for index in 0:200]
    metrics = Dict{String, Any}()
    for (field, transform, unit) in (
        ("potential_v", identity, "V"),
        ("electron_density_per_m3", log10, "decades"),
        ("hole_density_per_m3", log10, "decades"),
    )
        errors = [
            abs(
                transform(interpolate(coarser_state["fields"]["x_m"], coarser_state["fields"][field], x)) -
                    transform(interpolate(finer_state["fields"]["x_m"], finer_state["fields"][field], x)),
            ) for x in common
        ]
        metrics[field] = Dict("max_abs_change" => maximum(errors), "unit" => unit)
    end
    coarse_current = abs(coarser_state["terminal_current_density_a_per_m2"])
    fine_current = abs(finer_state["terminal_current_density_a_per_m2"])
    metrics["terminal_current"] = Dict(
        "relative_change" => abs(coarse_current - fine_current) /
            max(coarse_current, fine_current, floatmin(Float64)),
        "coarser_a_per_m2" => coarse_current,
        "finer_a_per_m2" => fine_current,
    )
    return metrics
end

function compare_levels(coarser, finer, length_m)
    finer_ids = Set(state["id"] for state in finer["states"])
    coarser_ids = Set(state["id"] for state in coarser["states"])
    finer_ids == coarser_ids || error("mesh levels do not contain the same state IDs")
    return Dict(
        state_id => compare_state_levels(
            only(filter(state -> state["id"] == state_id, coarser["states"])),
            only(filter(state -> state["id"] == state_id, finer["states"])),
            length_m,
        ) for state_id in sort!(collect(finer_ids))
    )
end

function environment_record()
    return Dict(
        "julia_version" => string(VERSION),
        "julia_threads" => Threads.nthreads(),
        "packages" => Dict(
            "ChargeTransport" => string(Base.pkgversion(ChargeTransport)),
            "DoubleFloats" => string(Base.pkgversion(DoubleFloats)),
            "ExtendableGrids" => string(Base.pkgversion(ExtendableGrids)),
            "JSON3" => string(Base.pkgversion(JSON3)),
            "VoronoiFVM" => string(Base.pkgversion(VoronoiFVM)),
        ),
    )
end

function envelope(kind, benchmark_bytes, sweep_bytes, body)
    return Dict(
        "schema_version" => "charge-transport-reference-v1/$kind",
        "status" => "evidence-produced-validation-required",
        "generated_at_utc" => Dates.format(now(UTC), dateformat"yyyy-mm-ddTHH:MM:SS.sssZ"),
        "inputs" => Dict(
            "base_benchmark" => Dict(
                "path" => "benchmarks/pn-junction-1d-v0.json",
                "sha256" => bytes2hex(sha256(benchmark_bytes)),
            ),
            "sweep_spec" => Dict(
                "path" => "benchmarks/pn-junction-1d-dc-sweep-v0.json",
                "sha256" => bytes2hex(sha256(sweep_bytes)),
            ),
            "production_sweep" => Dict(
                "path" => "runs/2026-07-16-pn-junction-dc-sweep-v0/field-bundle.json",
                "sha256" => bytes2hex(sha256(read(PRODUCTION_SWEEP_PATH))),
            ),
        ),
        "environment" => environment_record(),
        "model_mapping" => Dict(
            "units" => "SI throughout",
            "statistics" => "Boltzmann",
            "intrinsic_density" => "Nc=Nv=ni, Ec=Ev=0",
            "recombination" => "SRH, n1=p1=ni",
            "value_type_seam" => "ChargeTransport.System kwargs -> VoronoiFVM.System valuetype",
            "float64_export" => "Double64 scientific values rounded once on JSON export",
        ),
        "body" => body,
    )
end

function write_json(name, value)
    mkpath(OUTPUT_DIR)
    destination = joinpath(OUTPUT_DIR, name)
    pending = destination * ".pending"
    open(pending, "w") do io
        JSON3.pretty(io, value)
        write(io, '\n')
    end
    mv(pending, destination; force = true)
    println("wrote $destination")
end

function run_probe(benchmark, benchmark_bytes, sweep_bytes)
    states = [benchmark.states[1], benchmark.states[2]]
    float64_result = solve_states(benchmark, states; value_type = Float64, spacing_scale = 20.0)
    double64_result = solve_states(benchmark, states; value_type = Double64, spacing_scale = 20.0)
    write_json(
        "precision-probe.json",
        envelope("precision-probe-v0", benchmark_bytes, sweep_bytes, Dict(
            "purpose" => "same-mesh Float64/Double64 integration-seam diagnostic, not accuracy acceptance",
            "Float64" => float64_result,
            "Double64" => double64_result,
        )),
    )
end

function run_study(benchmark, sweep_spec, benchmark_bytes, sweep_bytes)
    study_ids = Set(["equilibrium", "forward-0p1V", "forward-0p5V"])
    states = filter(state -> String(state.id) in study_ids, sweep_spec.states)
    Set(String(state.id) for state in states) == study_ids || error("refinement study states are missing")
    levels = [
        merge(Dict("id" => level.id), solve_states(
            benchmark,
            states;
            value_type = Double64,
            spacing_scale = level.spacing_scale,
        )) for level in MESH_LEVELS
    ]
    length_m = Float64(benchmark.geometry.length_m)
    comparisons = [
        Dict(
            "coarser" => levels[index]["id"],
            "finer" => levels[index + 1]["id"],
            "metrics" => compare_levels(levels[index], levels[index + 1], length_m),
        ) for index in 1:(length(levels) - 1)
    ]
    write_json(
        "mesh-study.json",
        envelope("mesh-study-v0", benchmark_bytes, sweep_bytes, Dict(
            "levels" => levels,
            "successive_comparisons" => comparisons,
            "terminal_current_relative_target" => 5.0e-3,
            "local_current_uniformity_target" => 1.0e-6,
            "assembled_total_residual_relative_target" => 1.0e-6,
        )),
    )
end

function run_sweep(benchmark, sweep_spec, benchmark_bytes, sweep_bytes)
    result = solve_states(
        benchmark,
        sweep_spec.states;
        value_type = Double64,
        spacing_scale = 0.125,
    )
    write_json(
        "reference-sweep.json",
        envelope("sweep-v0", benchmark_bytes, sweep_bytes, Dict(
            "sweep_id" => String(sweep_spec.id),
            "state_order" => [String(state.id) for state in sweep_spec.states],
            "reference" => result,
            "local_current_uniformity_target" => 1.0e-6,
            "assembled_total_residual_relative_target" => 1.0e-6,
        )),
    )
end

function main()
    length(ARGS) == 1 || error("usage: run_v1.jl probe|study|sweep|all")
    mode = only(ARGS)
    mode in ("probe", "study", "sweep", "all") || error("unknown mode: $mode")
    benchmark_bytes = read(BASE_BENCHMARK_PATH)
    sweep_bytes = read(SWEEP_SPEC_PATH)
    benchmark = JSON3.read(benchmark_bytes)
    sweep_spec = JSON3.read(sweep_bytes)
    require_contract(benchmark)
    sweep_spec.base_benchmark.id == benchmark.id || error("sweep/base benchmark mismatch")
    isfile(PRODUCTION_SWEEP_PATH) || error("accepted production sweep is unavailable")
    production = JSON3.read(read(PRODUCTION_SWEEP_PATH))
    production.validation.status == "accepted" || error("production sweep is not accepted by project validation")

    mode in ("probe", "all") && run_probe(benchmark, benchmark_bytes, sweep_bytes)
    mode in ("study", "all") && run_study(benchmark, sweep_spec, benchmark_bytes, sweep_bytes)
    mode in ("sweep", "all") && run_sweep(benchmark, sweep_spec, benchmark_bytes, sweep_bytes)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
