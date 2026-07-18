using ChargeTransport
using Dates
using ExtendableGrids
using JSON3
using SHA
using VoronoiFVM

const IPHIN = 1
const IPHIP = 2
const NCARRIERS = 2
const REGION_P = 1
const REGION_N = 2
const BREGION_ANODE = 1
const BREGION_CATHODE = 2

function require_contract(benchmark)
    benchmark.id == "pn-junction-1d-v0" || error("unsupported benchmark id: $(benchmark.id)")
    benchmark.physics.statistics == "maxwell-boltzmann" || error("reference requires Maxwell-Boltzmann statistics")
    benchmark.physics.transport == "bipolar-drift-diffusion" || error("reference requires bipolar drift-diffusion")
    benchmark.physics.mobility == "constant" || error("reference requires constant mobility")
    benchmark.physics.recombination == "srh" || error("reference requires SRH recombination")
    benchmark.doping.profile == "abrupt" || error("reference requires abrupt doping")
    benchmark.doping.ionisation == "complete" || error("reference requires complete ionisation")
    benchmark.contacts.anode.boundary_condition == "ideal-ohmic" || error("reference requires ideal-ohmic anode")
    benchmark.contacts.cathode.boundary_condition == "ideal-ohmic" || error("reference requires ideal-ohmic cathode")
    benchmark.contacts.voltage_definition == "V_anode_minus_V_cathode" || error("unexpected voltage convention")
    return nothing
end

function outward_widths(half_length, hmin, hmax; growth = 1.08)
    widths = Float64[]
    remaining = Float64(half_length)
    h = Float64(hmin)
    while remaining > hmax
        width = min(h, hmax)
        push!(widths, width)
        remaining -= width
        h = min(growth * h, hmax)
    end
    if remaining < hmin && !isempty(widths)
        widths[end] += remaining
    else
        push!(widths, remaining)
    end
    return widths
end

function reference_coordinates(length_m, junction_m, hmin_m, hmax_m)
    isapprox(junction_m, length_m / 2; atol = eps(length_m), rtol = 0.0) ||
        error("v0 reference mesh currently requires the frozen symmetric junction")
    widths = outward_widths(junction_m, hmin_m, hmax_m)
    right = junction_m .+ cumsum(widths)
    left = junction_m .- reverse(cumsum(widths))
    coord = vcat(left, [junction_m], right)
    coord[1] = 0.0
    coord[end] = length_m
    all(diff(coord) .> 0.0) || error("reference mesh is not strictly increasing")
    return coord
end

function build_system(benchmark; valuetype = Float64, spacing_scale = 1.0)
    geometry = benchmark.geometry
    mesh = benchmark.mesh
    material = benchmark.material
    doping = benchmark.doping

    coord = reference_coordinates(
        Float64(geometry.length_m),
        Float64(geometry.junction_position_m),
        Float64(mesh.junction_spacing_m) * spacing_scale,
        Float64(mesh.contact_spacing_m) * spacing_scale,
    )
    grid = simplexgrid(coord)
    junction = Float64(geometry.junction_position_m)
    cellmask!(grid, [0.0], [junction], REGION_P; tol = 1.0e-15)
    cellmask!(grid, [junction], [Float64(geometry.length_m)], REGION_N; tol = 1.0e-15)
    bfacemask!(grid, [0.0], [0.0], BREGION_ANODE)
    bfacemask!(grid, [Float64(geometry.length_m)], [Float64(geometry.length_m)], BREGION_CATHODE)

    benchmark_constants = ChargeTransport.Constants(
        k_B = Float64(material.boltzmann_constant_j_per_k),
        q = Float64(material.elementary_charge_c),
        ε_0 = Float64(material.vacuum_permittivity_f_per_m),
    )
    data = Data(grid, NCARRIERS; constants = benchmark_constants)
    data.modelType = Stationary
    data.fluxApproximation[IPHIN] = ScharfetterGummel
    data.fluxApproximation[IPHIP] = ScharfetterGummel
    data.bulkRecombination = set_bulk_recombination(;
        iphin = IPHIN,
        iphip = IPHIP,
        bulk_recomb_Auger = false,
        bulk_recomb_radiative = false,
        bulk_recomb_SRH = true,
    )
    data.boundaryType[BREGION_ANODE] = OhmicContact
    data.boundaryType[BREGION_CATHODE] = OhmicContact

    params = Params(grid[NumCellRegions], grid[NumBFaceRegions], NCARRIERS)
    params.temperature = Float64(material.temperature_k)
    params.chargeNumbers[IPHIN] = -1
    params.chargeNumbers[IPHIP] = 1
    ni = Float64(material.intrinsic_carrier_density_per_m3)
    for region in (REGION_P, REGION_N)
        params.dielectricConstant[region] =
            Float64(material.relative_permittivity) * Float64(material.vacuum_permittivity_f_per_m)
        # The benchmark prescribes ni rather than a band gap and effective DOS pair.
        # Equal DOS=ni and zero band edges reproduce exactly the frozen Boltzmann closure.
        params.densityOfStates[IPHIN, region] = ni
        params.densityOfStates[IPHIP, region] = ni
        params.bandEdgeEnergy[IPHIN, region] = 0.0
        params.bandEdgeEnergy[IPHIP, region] = 0.0
        params.mobility[IPHIN, region] = Float64(material.electron_mobility_m2_per_v_s)
        params.mobility[IPHIP, region] = Float64(material.hole_mobility_m2_per_v_s)
        params.recombinationSRHLifetime[IPHIN, region] = Float64(material.electron_lifetime_s)
        params.recombinationSRHLifetime[IPHIP, region] = Float64(material.hole_lifetime_s)
        params.recombinationSRHTrapDensity[IPHIN, region] = ni
        params.recombinationSRHTrapDensity[IPHIP, region] = ni
    end
    params.doping[IPHIP, REGION_P] = Float64(doping.acceptor_density_per_m3)
    params.doping[IPHIN, REGION_N] = Float64(doping.donor_density_per_m3)
    data.params = params

    return ChargeTransport.System(
        grid,
        data;
        unknown_storage = :sparse,
        valuetype,
    ), coord
end

function carrier_density(solution, ctsys, carrier)
    data = ctsys.fvmsys.physics.data
    return [get_density(solution, data, carrier, REGION_P; inode) for inode in axes(solution, 2)]
end

function edge_current_profiles(ctsys, solution, node_count)
    edge_count = node_count - 1
    jn = zeros(Float64, edge_count)
    jp = zeros(Float64, edge_count)
    cut = zeros(Float64, node_count)
    for iedge in 1:edge_count
        fill!(cut, 0.0)
        cut[(iedge + 1):end] .= 1.0
        integrated = VoronoiFVM.integrate_∇TxFlux(ctsys.fvmsys, cut, solution)
        # integrate_∇TxFlux uses T(left)=0, T(right)=1, hence its sign is
        # opposite to the repository's positive-x conventional-current direction.
        jn[iedge] = -Float64(integrated[IPHIN])
        jp[iedge] = -Float64(integrated[IPHIP])
    end
    return jn, jp
end

function correction_solves(ctsys, solution, control; passes = 2)
    corrected = solution
    for _ in 1:passes
        corrected = ChargeTransport.solve(ctsys; inival = corrected, control)
    end
    return corrected
end

function local_validation(states, benchmark)
    equilibrium = only(filter(state -> state["id"] == "equilibrium", states))
    forward = only(filter(state -> state["id"] == "forward-0p1V", states))
    acceptance = benchmark.acceptance
    material = benchmark.material
    doping = benchmark.doping
    analytic_built_in =
        2 * Float64(material.boltzmann_constant_j_per_k) * Float64(material.temperature_k) /
        Float64(material.elementary_charge_c) * log(
        Float64(doping.donor_density_per_m3) /
            Float64(material.intrinsic_carrier_density_per_m3),
    )
    observed_built_in = abs(equilibrium["diagnostics"]["potential_drop_left_minus_right_v"])
    gates = [
        Dict(
            "id" => "positive-carriers",
            "observed" => min(
                equilibrium["diagnostics"]["minimum_electron_density_per_m3"],
                equilibrium["diagnostics"]["minimum_hole_density_per_m3"],
                forward["diagnostics"]["minimum_electron_density_per_m3"],
                forward["diagnostics"]["minimum_hole_density_per_m3"],
            ),
            "threshold" => 0.0,
            "comparison" => ">",
        ),
        Dict(
            "id" => "equilibrium-mass-action",
            "observed" => equilibrium["diagnostics"]["mass_action_max_abs_log_error"],
            "threshold" => Float64(acceptance.mass_action_max_abs_log_error),
            "comparison" => "<=",
        ),
        Dict(
            "id" => "equilibrium-built-in-potential",
            "observed" => abs(observed_built_in - analytic_built_in),
            "threshold" => Float64(acceptance.built_in_potential_abs_error_v),
            "comparison" => "<=",
        ),
        Dict(
            "id" => "equilibrium-zero-current",
            "observed" => abs(equilibrium["terminal_current_density_a_per_m2"]),
            "threshold" => Float64(acceptance.equilibrium_current_density_abs_a_per_m2),
            "comparison" => "<=",
        ),
        Dict(
            "id" => "forward-current-uniformity",
            "observed" => forward["diagnostics"]["edge_current_uniformity_relative"],
            "threshold" => Float64(acceptance.forward_current_uniformity_relative_error),
            "comparison" => "<=",
        ),
    ]
    for gate in gates
        gate["passed"] = gate["comparison"] == ">" ?
            gate["observed"] > gate["threshold"] : gate["observed"] <= gate["threshold"]
    end
    return Dict("passed" => all(gate -> gate["passed"], gates), "gates" => gates)
end

function extract_state(state, solution, ctsys, coord, benchmark)
    data = ctsys.fvmsys.physics.data
    psi = collect(Float64, solution[data.index_psi, :])
    n = collect(Float64, carrier_density(solution, ctsys, IPHIN))
    p = collect(Float64, carrier_density(solution, ctsys, IPHIP))

    jn, jp = edge_current_profiles(ctsys, solution, length(coord))
    jtotal = jn .+ jp
    edge_x = 0.5 .* (coord[1:(end - 1)] .+ coord[2:end])
    terminal_current = -Float64(get_current_val(ctsys, solution))

    q = Float64(benchmark.material.elementary_charge_c)
    doping = ifelse.(coord .< Float64(benchmark.geometry.junction_position_m),
        -Float64(benchmark.doping.acceptor_density_per_m3),
        Float64(benchmark.doping.donor_density_per_m3))
    rho = q .* (p .- n .+ doping)
    ni = Float64(benchmark.material.intrinsic_carrier_density_per_m3)
    mass_action = maximum(abs.(log.(n .* p ./ ni^2)))
    current_scale = max(maximum(abs.(jtotal)), abs(terminal_current), floatmin(Float64))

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
            "net_doping_per_m3" => doping,
            "charge_density_c_per_m3" => rho,
            "edge_x_m" => edge_x,
            "electron_current_density_a_per_m2" => jn,
            "hole_current_density_a_per_m2" => jp,
            "total_current_density_a_per_m2" => jtotal,
        ),
        "terminal_current_density_a_per_m2" => terminal_current,
        "diagnostics" => Dict(
            "mass_action_max_abs_log_error" => mass_action,
            "edge_current_uniformity_relative" =>
                (maximum(jtotal) - minimum(jtotal)) / current_scale,
            "minimum_electron_density_per_m3" => minimum(n),
            "minimum_hole_density_per_m3" => minimum(p),
            "potential_drop_left_minus_right_v" => psi[1] - psi[end],
        ),
    )
end

function main()
    benchmark_path = normpath(joinpath(@__DIR__, "..", "..", "benchmarks", "pn-junction-1d-v0.json"))
    output_dir = joinpath(@__DIR__, "output")
    output_path = joinpath(output_dir, "reference-samples.json")
    benchmark_bytes = read(benchmark_path)
    benchmark = JSON3.read(benchmark_bytes)
    require_contract(benchmark)
    ctsys, coord = build_system(benchmark)

    homotopy_control = ChargeTransport.SolverControl()
    homotopy_control.verbose = ""
    homotopy_control.abstol = 1.0e-12
    homotopy_control.reltol = 1.0e-12
    homotopy_control.maxiters = 100
    homotopy_control.tol_round = 1.0e-8
    homotopy_control.max_round = 5
    homotopy_control.damp_initial = 0.5

    polish_control = ChargeTransport.SolverControl()
    polish_control.verbose = ""
    polish_control.abstol = 1.0e-14
    polish_control.reltol = 1.0e-14
    polish_control.maxiters = 100
    polish_control.tol_round = 1.0e-12
    polish_control.max_round = 50
    polish_control.tol_mono = 1.0e-6
    polish_control.damp_initial = 0.5

    equilibrium = equilibrium_solve!(ctsys; control = homotopy_control, nonlinear_steps = 20.0)
    all(isfinite, equilibrium) || error("non-finite equilibrium solution")
    unpolished_states = Any[extract_state(benchmark.states[1], equilibrium, ctsys, coord, benchmark)]
    polish_failures = String[]
    try
        equilibrium = correction_solves(ctsys, equilibrium, polish_control)
    catch err
        push!(polish_failures, "equilibrium: $(sprint(showerror, err))")
    end
    states = Any[extract_state(benchmark.states[1], equilibrium, ctsys, coord, benchmark)]

    previous = equilibrium
    for state in benchmark.states[2:end]
        set_contact!(ctsys, BREGION_ANODE; Δu = Float64(state.anode_bias_v))
        set_contact!(ctsys, BREGION_CATHODE; Δu = Float64(state.cathode_bias_v))
        solution = ChargeTransport.solve(ctsys; inival = previous, control = homotopy_control)
        all(isfinite, solution) || error("non-finite solution for $(state.id)")
        push!(unpolished_states, extract_state(state, solution, ctsys, coord, benchmark))
        try
            solution = correction_solves(ctsys, solution, polish_control)
        catch err
            push!(polish_failures, "$(state.id): $(sprint(showerror, err))")
        end
        push!(states, extract_state(state, solution, ctsys, coord, benchmark))
        previous = solution
    end

    validation = local_validation(states, benchmark)

    package_versions = Dict(
        "ChargeTransport" => string(Base.pkgversion(ChargeTransport)),
        "ExtendableGrids" => string(Base.pkgversion(ExtendableGrids)),
        "JSON3" => string(Base.pkgversion(JSON3)),
        "VoronoiFVM" => string(Base.pkgversion(VoronoiFVM)),
    )
    result = Dict(
        "schema_version" => "charge-transport-reference-samples/v0",
        "status" => validation["passed"] ?
            "reference-local-gates-passed-comparison-pending" :
            "reference-local-gates-failed",
        "generated_at_utc" => Dates.format(now(UTC), dateformat"yyyy-mm-ddTHH:MM:SS.sssZ"),
        "benchmark" => Dict(
            "id" => String(benchmark.id),
            "source" => "benchmarks/pn-junction-1d-v0.json",
            "source_sha256" => bytes2hex(sha256(benchmark_bytes)),
        ),
        "environment" => Dict(
            "julia_version" => string(VERSION),
            "julia_threads" => Threads.nthreads(),
            "packages" => package_versions,
            "project" => "references/charge_transport/Project.toml",
            "manifest" => "references/charge_transport/Manifest.toml",
        ),
        "solver" => Dict(
            "name" => "ChargeTransport.jl",
            "spatial_discretisation_owner" => "VoronoiFVM.jl",
            "flux_approximation" => "ScharfetterGummel",
            "unknowns" => ["electron_quasi_fermi_potential", "hole_quasi_fermi_potential", "electrostatic_potential"],
            "failure_semantics" => "homotopy/non-finite failure aborts; polish failure is retained as invalid diagnostic output",
            "controls" => Dict(
                "homotopy" => Dict(
                    "abstol_update_inf" => homotopy_control.abstol,
                    "reltol_first_update" => homotopy_control.reltol,
                    "maximum_iterations" => homotopy_control.maxiters,
                    "initial_damping" => homotopy_control.damp_initial,
                    "roundoff_tolerance" => homotopy_control.tol_round,
                    "maximum_roundoff_steps" => homotopy_control.max_round,
                    "equilibrium_nonlinear_steps" => 20,
                ),
                "polish" => Dict(
                    "abstol_update_inf" => polish_control.abstol,
                    "reltol_first_update" => polish_control.reltol,
                    "maximum_iterations" => polish_control.maxiters,
                    "initial_damping" => polish_control.damp_initial,
                    "roundoff_tolerance" => polish_control.tol_round,
                    "maximum_roundoff_steps" => polish_control.max_round,
                    "monotonicity_tolerance" => polish_control.tol_mono,
                    "fixed_bias_correction_solves" => 2,
                ),
            ),
            "polish_failures" => polish_failures,
        ),
        "model_mapping" => Dict(
            "units" => "SI at benchmark, solver, and output boundaries",
            "statistics" => "Boltzmann",
            "effective_density_of_states_per_m3" => Float64(benchmark.material.intrinsic_carrier_density_per_m3),
            "electron_band_edge_j" => 0.0,
            "hole_band_edge_j" => 0.0,
            "intrinsic_density_mapping" => "Nc=Nv=ni and Ec=Ev=0 reproduce the prescribed ni without adding unfrozen band parameters",
            "recombination" => "SRH with n1=p1=ni and benchmark electron/hole lifetimes",
            "contact_model" => "ChargeTransport ideal ohmic Dirichlet",
        ),
        "mesh" => Dict(
            "generator" => "independent mirrored geometric 1D recipe",
            "node_count" => length(coord),
            "cell_count" => length(coord) - 1,
            "minimum_spacing_m" => minimum(diff(coord)),
            "maximum_spacing_m" => maximum(diff(coord)),
            "junction_aligned" => any(==(Float64(benchmark.geometry.junction_position_m)), coord),
        ),
        "comparison" => Dict(
            "status" => "pending",
            "recommended_quantities" => ["potential_v", "log10(electron_density_per_m3)", "log10(hole_density_per_m3)", "total_current_density_a_per_m2"],
            "interpolation" => "piecewise linear for nodal fields and piecewise constant for edge current in physical x; exclude the abrupt doping value exactly at the junction",
            "targets" => Dict(
                "potential_max_abs_v" => 1.0e-3,
                "carrier_max_abs_decades" => 2.0e-2,
                "terminal_current_relative" => 1.0e-2,
            ),
        ),
        "local_validation" => validation,
        "unpolished_states" => unpolished_states,
        "states" => states,
    )

    mkpath(output_dir)
    temporary_path = output_path * ".pending"
    open(temporary_path, "w") do io
        JSON3.pretty(io, result)
        write(io, '\n')
    end
    mv(temporary_path, output_path; force = true)
    println("wrote $output_path")
    for state in states
        println(
            state["id"],
            ": terminal J=", state["terminal_current_density_a_per_m2"],
            " A/m^2, mass-action=", state["diagnostics"]["mass_action_max_abs_log_error"],
            ", current-uniformity=", state["diagnostics"]["edge_current_uniformity_relative"],
        )
    end
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
