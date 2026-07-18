using DoubleFloats

include(joinpath(@__DIR__, "v5_support.jl"))

function require_contract_v6(contract, benchmark)
    VERSION == v"1.12.5" || error("Julia version changed: $(VERSION)")
    Base.pkgversion(ChargeTransport) == v"1.8.0" ||
        error("ChargeTransport version changed")
    Base.pkgversion(DoubleFloats) == v"1.9.4" ||
        error("DoubleFloats version changed")
    Base.pkgversion(ExtendableGrids) == v"1.14.2" ||
        error("ExtendableGrids version changed")
    Base.pkgversion(JSON3) == v"1.14.3" || error("JSON3 version changed")
    Base.pkgversion(VoronoiFVM) == v"3.5.0" ||
        error("VoronoiFVM version changed")
    Threads.nthreads() == 1 || error("Julia thread count changed")
    contract.mesh.custom_connectivity == false || error("custom connectivity prohibited")
    contract.mesh.sidewall_region == BREGION_SIDEWALL ||
        error("sidewall region changed")
    contract.solver_control.value_type == "Double64" ||
        error("precision policy changed")
    benchmark.id == "pn-junction-1d-v0" || error("base benchmark changed")
    benchmark.physics.statistics == "maxwell-boltzmann" ||
        error("statistics changed")
    benchmark.physics.transport == "bipolar-drift-diffusion" ||
        error("transport changed")
    benchmark.physics.mobility == "constant" || error("mobility changed")
    benchmark.physics.recombination == "srh" || error("recombination changed")
    return nothing
end

function field_snapshot(value)
    return Dict(
        string(name) => deepcopy(getfield(value, name)) for
        name in fieldnames(typeof(value))
    )
end

function physical_data_snapshot(data)
    return Dict(
        "params" => field_snapshot(data.params),
        "paramsnodal" => field_snapshot(data.paramsnodal),
        "constants" => field_snapshot(data.constants),
        "boundary_type" => string.(data.boundaryType),
        "distribution_functions" => string.(data.F),
        "bulk_recombination" => field_snapshot(data.bulkRecombination),
        "charge_carrier_list" => deepcopy(data.chargeCarrierList),
        "electric_carrier_list" => deepcopy(data.electricCarrierList),
        "ionic_carrier_list" => string.(data.ionicCarrierList),
        "trap_carrier_list" => string.(data.trapCarrierList),
        "is_continuous" => deepcopy(data.isContinuous),
        "index_psi" => string(data.index_psi),
        "qf_model" => string(data.qFModel),
        "flux_approximation" => string.(data.fluxApproximation),
        "calculation_type" => string(data.calculationType),
        "model_type" => string(data.modelType),
        "generation_model" => string(data.generationModel),
        "ohmic_contact_model" => string(data.ohmicContactModel),
    )
end

function build_system_double64_3d(config::TracerConfig)
    scaffold, grid, audit = build_system_3d(config)
    data = scaffold.data
    before = physical_data_snapshot(data)
    system = ChargeTransport.System(
        grid,
        data;
        unknown_storage = :sparse,
        valuetype = Double64,
    )
    after = physical_data_snapshot(data)
    isequal(before, after) || error("Double64 System rewrap changed physical Data")
    system.data === data || error("Double64 System did not retain exact Data object")
    boundary_type_inventory(system) == [
        "OhmicContact",
        "OhmicContact",
        "InterfaceNone",
    ] || error("Double64 boundary inventory changed")
    println(stderr, "stage=double64-system-construction-3d complete")
    flush(stderr)
    return system, grid, audit, before
end

function carrier_density_double64_3d(
    solution,
    system,
    carrier,
    grid,
    config::TracerConfig,
)
    data = system.fvmsys.physics.data
    coordinates = grid[Coordinates]
    return [
        get_density(
            solution,
            data,
            carrier,
            coordinates[1, inode] <= config.junction_m ? REGION_P : REGION_N;
            inode,
        ) for inode in axes(solution, 2)
    ]
end

function section_currents_double64_3d(system, solution, grid, x, area_m2)
    value_type = eltype(solution)
    coordinates = grid[Coordinates]
    electron_a = value_type[]
    hole_a = value_type[]
    cuts = 0.5 .* (x[1:(end - 1)] .+ x[2:end])
    for cut in cuts
        test_function = map(
            inode ->
                coordinates[1, inode] > cut ? one(value_type) : zero(value_type),
            axes(coordinates, 2),
        )
        integrated = VoronoiFVM.integrate_∇TxFlux(
            system.fvmsys,
            test_function,
            solution,
        )
        push!(electron_a, -integrated[IPHIN])
        push!(hole_a, -integrated[IPHIP])
    end
    total_a = electron_a .+ hole_a
    area = value_type(area_m2)
    return Dict(
        "cut_x_m" => cuts,
        "electron_current_a" => Float64.(electron_a),
        "hole_current_a" => Float64.(hole_a),
        "total_current_a" => Float64.(total_a),
        "electron_current_density_a_per_m2" => Float64.(electron_a ./ area),
        "hole_current_density_a_per_m2" => Float64.(hole_a ./ area),
        "total_current_density_a_per_m2" => Float64.(total_a ./ area),
        "_total_current_double64_a" => total_a,
    )
end

function x_plane_profile_double64(values, grid, x)
    value_type = eltype(values)
    coordinates = grid[Coordinates]
    profile = value_type[]
    maximum_spread = zero(value_type)
    for position in x
        indices = findall(
            inode -> coordinates[1, inode] == position,
            axes(coordinates, 2),
        )
        length(indices) == 4 || error("unexpected transverse plane node count")
        plane = values[indices]
        push!(profile, sum(plane) / value_type(length(plane)))
        maximum_spread = max(maximum_spread, maximum(plane) - minimum(plane))
    end
    return profile, maximum_spread
end

function extract_state_double64_3d(
    identifier,
    bias_v,
    solution,
    system,
    grid,
    config::TracerConfig,
)
    value_type = eltype(solution)
    value_type == Double64 || error("v6 extraction requires Double64 solution")
    data = system.fvmsys.physics.data
    x = collect(range(0.0, stop = config.length_m, length = config.x_node_count))
    area_m2 = config.width_m * config.depth_m
    potential = collect(solution[data.index_psi, :])
    electron = carrier_density_double64_3d(
        solution,
        system,
        IPHIN,
        grid,
        config,
    )
    hole = carrier_density_double64_3d(
        solution,
        system,
        IPHIP,
        grid,
        config,
    )
    minimum(electron) > zero(value_type) || error("non-positive electron density")
    minimum(hole) > zero(value_type) || error("non-positive hole density")
    potential_profile, potential_spread =
        x_plane_profile_double64(potential, grid, x)
    electron_profile, _ = x_plane_profile_double64(electron, grid, x)
    hole_profile, _ = x_plane_profile_double64(hole, grid, x)
    _, electron_log_spread = x_plane_profile_double64(log10.(electron), grid, x)
    _, hole_log_spread = x_plane_profile_double64(log10.(hole), grid, x)
    sections = section_currents_double64_3d(system, solution, grid, x, area_m2)
    total_current_a = pop!(sections, "_total_current_double64_a")
    terminal_current_a = -get_current_val(system, solution)
    current_scale_a = max(
        maximum(abs, total_current_a),
        abs(terminal_current_a),
        floatmin(value_type),
    )
    residual, _ = VoronoiFVM.evaluate_residual_and_jacobian(
        system.fvmsys,
        solution;
        embed = one(value_type),
    )
    coordinates = grid[Coordinates]
    interior = findall(
        inode -> 0.0 < coordinates[1, inode] < x[end],
        axes(coordinates, 2),
    )
    total_residual_a = residual[IPHIN, interior] .+ residual[IPHIP, interior]
    maximum_residual_a = maximum(abs, total_residual_a)
    area = value_type(area_m2)
    return Dict(
        "id" => identifier,
        "bias_v" => bias_v,
        "finite_active_unknown_count" => count(isfinite, solution),
        "total_active_unknown_count" => length(solution),
        "cross_section_area_m2" => area_m2,
        "raw_nodes" => Dict(
            "coordinates_m" => [
                collect(Float64, coordinates[:, inode]) for
                inode in axes(solution, 2)
            ],
            "potential_v" => Float64.(potential),
            "electron_density_per_m3" => Float64.(electron),
            "hole_density_per_m3" => Float64.(hole),
        ),
        "fields" => Dict(
            "x_m" => x,
            "potential_v" => Float64.(potential_profile),
            "electron_density_per_m3" => Float64.(electron_profile),
            "hole_density_per_m3" => Float64.(hole_profile),
        ),
        "sections" => sections,
        "terminal" => Dict(
            "current_a" => Float64(terminal_current_a),
            "current_density_a_per_m2" => Float64(terminal_current_a / area),
        ),
        "diagnostics" => Dict(
            "minimum_electron_density_per_m3" => Float64(minimum(electron)),
            "minimum_hole_density_per_m3" => Float64(minimum(hole)),
            "mass_action_max_abs_log_error" => Float64(maximum(
                abs,
                log.(electron .* hole ./ value_type(config.intrinsic_density)^2),
            )),
            "transverse_potential_spread_v" => Float64(potential_spread),
            "transverse_electron_spread_decades" =>
                Float64(electron_log_spread),
            "transverse_hole_spread_decades" => Float64(hole_log_spread),
            "section_current_uniformity_relative" => Float64(
                (maximum(total_current_a) - minimum(total_current_a)) /
                current_scale_a,
            ),
            "terminal_to_worst_section_relative" => Float64(
                maximum(abs.(terminal_current_a .- total_current_a)) /
                current_scale_a,
            ),
            "assembled_total_carrier_residual" => Dict(
                "interior_node_indices_1based" => interior,
                "interior_total_carrier_imbalance_a" =>
                    Float64.(total_residual_a),
                "maximum_interior_total_carrier_imbalance_a" =>
                    Float64(maximum_residual_a),
                "integrated_current_scale_a" => Float64(current_scale_a),
                "maximum_relative_to_integrated_current" =>
                    Float64(maximum_residual_a / current_scale_a),
                "definition" =>
                    "max interior abs(assembled electron row + assembled hole row) [A] / max section-or-terminal integrated current [A]",
            ),
            "potential_drop_left_minus_right_v" =>
                Float64(potential_profile[1] - potential_profile[end]),
        ),
    )
end
