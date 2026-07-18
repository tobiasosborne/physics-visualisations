include(joinpath(@__DIR__, "v4_support.jl"))

function carrier_density_3d(solution, system, carrier, grid, config::TracerConfig)
    data = system.fvmsys.physics.data
    coordinates = grid[Coordinates]
    return [
        Float64(
            get_density(
                solution,
                data,
                carrier,
                coordinates[1, inode] <= config.junction_m ? REGION_P : REGION_N;
                inode,
            ),
        ) for inode in axes(solution, 2)
    ]
end

function assert_density_region_equivalence(system)
    params = system.data.params
    for carrier in (IPHIN, IPHIP)
        params.densityOfStates[carrier, REGION_P] ==
            params.densityOfStates[carrier, REGION_N] ||
            error("density-of-states differs across regions")
        params.bandEdgeEnergy[carrier, REGION_P] ==
            params.bandEdgeEnergy[carrier, REGION_N] ||
            error("band-edge energy differs across regions")
    end
    return nothing
end

function x_plane_profile(values, grid, x)
    coordinates = grid[Coordinates]
    profile = Float64[]
    maximum_spread = 0.0
    for position in x
        indices = findall(
            inode -> coordinates[1, inode] == position,
            axes(coordinates, 2),
        )
        length(indices) == 4 || error("unexpected transverse plane node count")
        plane = values[indices]
        push!(profile, sum(plane) / length(plane))
        maximum_spread = max(maximum_spread, maximum(plane) - minimum(plane))
    end
    return profile, maximum_spread
end

function section_currents_3d(system, solution, grid, x, area_m2)
    coordinates = grid[Coordinates]
    electron_a = Float64[]
    hole_a = Float64[]
    for cut in 0.5 .* (x[1:(end - 1)] .+ x[2:end])
        test_function = map(
            inode -> coordinates[1, inode] > cut ? 1.0 : 0.0,
            axes(coordinates, 2),
        )
        integrated = VoronoiFVM.integrate_∇TxFlux(
            system.fvmsys,
            test_function,
            solution,
        )
        push!(electron_a, -Float64(integrated[IPHIN]))
        push!(hole_a, -Float64(integrated[IPHIP]))
    end
    total_a = electron_a .+ hole_a
    return Dict(
        "cut_x_m" => 0.5 .* (x[1:(end - 1)] .+ x[2:end]),
        "electron_current_a" => electron_a,
        "hole_current_a" => hole_a,
        "total_current_a" => total_a,
        "electron_current_density_a_per_m2" => electron_a ./ area_m2,
        "hole_current_density_a_per_m2" => hole_a ./ area_m2,
        "total_current_density_a_per_m2" => total_a ./ area_m2,
    )
end

function assembled_carrier_residual_3d(system, solution, grid, x, current_scale_a)
    residual, _ = VoronoiFVM.evaluate_residual_and_jacobian(
        system.fvmsys,
        solution;
        embed = 1.0,
    )
    coordinates = grid[Coordinates]
    interior = findall(
        inode -> 0.0 < coordinates[1, inode] < x[end],
        axes(coordinates, 2),
    )
    total = residual[IPHIN, interior] .+ residual[IPHIP, interior]
    maximum_absolute_a = Float64(maximum(abs, total))
    return Dict(
        "interior_node_indices_1based" => interior,
        "interior_total_carrier_imbalance_a" => collect(Float64, total),
        "maximum_interior_total_carrier_imbalance_a" => maximum_absolute_a,
        "integrated_current_scale_a" => current_scale_a,
        "maximum_relative_to_integrated_current" =>
            maximum_absolute_a / current_scale_a,
        "definition" =>
            "max interior abs(assembled electron row + assembled hole row) [A] / max section-or-terminal integrated current [A]",
    )
end

function extract_state_3d(
    identifier,
    bias_v,
    solution,
    system,
    grid,
    config::TracerConfig,
)
    data = system.fvmsys.physics.data
    x = collect(range(0.0, stop = config.length_m, length = config.x_node_count))
    area_m2 = config.width_m * config.depth_m
    potential = collect(Float64, solution[data.index_psi, :])
    electron = carrier_density_3d(solution, system, IPHIN, grid, config)
    hole = carrier_density_3d(solution, system, IPHIP, grid, config)
    minimum(electron) > 0.0 || error("non-positive electron density")
    minimum(hole) > 0.0 || error("non-positive hole density")
    potential_profile, potential_spread = x_plane_profile(potential, grid, x)
    electron_profile, _ = x_plane_profile(electron, grid, x)
    hole_profile, _ = x_plane_profile(hole, grid, x)
    _, electron_log_spread = x_plane_profile(log10.(electron), grid, x)
    _, hole_log_spread = x_plane_profile(log10.(hole), grid, x)
    sections = section_currents_3d(system, solution, grid, x, area_m2)
    total_current_a = sections["total_current_a"]
    terminal_current_a = -Float64(get_current_val(system, solution))
    current_scale_a = max(
        maximum(abs, total_current_a),
        abs(terminal_current_a),
        floatmin(Float64),
    )
    residual = assembled_carrier_residual_3d(
        system,
        solution,
        grid,
        x,
        current_scale_a,
    )
    return Dict(
        "id" => identifier,
        "bias_v" => bias_v,
        "finite_active_unknown_count" => count(isfinite, solution),
        "total_active_unknown_count" => length(solution),
        "cross_section_area_m2" => area_m2,
        "raw_nodes" => Dict(
            "coordinates_m" => [
                collect(Float64, grid[Coordinates][:, inode]) for
                inode in axes(solution, 2)
            ],
            "potential_v" => potential,
            "electron_density_per_m3" => electron,
            "hole_density_per_m3" => hole,
        ),
        "fields" => Dict(
            "x_m" => x,
            "potential_v" => potential_profile,
            "electron_density_per_m3" => electron_profile,
            "hole_density_per_m3" => hole_profile,
        ),
        "sections" => sections,
        "terminal" => Dict(
            "current_a" => terminal_current_a,
            "current_density_a_per_m2" => terminal_current_a / area_m2,
        ),
        "diagnostics" => Dict(
            "minimum_electron_density_per_m3" => minimum(electron),
            "minimum_hole_density_per_m3" => minimum(hole),
            "mass_action_max_abs_log_error" => maximum(
                abs,
                log.(electron .* hole ./ config.intrinsic_density^2),
            ),
            "transverse_potential_spread_v" => potential_spread,
            "transverse_electron_spread_decades" => electron_log_spread,
            "transverse_hole_spread_decades" => hole_log_spread,
            "section_current_uniformity_relative" =>
                (maximum(total_current_a) - minimum(total_current_a)) /
                current_scale_a,
            "terminal_to_worst_section_relative" => maximum(
                abs.(terminal_current_a .- total_current_a),
            ) / current_scale_a,
            "assembled_total_carrier_residual" => residual,
            "potential_drop_left_minus_right_v" =>
                potential_profile[1] - potential_profile[end],
        ),
    )
end
