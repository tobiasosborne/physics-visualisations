using ChargeTransport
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

function require_versions(contract)
    VERSION == v"1.12.5" || error("Julia version changed: $(VERSION)")
    Base.pkgversion(ChargeTransport) == v"1.8.0" || error("ChargeTransport version changed")
    Base.pkgversion(ExtendableGrids) == v"1.14.2" || error("ExtendableGrids version changed")
    Base.pkgversion(JSON3) == v"1.14.3" || error("JSON3 version changed")
    Base.pkgversion(VoronoiFVM) == v"3.5.0" || error("VoronoiFVM version changed")
    Threads.nthreads() == contract.execution.julia_threads || error("Julia thread count changed")
    return nothing
end

function boundary_audit(grid, dimension, contract)
    geometry = contract.geometry
    coordinates = grid[Coordinates]
    face_nodes = grid[BFaceNodes]
    face_regions = grid[BFaceRegions]
    tolerance = 1.0e-18
    contacts = Dict{String, Any}()
    passed = true
    for (name, region, expected_x) in (
        ("anode", BREGION_ANODE, 0.0),
        ("cathode", BREGION_CATHODE, Float64(geometry.length_m)),
    )
        faces = findall(==(region), face_regions)
        nodes = sort!(unique(vec(face_nodes[:, faces])))
        maximum_x_error = maximum(abs.(coordinates[1, nodes] .- expected_x))
        transverse_extents = [
            [minimum(coordinates[axis, nodes]), maximum(coordinates[axis, nodes])] for
            axis in 2:dimension
        ]
        expected_extents = dimension == 1 ? Any[] : [
            [0.0, axis == 2 ? Float64(geometry.width_m) : Float64(geometry.depth_m)] for
            axis in 2:dimension
        ]
        extents_match = transverse_extents == expected_extents
        contact_passed = maximum_x_error <= tolerance && extents_match
        contacts[name] = Dict(
            "region" => region,
            "face_count" => length(faces),
            "node_count" => length(nodes),
            "maximum_x_error_m" => maximum_x_error,
            "transverse_extents_m" => transverse_extents,
            "expected_transverse_extents_m" => expected_extents,
            "passed" => contact_passed,
        )
        passed &= contact_passed
    end
    unexpected = sort!(unique(filter(region -> region > 2, face_regions)))
    expected = getproperty(
        contract.mesh.expected_boundary_face_counts,
        Symbol("$(dimension)d"),
    )
    counts_match =
        contacts["anode"]["face_count"] == expected.anode &&
        contacts["cathode"]["face_count"] == expected.cathode &&
        count(==(0), face_regions) == expected.sidewalls
    passed &= isempty(unexpected) && counts_match
    return Dict(
        "contacts" => contacts,
        "sidewall_region" => 0,
        "sidewall_face_count" => count(==(0), face_regions),
        "expected_face_counts" => Dict(
            "anode" => expected.anode,
            "cathode" => expected.cathode,
            "sidewalls" => expected.sidewalls,
        ),
        "face_counts_match" => counts_match,
        "unexpected_positive_boundary_regions" => unexpected,
        "passed" => passed,
    )
end

function source_evidence()
    charge_root = normpath(joinpath(dirname(pathof(ChargeTransport)), ".."))
    grid_root = normpath(joinpath(dirname(pathof(ExtendableGrids)), ".."))
    files = Dict(
        "charge_transport_official_3d_example" => joinpath(charge_root, "examples", "PSC_3D.jl"),
        "charge_transport_system" => joinpath(charge_root, "src", "ct_system.jl"),
        "extendable_grids_simplexgrid" => joinpath(grid_root, "src", "simplexgrid.jl"),
    )
    return Dict(
        name => Dict("sha256" => bytes2hex(sha256(read(path)))) for (name, path) in files
    )
end

function tensor_grid(dimension, x, y, z)
    if dimension == 1
        return simplexgrid(x; bregions = [BREGION_ANODE, BREGION_CATHODE])
    elseif dimension == 2
        # ExtendableGrids orders 2D tensor boundaries south/east/north/west.
        return simplexgrid(x, y; bregions = [0, BREGION_CATHODE, 0, BREGION_ANODE])
    elseif dimension == 3
        # 3D order is south/east/north/west/bottom/top. All transverse faces
        # are explicit no-flux region zero; only full x faces are contacts.
        return simplexgrid(
            x,
            y,
            z;
            bregions = [0, BREGION_CATHODE, 0, BREGION_ANODE, 0, 0],
        )
    end
    error("unsupported dimension $dimension")
end

function build_system(contract, benchmark, dimension)
    geometry = contract.geometry
    mesh = contract.mesh
    material = benchmark.material
    doping = benchmark.doping
    x = collect(range(0.0, stop = Float64(geometry.length_m), length = mesh.x_node_count))
    y = collect(range(0.0, stop = Float64(geometry.width_m), length = mesh.transverse_node_count))
    z = collect(range(0.0, stop = Float64(geometry.depth_m), length = mesh.transverse_node_count))
    grid = tensor_grid(dimension, x, y, z)
    lower = zeros(Float64, dimension)
    split = [Float64(geometry.junction_x_m); fill(dimension == 1 ? 0.0 : Float64(geometry.width_m), max(dimension - 1, 0))]
    upper = [Float64(geometry.length_m); dimension >= 2 ? Float64(geometry.width_m) : Float64[]; dimension == 3 ? Float64(geometry.depth_m) : Float64[]]
    cellmask!(grid, lower, split, REGION_P; tol = 1.0e-15)
    cellmask!(grid, [Float64(geometry.junction_x_m); zeros(Float64, max(dimension - 1, 0))], upper, REGION_N; tol = 1.0e-15)

    constants = ChargeTransport.Constants(
        k_B = Float64(material.boltzmann_constant_j_per_k),
        q = Float64(material.elementary_charge_c),
        ε_0 = Float64(material.vacuum_permittivity_f_per_m),
    )
    data = Data(grid, NCARRIERS; constants)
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
    system = ChargeTransport.System(
        grid,
        data;
        unknown_storage = :sparse,
        valuetype = Float64,
    )
    return system, grid, x
end

function solver_control(contract)
    policy = contract.solver_control
    control = ChargeTransport.SolverControl()
    control.verbose = ""
    control.abstol = Float64(policy.absolute_tolerance)
    control.reltol = Float64(policy.relative_tolerance)
    control.maxiters = Int(policy.maximum_iterations)
    control.tol_round = Float64(policy.roundoff_tolerance)
    control.max_round = Int(policy.maximum_roundoff_steps)
    control.damp_initial = Float64(policy.initial_damping)
    return control
end

function carrier_density(solution, system, carrier)
    data = system.fvmsys.physics.data
    return [
        Float64(get_density(solution, data, carrier, REGION_P; inode)) for
        inode in axes(solution, 2)
    ]
end

function section_currents(system, solution, grid, x, cross_section_area)
    coordinates = grid[Coordinates]
    currents = Float64[]
    for cut in 0.5 .* (x[1:(end - 1)] .+ x[2:end])
        test_function = map(index -> coordinates[1, index] > cut ? 1.0 : 0.0, axes(coordinates, 2))
        integrated = VoronoiFVM.integrate_∇TxFlux(system.fvmsys, test_function, solution)
        push!(currents, -Float64(integrated[IPHIN] + integrated[IPHIP]) / cross_section_area)
    end
    return currents
end

function x_profile(values, grid, x)
    coordinates = grid[Coordinates]
    profile = Float64[]
    spread = 0.0
    tolerance = 1.0e-15
    for position in x
        indices = findall(index -> abs(coordinates[1, index] - position) <= tolerance, axes(coordinates, 2))
        slice = values[indices]
        push!(profile, sum(slice) / length(slice))
        spread = max(spread, maximum(slice) - minimum(slice))
    end
    return profile, spread
end

function extract_state(identifier, bias, solution, system, grid, x, benchmark, dimension, area)
    data = system.fvmsys.physics.data
    potential = collect(Float64, solution[data.index_psi, :])
    electron = carrier_density(solution, system, IPHIN)
    hole = carrier_density(solution, system, IPHIP)
    currents = section_currents(system, solution, grid, x, area)
    terminal = -Float64(get_current_val(system, solution)) / area
    current_scale = max(maximum(abs, currents), abs(terminal), floatmin(Float64))
    residual, _ = VoronoiFVM.evaluate_residual_and_jacobian(
        system.fvmsys,
        solution;
        embed = 1.0,
    )
    coordinates = grid[Coordinates]
    interior = findall(index -> 0.0 < coordinates[1, index] < x[end], axes(coordinates, 2))
    total_residual = residual[IPHIN, interior] .+ residual[IPHIP, interior]
    pprofile, pspread = x_profile(potential, grid, x)
    nprofile, nspread = x_profile(log10.(electron), grid, x)
    hprofile, hspread = x_profile(log10.(hole), grid, x)
    ni = Float64(benchmark.material.intrinsic_carrier_density_per_m3)
    return Dict(
        "id" => identifier,
        "bias_v" => bias,
        "dimension" => dimension,
        "node_count" => size(coordinates, 2),
        "cell_count" => size(grid[CellNodes], 2),
        "fields" => Dict(
            "x_m" => x,
            "potential_v" => pprofile,
            "electron_density_per_m3" => 10.0 .^ nprofile,
            "hole_density_per_m3" => 10.0 .^ hprofile,
            "section_current_density_a_per_m2" => currents,
        ),
        "terminal_current_density_a_per_m2" => terminal,
        "diagnostics" => Dict(
            "minimum_electron_density_per_m3" => minimum(electron),
            "minimum_hole_density_per_m3" => minimum(hole),
            "mass_action_max_abs_log_error" => maximum(abs, log.(electron .* hole ./ ni^2)),
            "transverse_potential_spread_v" => pspread,
            "transverse_electron_spread_decades" => nspread,
            "transverse_hole_spread_decades" => hspread,
            "section_current_uniformity_relative" =>
                (maximum(currents) - minimum(currents)) / current_scale,
            "terminal_to_section_mean_relative" =>
                abs(terminal - sum(currents) / length(currents)) / current_scale,
            "assembled_total_carrier_residual_relative" =>
                Float64(maximum(abs, total_residual)) / (current_scale * area),
            "potential_drop_left_minus_right_v" => pprofile[1] - pprofile[end],
        ),
    )
end

function solve_dimension(contract, benchmark, dimension)
    system, grid, x = build_system(contract, benchmark, dimension)
    audit = boundary_audit(grid, dimension, contract)
    audit["passed"] || error("dimension-$dimension boundary audit failed")
    control = solver_control(contract)
    area = dimension == 1 ? 1.0 : dimension == 2 ? Float64(contract.geometry.width_m) : Float64(contract.geometry.width_m * contract.geometry.depth_m)
    println(stderr, "dimension=$dimension state=equilibrium start")
    flush(stderr)
    equilibrium = equilibrium_solve!(
        system;
        control,
        nonlinear_steps = Float64(contract.solver_control.equilibrium_homotopy_steps),
    )
    all(isfinite, equilibrium) || error("non-finite dimension-$dimension equilibrium")
    println(stderr, "dimension=$dimension state=equilibrium complete")
    flush(stderr)
    states = Any[
        extract_state("equilibrium", 0.0, equilibrium, system, grid, x, benchmark, dimension, area),
    ]
    set_contact!(system, BREGION_ANODE; Δu = 0.1)
    set_contact!(system, BREGION_CATHODE; Δu = 0.0)
    println(stderr, "dimension=$dimension state=forward-0p1V start")
    flush(stderr)
    forward = ChargeTransport.solve(system; inival = equilibrium, control)
    all(isfinite, forward) || error("non-finite dimension-$dimension forward state")
    println(stderr, "dimension=$dimension state=forward-0p1V complete")
    flush(stderr)
    push!(states, extract_state("forward-0p1V", 0.1, forward, system, grid, x, benchmark, dimension, area))
    return Dict(
        "dimension" => dimension,
        "mesh_generator" => "ExtendableGrids.simplexgrid tensor-simplex",
        "boundary_audit" => audit,
        "states" => states,
    )
end

function main()
    length(ARGS) == 3 || error("usage: run_tracer.jl CONTRACT BASE_BENCHMARK OUTPUT")
    contract = JSON3.read(read(ARGS[1]))
    benchmark = JSON3.read(read(ARGS[2]))
    require_versions(contract)
    benchmark.id == "pn-junction-1d-v0" || error("unsupported base benchmark")
    results = [solve_dimension(contract, benchmark, dimension) for dimension in (1, 2, 3)]
    output = Dict(
        "schema_version" => "charge-transport-direct3d-tracer-raw/v0",
        "claim_level" => "bounded-integration-tracer-not-production-acceptance",
        "environment" => Dict(
            "julia" => string(VERSION),
            "threads" => Threads.nthreads(),
            "packages" => Dict(
                "ChargeTransport" => string(Base.pkgversion(ChargeTransport)),
                "ExtendableGrids" => string(Base.pkgversion(ExtendableGrids)),
                "JSON3" => string(Base.pkgversion(JSON3)),
                "VoronoiFVM" => string(Base.pkgversion(VoronoiFVM)),
            ),
            "source_evidence" => source_evidence(),
        ),
        "dimensions" => results,
    )
    open(ARGS[3], "w") do io
        JSON3.pretty(io, output)
        write(io, '\n')
    end
    return nothing
end

main()
