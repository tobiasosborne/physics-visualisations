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
const BREGION_SIDEWALL = 3

struct TracerConfig
    length_m::Float64
    junction_m::Float64
    width_m::Float64
    depth_m::Float64
    x_node_count::Int
    transverse_node_count::Int
    boltzmann_constant::Float64
    elementary_charge::Float64
    vacuum_permittivity::Float64
    temperature::Float64
    relative_permittivity::Float64
    intrinsic_density::Float64
    electron_mobility::Float64
    hole_mobility::Float64
    electron_lifetime::Float64
    hole_lifetime::Float64
    acceptor_density::Float64
    donor_density::Float64
end

function load_config(contract, benchmark)::TracerConfig
    geometry = contract.geometry
    mesh = contract.mesh
    material = benchmark.material
    doping = benchmark.doping
    return TracerConfig(
        Float64(geometry.length_m),
        Float64(geometry.junction_x_m),
        Float64(geometry.width_m),
        Float64(geometry.depth_m),
        Int(mesh.x_node_count),
        Int(mesh.transverse_node_count),
        Float64(material.boltzmann_constant_j_per_k),
        Float64(material.elementary_charge_c),
        Float64(material.vacuum_permittivity_f_per_m),
        Float64(material.temperature_k),
        Float64(material.relative_permittivity),
        Float64(material.intrinsic_carrier_density_per_m3),
        Float64(material.electron_mobility_m2_per_v_s),
        Float64(material.hole_mobility_m2_per_v_s),
        Float64(material.electron_lifetime_s),
        Float64(material.hole_lifetime_s),
        Float64(doping.acceptor_density_per_m3),
        Float64(doping.donor_density_per_m3),
    )
end

function require_contract(contract, benchmark)
    VERSION == v"1.12.5" || error("Julia version changed: $(VERSION)")
    Base.pkgversion(ChargeTransport) == v"1.8.0" || error("ChargeTransport version changed")
    Base.pkgversion(ExtendableGrids) == v"1.14.2" || error("ExtendableGrids version changed")
    Base.pkgversion(JSON3) == v"1.14.3" || error("JSON3 version changed")
    Base.pkgversion(VoronoiFVM) == v"3.5.0" || error("VoronoiFVM version changed")
    Threads.nthreads() == 1 || error("Julia thread count changed")
    contract.mesh.custom_connectivity == false || error("custom connectivity prohibited")
    contract.mesh.sidewall_region == BREGION_SIDEWALL || error("sidewall region changed")
    contract.solver_control.value_type == "Float64" || error("precision policy changed")
    benchmark.id == "pn-junction-1d-v0" || error("base benchmark changed")
    benchmark.physics.statistics == "maxwell-boltzmann" || error("statistics changed")
    benchmark.physics.transport == "bipolar-drift-diffusion" || error("transport changed")
    benchmark.physics.mobility == "constant" || error("mobility changed")
    benchmark.physics.recombination == "srh" || error("recombination changed")
    return nothing
end

function build_grid_3d(config::TracerConfig)
    x = collect(range(0.0, stop = config.length_m, length = config.x_node_count))
    y = collect(
        range(0.0, stop = config.width_m, length = config.transverse_node_count),
    )
    z = collect(
        range(0.0, stop = config.depth_m, length = config.transverse_node_count),
    )
    return simplexgrid(
        x,
        y,
        z;
        bregions = [
            BREGION_SIDEWALL,
            BREGION_CATHODE,
            BREGION_SIDEWALL,
            BREGION_ANODE,
            BREGION_SIDEWALL,
            BREGION_SIDEWALL,
        ],
    )
end

function audit_boundary_3d(grid, config::TracerConfig)
    coordinates = grid[Coordinates]
    face_nodes = grid[BFaceNodes]
    face_regions = grid[BFaceRegions]
    contacts = Dict{String, Any}()
    passed = true
    for (name, region, expected_x) in (
        ("anode", BREGION_ANODE, 0.0),
        ("cathode", BREGION_CATHODE, config.length_m),
    )
        faces = findall(==(region), face_regions)
        nodes = sort!(unique(vec(face_nodes[:, faces])))
        extents = [
            [minimum(coordinates[axis, nodes]), maximum(coordinates[axis, nodes])] for
            axis in 2:3
        ]
        expected_extents = [[0.0, config.width_m], [0.0, config.depth_m]]
        maximum_x_error = maximum(abs.(coordinates[1, nodes] .- expected_x))
        contact_passed =
            length(faces) == 2 &&
            length(nodes) == 4 &&
            maximum_x_error == 0.0 &&
            extents == expected_extents
        contacts[name] = Dict(
            "region" => region,
            "face_count" => length(faces),
            "node_count" => length(nodes),
            "maximum_x_error_m" => maximum_x_error,
            "transverse_extents_m" => extents,
            "passed" => contact_passed,
        )
        passed &= contact_passed
    end
    region_inventory = sort!(unique(face_regions))
    sidewall_count = count(==(BREGION_SIDEWALL), face_regions)
    zero_region_count = count(==(0), face_regions)
    passed &=
        region_inventory == [
            BREGION_ANODE,
            BREGION_CATHODE,
            BREGION_SIDEWALL,
        ] &&
        sidewall_count == 128 &&
        zero_region_count == 0
    return Dict(
        "passed" => passed,
        "node_count" => size(coordinates, 2),
        "cell_count" => size(grid[CellNodes], 2),
        "boundary_region_inventory" => region_inventory,
        "zero_region_face_count" => zero_region_count,
        "contacts" => contacts,
        "sidewall_region" => BREGION_SIDEWALL,
        "sidewall_face_count" => sidewall_count,
    )
end

function build_system_3d(config::TracerConfig)
    grid = build_grid_3d(config)
    println(stderr, "stage=grid-construction-3d complete")
    flush(stderr)
    audit = audit_boundary_3d(grid, config)
    audit["passed"] || error("3D boundary audit failed")
    println(stderr, "stage=boundary-audit-3d complete")
    flush(stderr)
    cellmask!(
        grid,
        [0.0, 0.0, 0.0],
        [config.junction_m, config.width_m, config.depth_m],
        REGION_P;
        tol = 1.0e-15,
    )
    cellmask!(
        grid,
        [config.junction_m, 0.0, 0.0],
        [config.length_m, config.width_m, config.depth_m],
        REGION_N;
        tol = 1.0e-15,
    )
    constants = ChargeTransport.Constants(
        k_B = config.boltzmann_constant,
        q = config.elementary_charge,
        ε_0 = config.vacuum_permittivity,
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
    data.boundaryType[BREGION_SIDEWALL] === InterfaceNone ||
        error("sidewall boundary default is not InterfaceNone")

    params = Params(grid[NumCellRegions], grid[NumBFaceRegions], NCARRIERS)
    params.temperature = config.temperature
    params.chargeNumbers[IPHIN] = -1
    params.chargeNumbers[IPHIP] = 1
    for region in (REGION_P, REGION_N)
        params.dielectricConstant[region] =
            config.relative_permittivity * config.vacuum_permittivity
        params.densityOfStates[IPHIN, region] = config.intrinsic_density
        params.densityOfStates[IPHIP, region] = config.intrinsic_density
        params.bandEdgeEnergy[IPHIN, region] = 0.0
        params.bandEdgeEnergy[IPHIP, region] = 0.0
        params.mobility[IPHIN, region] = config.electron_mobility
        params.mobility[IPHIP, region] = config.hole_mobility
        params.recombinationSRHLifetime[IPHIN, region] = config.electron_lifetime
        params.recombinationSRHLifetime[IPHIP, region] = config.hole_lifetime
        params.recombinationSRHTrapDensity[IPHIN, region] =
            config.intrinsic_density
        params.recombinationSRHTrapDensity[IPHIP, region] =
            config.intrinsic_density
    end
    params.doping[IPHIP, REGION_P] = config.acceptor_density
    params.doping[IPHIN, REGION_N] = config.donor_density
    data.params = params
    println(stderr, "stage=parameter-construction-3d complete")
    flush(stderr)
    system = ChargeTransport.System(
        grid,
        data;
        unknown_storage = :sparse,
        valuetype = Float64,
    )
    println(stderr, "stage=system-construction-3d complete")
    flush(stderr)
    return system, grid, audit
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

function boundary_type_inventory(system)
    return [string(system.data.boundaryType[index]) for index in 1:3]
end

function write_atomic(path::String, value)
    pending = path * ".pending"
    (ispath(path) || ispath(pending)) &&
        error("refusing to overwrite checkpoint: $path")
    open(pending, "w") do io
        JSON3.pretty(io, value)
        write(io, '\n')
    end
    mv(pending, path)
    return nothing
end
