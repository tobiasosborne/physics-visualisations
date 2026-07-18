using ChargeTransport
using ExtendableGrids
using JSON3
using SHA
using VoronoiFVM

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

function tensor_grid(dimension, x, y, z)
    if dimension == 1
        return simplexgrid(x; bregions = [BREGION_ANODE, BREGION_CATHODE])
    elseif dimension == 2
        return simplexgrid(x, y; bregions = [0, BREGION_CATHODE, 0, BREGION_ANODE])
    elseif dimension == 3
        return simplexgrid(
            x,
            y,
            z;
            bregions = [0, BREGION_CATHODE, 0, BREGION_ANODE, 0, 0],
        )
    end
    error("unsupported dimension $dimension")
end

function audit_grid(grid, dimension, contract)
    geometry = contract.geometry
    coordinates = grid[Coordinates]
    face_nodes = grid[BFaceNodes]
    face_regions = grid[BFaceRegions]
    expected = getproperty(
        contract.mesh.expected_boundary_face_counts,
        Symbol("$(dimension)d"),
    )
    contacts = Dict{String, Any}()
    passed = true
    for (name, region, expected_x, expected_faces) in (
        ("anode", BREGION_ANODE, 0.0, expected.anode),
        (
            "cathode",
            BREGION_CATHODE,
            Float64(geometry.length_m),
            expected.cathode,
        ),
    )
        faces = findall(==(region), face_regions)
        nodes = sort!(unique(vec(face_nodes[:, faces])))
        maximum_x_error = maximum(abs.(coordinates[1, nodes] .- expected_x))
        transverse_extents = [
            [minimum(coordinates[axis, nodes]), maximum(coordinates[axis, nodes])] for
            axis in 2:dimension
        ]
        expected_extents = dimension == 1 ? Any[] : [
            [
                0.0,
                axis == 2 ?
                Float64(geometry.width_m) : Float64(geometry.depth_m),
            ] for axis in 2:dimension
        ]
        contact_passed =
            length(faces) == expected_faces &&
            maximum_x_error <= 1.0e-18 &&
            transverse_extents == expected_extents
        contacts[name] = Dict(
            "region" => region,
            "face_count" => length(faces),
            "expected_face_count" => expected_faces,
            "node_count" => length(nodes),
            "maximum_x_error_m" => maximum_x_error,
            "transverse_extents_m" => transverse_extents,
            "expected_transverse_extents_m" => expected_extents,
            "passed" => contact_passed,
        )
        passed &= contact_passed
    end
    sidewall_count = count(==(0), face_regions)
    unexpected = sort!(unique(filter(region -> region > 2, face_regions)))
    passed &= sidewall_count == expected.sidewalls && isempty(unexpected)
    return Dict(
        "dimension" => dimension,
        "node_count" => size(coordinates, 2),
        "cell_count" => size(grid[CellNodes], 2),
        "contacts" => contacts,
        "sidewall_region" => 0,
        "sidewall_face_count" => sidewall_count,
        "expected_sidewall_face_count" => expected.sidewalls,
        "unexpected_positive_boundary_regions" => unexpected,
        "passed" => passed,
    )
end

function source_evidence()
    charge_root = normpath(joinpath(dirname(pathof(ChargeTransport)), ".."))
    grid_root = normpath(joinpath(dirname(pathof(ExtendableGrids)), ".."))
    files = Dict(
        "charge_transport_official_3d_example" =>
            joinpath(charge_root, "examples", "PSC_3D.jl"),
        "charge_transport_system" => joinpath(charge_root, "src", "ct_system.jl"),
        "extendable_grids_simplexgrid" => joinpath(
            grid_root,
            "src",
            "simplexgrid.jl",
        ),
    )
    return Dict(
        name => Dict("sha256" => bytes2hex(sha256(read(path)))) for
        (name, path) in files
    )
end

function main()
    length(ARGS) == 2 || error("usage: preflight_v2.jl BENCHMARK OUTPUT")
    contract = JSON3.read(read(ARGS[1]))
    require_versions(contract)
    geometry = contract.geometry
    mesh = contract.mesh
    x = collect(
        range(0.0, stop = Float64(geometry.length_m), length = mesh.x_node_count),
    )
    y = collect(
        range(0.0, stop = Float64(geometry.width_m), length = mesh.transverse_node_count),
    )
    z = collect(
        range(0.0, stop = Float64(geometry.depth_m), length = mesh.transverse_node_count),
    )
    audits = [audit_grid(tensor_grid(dimension, x, y, z), dimension, contract) for dimension in (1, 2, 3)]
    all(audit -> audit["passed"], audits) || error("tensor boundary audit failed")
    output = Dict(
        "schema_version" => "charge-transport-direct3d-preflight/v2",
        "status" => "passed-no-solve-preflight",
        "claim_level" => "mesh-api-boundary-and-version-preflight-only",
        "equation_created" => false,
        "pde_solve_performed" => false,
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
        "mesh_owner" => "ExtendableGrids.simplexgrid",
        "custom_connectivity" => false,
        "audits" => audits,
    )
    open(ARGS[2], "w") do io
        JSON3.pretty(io, output)
        write(io, '\n')
    end
    return nothing
end

main()
