include(joinpath(@__DIR__, "v6_support.jl"))

const V6_DATA_FIELD_INVENTORY = [
    "F",
    "qFModel",
    "regionVolumes",
    "boundaryType",
    "contactVoltageFunction",
    "bulkRecombination",
    "generationData",
    "laserModel",
    "isContinuous",
    "chargeCarrierList",
    "electricCarrierList",
    "ionicCarrierList",
    "trapCarrierList",
    "index_psi",
    "barrierLoweringInfo",
    "fluxApproximation",
    "calculationType",
    "modelType",
    "generationModel",
    "λ1",
    "λ2",
    "λ3",
    "generationComplete",
    "ohmicContactModel",
    "tempBEE1",
    "tempBEE2",
    "tempDOS1",
    "tempDOS2",
    "params",
    "paramsnodal",
    "paramsoptical",
    "constants",
]

const V6_PHYSICS_CALLBACK_INVENTORY = [
    "flux",
    "storage",
    "reaction",
    "edgereaction",
    "source",
    "bflux",
    "breaction",
    "bsource",
    "bstorage",
    "boutflow",
    "generic_operator",
    "generic_operator_sparsity",
]

const V6_FVM_SYSTEM_FIELD_INVENTORY = [
    "grid",
    "physics",
    "boundary_values",
    "boundary_factors",
    "region_species",
    "bregion_species",
    "node_dof",
    "matrixtype",
    "species_homogeneous",
    "num_quantities",
    "num_parameters",
    "assembly_data",
    "boundary_assembly_data",
    "assembly_type",
    "is_linear",
    "outflownoderegions",
    "generic_matrix_prep",
    "generic_matrix_backend",
    "is_complete",
    "gridaccesslock",
]

const V6_SPARSE_SOLUTION_FIELD_INVENTORY = ["u", "history"]

function evidence_tree(value)
    if value isa Float64
        return Dict(
            "type" => "Float64",
            "bits" => string(reinterpret(UInt64, value); base = 16, pad = 16),
        )
    elseif value === nothing || value === missing || value isa Number ||
           value isa AbstractString || value isa Symbol || value isa DataType
        return Dict("type" => string(typeof(value)), "value" => repr(value))
    elseif value isa AbstractArray
        return Dict(
            "type" => string(typeof(value)),
            "size" => collect(size(value)),
            "values" => [evidence_tree(item) for item in value],
        )
    elseif value isa AbstractDict
        entries = [
            Dict("key" => evidence_tree(key), "value" => evidence_tree(item)) for
            (key, item) in value
        ]
        sort!(entries; by = entry -> JSON3.write(entry["key"]))
        return Dict("type" => string(typeof(value)), "entries" => entries)
    elseif value isa Tuple
        return Dict(
            "type" => string(typeof(value)),
            "values" => [evidence_tree(item) for item in value],
        )
    end
    names = fieldnames(typeof(value))
    return Dict(
        "type" => string(typeof(value)),
        "fields" => Dict(
            string(name) => (
                isdefined(value, name) ?
                evidence_tree(getfield(value, name)) :
                Dict("type" => "undefined", "value" => "#undef")
            ) for name in names
        ),
    )
end

snapshot_digest(snapshot) = bytes2hex(sha256(JSON3.write(snapshot)))

function complete_data_snapshot(data)
    inventory = collect(string.(fieldnames(typeof(data))))
    inventory == V6_DATA_FIELD_INVENTORY ||
        error("ChargeTransport.Data field inventory changed")
    return Dict(
        name => evidence_tree(getfield(data, Symbol(name))) for
        name in V6_DATA_FIELD_INVENTORY
    )
end

function callback_snapshot(physics)
    inventory = collect(string.(fieldnames(typeof(physics))))
    expected = vcat(
        V6_PHYSICS_CALLBACK_INVENTORY[1:10],
        ["outflowboundaries"],
        V6_PHYSICS_CALLBACK_INVENTORY[11:12],
        ["data"],
    )
    inventory == expected || error("VoronoiFVM.Physics field inventory changed")
    return Dict(
        name => evidence_tree(getfield(physics, Symbol(name))) for
        name in V6_PHYSICS_CALLBACK_INVENTORY
    )
end

function csc_snapshot(matrix)
    matrix === nothing && return Dict("defined" => false)
    return Dict(
        "defined" => true,
        "size" => collect(size(matrix)),
        "column_pointers" => Int.(matrix.colptr),
        "row_indices" => Int.(matrix.rowval),
        "values" => evidence_tree(matrix.nzval),
    )
end

function optional_field_tree(value, name::Symbol)
    return isdefined(value, name) ?
           evidence_tree(getfield(value, name)) :
           Dict("type" => "undefined", "value" => "#undef")
end

function optional_csc_snapshot(value, name::Symbol)
    return isdefined(value, name) ?
           csc_snapshot(getfield(value, name)) :
           Dict("defined" => false, "state" => "#undef")
end

function grid_contract(grid)
    return Dict(
        "coordinates" => evidence_tree(grid[Coordinates]),
        "cell_nodes" => evidence_tree(grid[CellNodes]),
        "cell_regions" => evidence_tree(grid[CellRegions]),
        "boundary_face_nodes" => evidence_tree(grid[BFaceNodes]),
        "boundary_face_regions" => evidence_tree(grid[BFaceRegions]),
    )
end

function normalized_unknown_contract(initial)
    inventory = collect(string.(fieldnames(typeof(initial))))
    inventory == V6_SPARSE_SOLUTION_FIELD_INVENTORY ||
        error("VoronoiFVM.SparseSolutionArray field inventory changed")
    all(iszero, initial.u.nzval) || error("initial unknown values changed")
    return Dict(
        "size" => collect(size(initial.u)),
        "column_pointers" => Int.(initial.u.colptr),
        "row_indices" => Int.(initial.u.rowval),
        "zero_value_count" => length(initial.u.nzval),
        "history_is_nothing" => initial.history === nothing,
    )
end

function normalized_fvm_contract(system)
    fvm = system.fvmsys
    inventory = collect(string.(fieldnames(typeof(fvm))))
    inventory == V6_FVM_SYSTEM_FIELD_INVENTORY ||
        error("VoronoiFVM.System field inventory changed")
    islocked(fvm.gridaccesslock) && error("VoronoiFVM grid lock unexpectedly held")
    return Dict(
        "grid" => grid_contract(fvm.grid),
        "boundary_values" => Float64.(fvm.boundary_values),
        "boundary_factors" => Float64.(fvm.boundary_factors),
        "region_species" => csc_snapshot(fvm.region_species),
        "boundary_region_species" => csc_snapshot(fvm.bregion_species),
        "node_degrees_of_freedom" => csc_snapshot(fvm.node_dof),
        "matrix_type" => string(fvm.matrixtype),
        "species_homogeneous" => fvm.species_homogeneous,
        "number_of_quantities" => Int(fvm.num_quantities),
        "number_of_parameters" => Int(fvm.num_parameters),
        "assembly_data" => optional_field_tree(fvm, :assembly_data),
        "boundary_assembly_data" =>
            optional_field_tree(fvm, :boundary_assembly_data),
        "assembly_type" => string(fvm.assembly_type),
        "is_linear" => fvm.is_linear,
        "is_complete" => fvm.is_complete,
        "outflow_node_regions" =>
            optional_csc_snapshot(fvm, :outflownoderegions),
        "generic_matrix_prep" => optional_field_tree(fvm, :generic_matrix_prep),
        "generic_matrix_backend" =>
            optional_field_tree(fvm, :generic_matrix_backend),
        "grid_lock_unlocked" => !islocked(fvm.gridaccesslock),
        "outflow_boundaries" => collect(fvm.physics.outflowboundaries),
        "physics_callbacks" => callback_snapshot(fvm.physics),
    )
end

function build_system_double64_evidence_v1(config::TracerConfig)
    scaffold, grid, audit = build_system_3d(config)
    data = scaffold.data
    scaffold_initial = VoronoiFVM.unknowns(scaffold.fvmsys)
    eltype(scaffold_initial) == Float64 || error("Float64 scaffold type changed")
    before_data = complete_data_snapshot(data)
    before_scaffold = normalized_fvm_contract(scaffold)
    target = ChargeTransport.System(
        grid,
        data;
        unknown_storage = :sparse,
        valuetype = Double64,
    )
    after_construct_data = complete_data_snapshot(data)
    after_construct_scaffold = normalized_fvm_contract(scaffold)
    target_contract_after_construct = normalized_fvm_contract(target)
    target_initial = VoronoiFVM.unknowns(target.fvmsys)
    after_unknowns_data = complete_data_snapshot(data)
    after_unknowns_scaffold = normalized_fvm_contract(scaffold)
    target_contract_after_unknowns = normalized_fvm_contract(target)
    before_data == after_construct_data == after_unknowns_data ||
        error("Double64 rewrap changed complete Data")
    before_scaffold == after_construct_scaffold == after_unknowns_scaffold ||
        error("Double64 rewrap changed Float64 scaffold equation contract")
    before_scaffold == target_contract_after_construct ==
        target_contract_after_unknowns ||
        error("Double64 target equation contract differs from scaffold")
    for name in V6_PHYSICS_CALLBACK_INVENTORY
        getfield(scaffold.fvmsys.physics, Symbol(name)) ===
            getfield(target.fvmsys.physics, Symbol(name)) ||
            error("VoronoiFVM physics callback identity changed: $(name)")
    end
    all(
        value -> Double64(Float64(value)) == value,
        target.fvmsys.boundary_values,
    ) || error("Double64 boundary values are not exact Float64 lifts")
    all(
        value -> Double64(Float64(value)) == value,
        target.fvmsys.boundary_factors,
    ) || error("Double64 boundary factors are not exact Float64 lifts")
    target !== scaffold || error("target and scaffold systems alias")
    target.fvmsys !== scaffold.fvmsys || error("target and scaffold FVM systems alias")
    scaffold.fvmsys.grid === grid || error("scaffold grid identity changed")
    target.fvmsys.grid === grid || error("target grid identity changed")
    target.data === data || error("target ChargeTransport.Data identity changed")
    target.fvmsys.physics.data === data ||
        error("target VoronoiFVM physics Data identity changed")
    scaffold.fvmsys.physics.data === data ||
        error("scaffold VoronoiFVM physics Data identity changed")
    eltype(target_initial) == Double64 || error("Double64 target type changed")
    length(scaffold_initial) == 204 || error("scaffold active unknown count changed")
    length(target_initial) == 204 || error("target active unknown count changed")
    scaffold_unknown_contract = normalized_unknown_contract(scaffold_initial)
    target_unknown_contract = normalized_unknown_contract(target_initial)
    scaffold_unknown_contract == target_unknown_contract ||
        error("Double64 target unknown sparsity differs from scaffold")
    return Dict(
        "boundary_audit" => audit,
        "boundary_type_inventory" => boundary_type_inventory(target),
        "data_field_inventory" => V6_DATA_FIELD_INVENTORY,
        "physics_callback_inventory" => V6_PHYSICS_CALLBACK_INVENTORY,
        "fvm_system_field_inventory" => V6_FVM_SYSTEM_FIELD_INVENTORY,
        "sparse_solution_field_inventory" =>
            V6_SPARSE_SOLUTION_FIELD_INVENTORY,
        "data_digest_before" => snapshot_digest(before_data),
        "data_digest_after_construct" => snapshot_digest(after_construct_data),
        "data_digest_after_unknowns" => snapshot_digest(after_unknowns_data),
        "scaffold_equation_digest_before" => snapshot_digest(before_scaffold),
        "scaffold_equation_digest_after_construct" =>
            snapshot_digest(after_construct_scaffold),
        "scaffold_equation_digest_after_unknowns" =>
            snapshot_digest(after_unknowns_scaffold),
        "target_equation_digest_after_construct" =>
            snapshot_digest(target_contract_after_construct),
        "target_equation_digest_after_unknowns" =>
            snapshot_digest(target_contract_after_unknowns),
        "scaffold_unknown_digest" => snapshot_digest(scaffold_unknown_contract),
        "target_unknown_digest" => snapshot_digest(target_unknown_contract),
        "data_rewrap_equal" => true,
        "equation_contract_equal" => true,
        "grid_identity_equal" => true,
        "data_identity_equal" => true,
        "systems_distinct" => true,
        "scaffold_value_type" => string(eltype(scaffold_initial)),
        "target_value_type" => string(eltype(target_initial)),
        "scaffold_unknown_storage_type" => string(typeof(scaffold_initial)),
        "target_unknown_storage_type" => string(typeof(target_initial)),
        "scaffold_active_unknown_count" => length(scaffold_initial),
        "target_active_unknown_count" => length(target_initial),
    )
end
