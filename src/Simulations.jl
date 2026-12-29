function _create_properties(physics, props)
    @assert length(physics) == length(props)
    # for (k1, k2) in zip(keys(physics), keys(props))
    #     @assert k1 == k2
    # end
    # props = map(
    #     (x, y) -> FiniteElementContainers.create_properties(x, y), 
    #     values(physics), values(props)
    # )
    # props = map(Array, props)
    # props = NamedTuple{keys(physics)}(props)
    # return props
    props_new = Dict{String, Any}()
    for (key, val) in pairs(physics)
        key = string(key)
        props_new[key] = FEC.create_properties(val, props[key])
    end
    return props_new
end

abstract type AbstractSimulation end

"""
$(TYPEDSIGNATURES)
Objective of `sim`.
"""
function get_objective(sim::AbstractSimulation)
    return sim.objective
end

"""
$(TYPEDSIGNATURES)
Unknowns and parameters of `sim`.
"""
function get_unknowns_and_parameters(sim::AbstractSimulation)
    return sim.u, sim.p
end

"""
$(TYPEDEF)
A mesh with its physics, loads and objective.
$(TYPEDFIELDS)
"""
struct SingleDomainSimulation{O, U, P, M} <: AbstractSimulation
    objective::O
    u::U
    p::P
    mesh::M
    mesh_file::String
    output_file::String
end

"""
$(TYPEDSIGNATURES)
Set up the problem `objective_type`, e.g. `QuasiStaticObjective`. `physics` and
`properties` have one entry per element block, keyed by its name. Contact needs both
`contact_pairs` and a `contact_formulation`. `contact_settings` go to
[`ContactObjective`](@ref) and `objective_settings` to `objective_type`.
"""
function SingleDomainSimulation(
    objective_type,
    mesh_file::String,
    output_file::String,
    times::TimeStepper,
    physics::NamedTuple,
    properties::Dict{String};
    solution_ics::Vector{<:InitialCondition} = InitialCondition[],
    solution_rate_ics::Vector{<:InitialCondition} = InitialCondition[],
    solution_rate_rate_ics::Vector{<:InitialCondition} = InitialCondition[],
    dirichlet_bcs::Vector{<:DirichletBC} = DirichletBC[],
    neumann_bcs::Vector{<:NeumannBC} = NeumannBC[],
    contact_pairs::Vector{<:ContactPair} = ContactPair[],
    contact_formulation::Union{Nothing, AbstractContactFormulation} = nothing,
    contact_friction::Union{Nothing, AbstractFrictionModel, AbstractVector{<:AbstractFrictionModel}} = nothing,
    contact_settings::NamedTuple = (;),
    objective_settings::NamedTuple = (;),
    use_inplace_methods::Bool = true
)
    mesh = UnstructuredMesh(mesh_file)
    assembler = setup_assembler(objective_type, mesh, physics)
    objective = objective_type(assembler; objective_settings...)
    if !isempty(contact_pairs)
        if contact_formulation === nothing
            throw(ArgumentError(
                "contact_pairs were given without a contact_formulation, e.g. PenaltyContact(κ)"
            ))
        end
        objective = ContactObjective(
            objective, mesh, contact_pairs, contact_formulation;
            friction = contact_friction,
            contact_settings...
        )
    end
    properties = _create_properties(physics, properties)
    p = create_parameters(
        mesh,
        assembler, physics, properties; 
        dirichlet_bcs = dirichlet_bcs,
        ics = solution_ics,
        neumann_bcs = neumann_bcs,
        times = times
    )
    u = create_unknowns(assembler) # need to create after assembler is reset
    return SingleDomainSimulation(objective, u, p, mesh, mesh_file, output_file)
end

