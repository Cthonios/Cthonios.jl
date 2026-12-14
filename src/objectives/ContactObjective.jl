"""
$(TYPEDEF)
Quasi-static solid mechanics with contact and optional friction. Wraps a
[`QuasiStaticObjective`](@ref) and adds the contact energy of every contact
pair (from `ContactMechanics`) to its value, gradient, Hessian and Hessian
vector product.

The contact search runs at the start of every load step, after the new
Dirichlet values are applied, and again after the predictor of an
`ImplicitSolver`; within the nonlinear solve the candidate facets are fixed
but points still enter and leave contact.

The tangent predictor only sees the bulk stiffness, so it can predict
penetration that the nonlinear solve then removes. A prediction where the
objective is infinite (past the barrier of `BarrierContact`) is halved until
it is finite. `NoPredictor` is the safer choice when contact changes much
within a step.

Self contact is a `ContactPair` of a sideset with itself.

Friction follows OptimiSM: slip is measured from the closest points at the end
of the last load step, and the normal forces that scale friction are frozen
within a nonlinear solve. An `ImplicitSolver` repeats the nonlinear solve with
updated normal forces until they change by less than `friction_tolerance`, at
most `max_friction_iterations` times. This takes the place of the multiplier
updates of OptimiSM's augmented Lagrangian solver. Any other solver runs once
with the normal forces at the end of the last step.
$(TYPEDFIELDS)
"""
mutable struct ContactObjective{
    RT, RV, A, NF,
    O <: QuasiStaticObjective{RT, RV, A, NF},
    F <: AbstractContactFormulation,
    C <: AbstractVector{<:ContactPairCache},
    FR <: AbstractVector{<:FrictionCache}
} <: AbstractSolidMechanicsObjective{RT, RV, A}
    "the assembler of the wrapped objective"
    assembler::A
    "the wrapped bulk objective"
    objective::O
    "contact enforcement, e.g. `PenaltyContact(κ)` or `BarrierContact(κ, δ)`"
    formulation::F
    "one `ContactPairCache` per contact pair, all of one concrete type"
    contact_caches::C
    "one `FrictionCache` per contact pair, or empty without friction"
    friction_caches::FR
    "relative change of the normal forces at which friction has converged"
    friction_tolerance::RT
    "largest number of nonlinear solves with updated normal forces in a step"
    max_friction_iterations::Int
    "contact energy at the last call to `value`"
    contact_energy::RT
    "friction potential of the current step at the last call to `value`"
    friction_energy::RT
    "contact force (gradient of the contact energy) at the last call to `gradient`"
    contact_force::H1Field{RT, RV, NF}
    "friction force (gradient of the friction potential) at the last call to `gradient`"
    friction_force::H1Field{RT, RV, NF}
    "scratch field for Hessian vector products"
    contact_action::H1Field{RT, RV, NF}
    "scratch field for the direction of Hessian vector products"
    direction::H1Field{RT, RV, NF}
    timer::TimerOutput
end

"""
$(TYPEDSIGNATURES)
Add contact between the sidesets of `contact_pairs` (in `mesh`) to the
quasi-static `objective`. `friction` is a friction model such as
`CoulombFriction(μ, s_reg)` for all pairs, or a vector with one model per
pair. The remaining keywords go to
`ContactMechanics.ContactPairCache` (e.g. `discretization`, `max_neighbors`,
`search_tolerance`, `projection_tolerance`, `q_degree`).
"""
function ContactObjective(
    objective::QuasiStaticObjective, mesh,
    contact_pairs::AbstractVector{<:ContactPair},
    formulation::AbstractContactFormulation;
    friction::Union{Nothing, AbstractFrictionModel, AbstractVector{<:AbstractFrictionModel}} = nothing,
    friction_tolerance::Real = 1.e-4,
    max_friction_iterations::Int = 25,
    kwargs...
)
    if isempty(contact_pairs)
        throw(ArgumentError("ContactObjective needs at least one contact pair"))
    end
    asm = assembler(objective)
    caches = create_contact_pair_caches(mesh, contact_pairs; kwargs...)
    friction_caches = _create_friction_caches(friction, caches)
    RT = eltype(asm.constraint_storage)
    return ContactObjective(
        asm, objective, formulation, caches,
        friction_caches, RT(friction_tolerance), max_friction_iterations,
        zero(RT), zero(RT),
        create_field(asm), create_field(asm), create_field(asm), create_field(asm),
        TimerOutput()
    )
end

function ContactObjective(objective::AbstractObjective, mesh, contact_pairs, formulation; kwargs...)
    throw(ArgumentError(
        "Contact is currently only supported for QuasiStaticObjective, got $(typeof(objective).name.name)"
    ))
end

_create_friction_caches(::Nothing, caches) = FrictionCache[]
_create_friction_caches(model::AbstractFrictionModel, caches) = [FrictionCache(model, c) for c in caches]
function _create_friction_caches(models::AbstractVector, caches)
    if length(models) != length(caches)
        throw(ArgumentError("Got $(length(models)) friction models for $(length(caches)) contact pairs"))
    end
    return [FrictionCache(m, c) for (m, c) in zip(models, caches)]
end

has_friction(o::ContactObjective) = !isempty(o.friction_caches)

###############################################################################
# Mapping between full nodal fields and unknowns
###############################################################################
# index into the unknown vector of global dof k, or -1 for a Dirichlet dof.
# Periodic side b dofs map to their side a unknown.
@inline function _unknown_index(dof::DofManager, k::Int)
    if FEC._is_condensed(dof)
        return dof.dof_to_unknown[k] == FEC.DIRICHLET_DOF ? -1 : k
    else
        return FEC.dof_to_unknown_index(dof, k)
    end
end

# g .+= F restricted to the unknowns
function _add_to_unknowns!(g::AbstractVector, dof::DofManager, F::AbstractField)
    data = F.data
    for k in eachindex(data)
        i = _unknown_index(dof, k)
        if i > 0
            g[i] += data[k]
        end
    end
    return g
end

# full field V from the unknowns v (zero on Dirichlet dofs)
function _unknowns_to_field!(V::AbstractField, dof::DofManager, v::AbstractVector)
    data = V.data
    for k in eachindex(data)
        i = _unknown_index(dof, k)
        data[k] = i > 0 ? v[i] : zero(eltype(data))
    end
    return V
end

# contact stiffness on the unknowns, with entries on Dirichlet dofs dropped
function _contact_hessian(o::ContactObjective, p, n_unknowns::Int)
    dof = assembler(o).dof
    RT = eltype(o.contact_force)
    Is, Js, Vs = Int[], Int[], RT[]
    terms = Iterators.flatten((
        ((o.formulation, cache) for cache in o.contact_caches),
        zip(o.friction_caches, o.contact_caches)
    ))
    for (term, cache) in terms
        I_c, J_c, V_c = map(Array, ContactMechanics.contact_stiffness_coo(term, cache, p.coords, p.field))
        for n in eachindex(V_c)
            V_c[n] == zero(RT) && continue
            i = _unknown_index(dof, I_c[n])
            j = _unknown_index(dof, J_c[n])
            if i > 0 && j > 0
                push!(Is, i)
                push!(Js, j)
                push!(Vs, V_c[n])
            end
        end
    end
    return sparse(Is, Js, Vs, n_unknowns, n_unknowns)
end

###############################################################################
# Objective hooks
###############################################################################
# NOTE every call to the wrapped objective assembles with `u` first, which
# also updates p.field to the current full displacement that contact uses.
function FES.gradient(o::ContactObjective, u, p)
    g = gradient(o.objective, u, p)
    fill!(o.contact_force, zero(eltype(o.contact_force)))
    assemble_contact_vector!(o.contact_force, o.formulation, o.contact_caches, p.coords, p.field)
    _add_to_unknowns!(g, assembler(o).dof, o.contact_force)
    if has_friction(o)
        fill!(o.friction_force, zero(eltype(o.friction_force)))
        assemble_contact_vector!(o.friction_force, o.friction_caches, o.contact_caches, p.coords, p.field)
        _add_to_unknowns!(g, assembler(o).dof, o.friction_force)
    end
    return g
end

function FES.hessian(o::ContactObjective, u, p)
    H = hessian(o.objective, u, p)
    return H + _contact_hessian(o, p, length(u))
end

function hessian_symmetric(o::ContactObjective, u, p)
    return hessian(o, u, p) |> Symmetric
end

function FES.hvp(o::ContactObjective, u, v, p)
    Hv = FES.hvp(o.objective, u, v, p)
    dof = assembler(o).dof
    _unknowns_to_field!(o.direction, dof, v)
    fill!(o.contact_action, zero(eltype(o.contact_action)))
    assemble_contact_matrix_action!(
        o.contact_action, o.formulation, o.contact_caches, p.coords, p.field, o.direction
    )
    assemble_contact_matrix_action!(
        o.contact_action, o.friction_caches, o.contact_caches, p.coords, p.field, o.direction
    )
    _add_to_unknowns!(Hv, dof, o.contact_action)
    return Hv
end

function FES.initialize!(o::ContactObjective, u, p)
    FES.initialize!(o.objective, u, p)
    update_contact_interactions!(o, p)
    return nothing
end

function FES.mass_matrix(o::ContactObjective, u, p)
    return FES.mass_matrix(o.objective, u, p)
end

function FES.value(o::ContactObjective, u, p)
    e = value(o.objective, u, p)
    o.contact_energy = contact_energy(o.formulation, o.contact_caches, p.coords, p.field)
    o.friction_energy = contact_energy(o.friction_caches, o.contact_caches, p.coords, p.field)
    return e + o.contact_energy + o.friction_energy
end

"""
$(TYPEDSIGNATURES)
Re-run the contact search in the current configuration `p.coords + p.field`.
"""
function update_contact_interactions!(o::ContactObjective, p)
    @timeit o.timer "contact search" begin
        update_interactions!(o.contact_caches, p.coords, p.field)
    end
    return nothing
end

"""
$(TYPEDSIGNATURES)
Start a new friction step: measure slip from the configuration at the end of
the last load step and take the normal forces from it.
"""
function update_friction!(o::ContactObjective, p)
    has_friction(o) || return nothing
    U_old = o.objective.solution_old
    update_interactions!(o.contact_caches, p.coords, U_old)
    update_friction_points!(o.friction_caches, o.contact_caches, p.coords, U_old)
    update_normal_forces!(o.friction_caches, o.formulation, o.contact_caches, p.coords, U_old)
    return nothing
end

function step!(solver, o::ContactObjective, u, p; verbose = true)
    FEC.update_time!(p)
    FEC.update_bc_values!(p, o.assembler)
    update_friction!(o, p)
    # search with the new boundary values in place
    FEC._update_for_assembly!(p, o.assembler.dof, u)
    update_contact_interactions!(o, p)
    _step_begin_banner(o, p; verbose = verbose)
    solve!(solver, o, u, p)

    # update values at end of step
    gradient(o, u, p)
    value(o, u, p)

    # update old solution
    copyto!(o.objective.solution_old, p.field)
    copyto!(p.state_old, p.state_new)

    _step_end_banner(o, p; verbose = verbose)
    return nothing
end

# the predictor moves u, so the candidates are searched for again before the
# nonlinear solve
function FES.solve!(solver::FES.ImplicitSolver, o::ContactObjective, u, p)
    P = solver.preconditioner
    @info "ImplicitSolver"
    @info "  Predictor"
    u_start = copy(u)
    solve!(solver.predictor, o, u, p, P)
    _back_off_prediction!(o, u, u_start, p)
    @info "  Nonlinear solve"
    solve!(solver.nonlinear_solver, o, u, p, P)
    _solve_friction!(solver, o, u, p, P)
    return nothing
end

# fixed point iteration on the lagged normal forces
function _solve_friction!(solver::FES.ImplicitSolver, o::ContactObjective, u, p, P)
    has_friction(o) || return nothing
    for n in 0:o.max_friction_iterations
        # a solver may leave p.field at a rejected trial state
        FEC._update_for_assembly!(p, o.assembler.dof, u)
        converged = update_normal_forces!(
            o.friction_caches, o.formulation, o.contact_caches, p.coords, p.field;
            tolerance = o.friction_tolerance
        )
        converged && return nothing
        n == o.max_friction_iterations && break
        @info "  Friction iteration $(n + 1)"
        solve!(solver.nonlinear_solver, o, u, p, P)
    end
    @warn "Normal forces for friction did not converge in $(o.max_friction_iterations) iterations"
    return nothing
end

# A predictor blind to contact can step past a barrier (e.g. BarrierContact),
# where the objective is infinite. The predicted increment is halved until
# the objective is finite.
function _back_off_prediction!(o::ContactObjective, u, u_start, p; max_halvings::Int = 10)
    for n in 0:max_halvings
        FEC._update_for_assembly!(p, o.assembler.dof, u)
        update_contact_interactions!(o, p)
        if isfinite(value(o, u, p))
            n > 0 && @info "  Predicted increment scaled by $(0.5^n) to stay inside the contact barrier"
            return nothing
        end
        @. u = 0.5 * (u + u_start)
    end
    copyto!(u, u_start)
    FEC._update_for_assembly!(p, o.assembler.dof, u)
    update_contact_interactions!(o, p)
    @warn "Prediction discarded: the objective is not finite along the predicted increment"
    return nothing
end

# logging hooks
function _step_end_banner(o::ContactObjective, p; verbose::Bool = true)
    if verbose
        inner = o.objective
        @info "External energy        = $(inner.external_energy)"
        @info "Internal energy        = $(inner.internal_energy)"
        @info "Contact energy         = $(o.contact_energy)"
        has_friction(o) && @info "Friction potential     = $(o.friction_energy)"
        @info "Total energy           = $(inner.external_energy + inner.internal_energy + o.contact_energy + o.friction_energy)"
    end
end
