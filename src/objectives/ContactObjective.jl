"""
$(TYPEDEF)
Quasi-static solid mechanics with frictionless contact. Wraps a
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
$(TYPEDFIELDS)
"""
mutable struct ContactObjective{
    RT, RV, A, NF,
    O <: QuasiStaticObjective{RT, RV, A, NF},
    F <: AbstractContactFormulation,
    C <: AbstractVector{<:ContactPairCache}
} <: AbstractSolidMechanicsObjective{RT, RV, A}
    "the assembler of the wrapped objective"
    assembler::A
    "the wrapped bulk objective"
    objective::O
    "contact enforcement, e.g. `PenaltyContact(κ)` or `BarrierContact(κ, δ)`"
    formulation::F
    "one `ContactPairCache` per contact pair, all of one concrete type"
    contact_caches::C
    "contact energy at the last call to `value`"
    contact_energy::RT
    "contact force (gradient of the contact energy) at the last call to `gradient`"
    contact_force::H1Field{RT, RV, NF}
    "scratch field for Hessian vector products"
    contact_action::H1Field{RT, RV, NF}
    "scratch field for the direction of Hessian vector products"
    direction::H1Field{RT, RV, NF}
    timer::TimerOutput
end

"""
$(TYPEDSIGNATURES)
Add contact between the sidesets of `contact_pairs` (in `mesh`) to the
quasi-static `objective`. Keywords go to
`ContactMechanics.ContactPairCache` (e.g. `max_neighbors`,
`search_tolerance`, `projection_tolerance`, `q_degree`).
"""
function ContactObjective(
    objective::QuasiStaticObjective, mesh,
    contact_pairs::AbstractVector{<:ContactPair},
    formulation::AbstractContactFormulation;
    kwargs...
)
    if isempty(contact_pairs)
        throw(ArgumentError("ContactObjective needs at least one contact pair"))
    end
    asm = assembler(objective)
    caches = create_contact_pair_caches(mesh, contact_pairs; kwargs...)
    RT = eltype(asm.constraint_storage)
    return ContactObjective(
        asm, objective, formulation, caches, zero(RT),
        create_field(asm), create_field(asm), create_field(asm),
        TimerOutput()
    )
end

function ContactObjective(objective::AbstractObjective, mesh, contact_pairs, formulation; kwargs...)
    throw(ArgumentError(
        "Contact is currently only supported for QuasiStaticObjective, got $(typeof(objective).name.name)"
    ))
end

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
    for cache in o.contact_caches
        I_c, J_c, V_c = ContactMechanics.contact_stiffness_coo(o.formulation, cache, p.coords, p.field)
        I_c, J_c, V_c = Array(I_c), Array(J_c), Array(V_c)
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
    return e + o.contact_energy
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

function step!(solver, o::ContactObjective, u, p; verbose = true)
    FEC.update_time!(p)
    FEC.update_bc_values!(p, o.assembler)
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
        @info "Total energy           = $(inner.external_energy + inner.internal_energy + o.contact_energy)"
    end
end
