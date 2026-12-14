"""
$(TYPEDEF)
Non-penetration between pairs of mesh surfaces for a
[`ConstrainedObjective`](@ref), with optional friction, as in OptimiSM's
`Contact.py`.

There is one constraint per quadrature point of the secondary surfaces, the
signed normal gap to the primary surface, or with `discretization = Mortar()`
one per vertex, an average of that gap around it. Either way the multipliers
are contact forces (not pressures). Gaps without a projection onto the primary
surface get the positive value `inactive_gap`.

Friction adds ``\\sum_q \\lambda_q \\psi(|\\tau_q|)`` to the objective with
the multipliers ``\\lambda_q`` as normal forces (with `Mortar()` their share
at each quadrature point) and the slip ``\\tau_q`` measured from the closest
points at the end of the last load step.

The gap has kinks where a point slides from one primary facet to the next,
which can stall the `AugmentedLagrangeSolver` at tight tolerances.
`gap_smoothing` removes them, in 2D as OptimiSM does and in 3D by blending the
gaps of adjacent facets. The settings of OptimiSM's frictional examples are a
good start: `tol = 2.e-7`, `penalty_scaling = 1.1`,
`target_constraint_decrease_factor = 0.9` and the subproblem settings
`tol = 1.e-7` and `max_trust_iters = 500`.

Interfaces with more quadrature points than nodes, common in 3D, also slow
down the multipliers near the solution, with or without smoothing. `Mortar()`
avoids this with fewer constraints. Otherwise a moderate penalty and a looser
`tol` on fine meshes help, see `examples/mechanics/four_block_3d`.
$(TYPEDFIELDS)
"""
struct ContactConstraint{
    C <: AbstractVector{<:ContactPairCache},
    FR <: AbstractVector{<:FrictionCache}
} <: AbstractConstraint
    "one `ContactPairCache` per contact pair"
    contact_caches::C
    "one `FrictionCache` per contact pair, or empty without friction"
    friction_caches::FR
    "constraint value where a point has no projection"
    inactive_gap::Float64
    "measure slip from the undeformed configuration instead of the last load step"
    total_slip::Bool
end

"""
$(TYPEDSIGNATURES)
Contact between the sidesets of `contact_pairs` in `mesh`. `friction` is a
friction model such as `CoulombFriction(μ, s_reg)` for all pairs, or a vector
with one model per pair. With `total_slip = true` slip is measured from the
undeformed configuration, as in OptimiSM's `FourBodyContact` example, which
only suits monotonic sliding. The remaining keywords go to
`ContactMechanics.ContactPairCache` (e.g. `discretization`, `max_neighbors`,
`search_tolerance`, `projection_tolerance`, `gap_smoothing`, `q_degree`).
"""
function ContactConstraint(
    mesh, contact_pairs::AbstractVector{<:ContactPair};
    friction::Union{Nothing, AbstractFrictionModel, AbstractVector{<:AbstractFrictionModel}} = nothing,
    total_slip::Bool = false,
    kwargs...
)
    caches = create_contact_pair_caches(mesh, contact_pairs; kwargs...)
    # the extent of the mesh is larger than any gap the search can find
    X = mesh.nodal_coords
    inactive_gap = maximum(maximum(X, dims = 2) .- minimum(X, dims = 2))
    return ContactConstraint(caches, _create_friction_caches(friction, caches), inactive_gap, total_slip)
end

# (cache, range of its constraints) for every contact pair
function _constraint_ranges(con::ContactConstraint)
    stops = cumsum(map(ContactMechanics.num_gaps, con.contact_caches))
    return [(c, s - ContactMechanics.num_gaps(c) + 1:s) for (c, s) in zip(con.contact_caches, stops)]
end

_gap_array(v, cache, range) = reshape(view(v, range), ContactMechanics.gap_dims(cache))

num_constraints(con::ContactConstraint) = sum(ContactMechanics.num_gaps, con.contact_caches)

function update_constraint!(con::ContactConstraint, p, U_old)
    if !isempty(con.friction_caches)
        if con.total_slip
            U_old = deepcopy(U_old)
            fill!(U_old, zero(eltype(U_old)))
        end
        update_interactions!(con.contact_caches, p.coords, U_old)
        update_friction_points!(con.friction_caches, con.contact_caches, p.coords, U_old)
    end
    update_interactions!(con.contact_caches, p.coords, p.field)
    return nothing
end

function constraint_values!(c, con::ContactConstraint, p)
    for (cache, r) in _constraint_ranges(con)
        ContactMechanics.signed_gaps!(_gap_array(c, cache, r), cache, p.coords, p.field, con.inactive_gap)
    end
    return c
end

function constraint_jvp!(Jv, con::ContactConstraint, p, V)
    for (cache, r) in _constraint_ranges(con)
        ContactMechanics.gap_jvp!(_gap_array(Jv, cache, r), cache, p.coords, p.field, V)
    end
    return Jv
end

function constraint_vjp!(F, con::ContactConstraint, p, w)
    for (cache, r) in _constraint_ranges(con)
        ContactMechanics.gap_vjp!(F, cache, p.coords, p.field, _gap_array(w, cache, r))
    end
    return F
end

function constraint_hvp!(F, con::ContactConstraint, p, w, V)
    for (cache, r) in _constraint_ranges(con)
        ContactMechanics.gap_hvp!(F, cache, p.coords, p.field, _gap_array(w, cache, r), V)
    end
    return F
end

# concatenate (I, J, V) blocks on the host without their zero padding
function _collect_coo(blocks, ::Type{RT}) where RT
    Is, Js, Vs = Int[], Int[], RT[]
    for block in blocks
        I_c, J_c, V_c = map(Array, block)
        keep = findall(!iszero, V_c)
        append!(Is, view(I_c, keep))
        append!(Js, view(J_c, keep))
        append!(Vs, view(V_c, keep))
    end
    return Is, Js, Vs
end

function constraint_jacobian_coo(con::ContactConstraint, p)
    blocks = map(_constraint_ranges(con)) do (cache, r)
        Is, Js, Vs = ContactMechanics.gap_jacobian_coo(cache, p.coords, p.field)
        return Is .+ (first(r) - 1), Js, Vs
    end
    return _collect_coo(blocks, eltype(p.field))
end

function constraint_hessian_coo(con::ContactConstraint, p, w)
    w = copyto!(similar(p.field.data, length(w)), w)
    blocks = map(_constraint_ranges(con)) do (cache, r)
        ContactMechanics.gap_hessian_coo(cache, p.coords, p.field, _gap_array(w, cache, r))
    end
    return _collect_coo(blocks, eltype(p.field))
end

###############################################################################
# Friction, linear in the multipliers
###############################################################################
function _set_normal_forces!(con::ContactConstraint, λ)
    for (friction, (cache, r)) in zip(con.friction_caches, _constraint_ranges(con))
        ContactMechanics.set_normal_forces!(friction, cache, _gap_array(λ, cache, r))
    end
    return con.friction_caches
end

function multiplier_energy(con::ContactConstraint, p, λ)
    return contact_energy(_set_normal_forces!(con, λ), con.contact_caches, p.coords, p.field)
end

function multiplier_gradient!(F, con::ContactConstraint, p, λ)
    return assemble_contact_vector!(F, _set_normal_forces!(con, λ), con.contact_caches, p.coords, p.field)
end

function multiplier_hvp!(F, con::ContactConstraint, p, λ, V)
    return assemble_contact_matrix_action!(
        F, _set_normal_forces!(con, λ), con.contact_caches, p.coords, p.field, V
    )
end

function multiplier_hessian_coo(con::ContactConstraint, p, λ)
    frictions = _set_normal_forces!(con, λ)
    blocks = [
        ContactMechanics.contact_stiffness_coo(f, c, p.coords, p.field)
        for (f, c) in zip(frictions, con.contact_caches)
    ]
    return _collect_coo(blocks, eltype(p.field))
end
