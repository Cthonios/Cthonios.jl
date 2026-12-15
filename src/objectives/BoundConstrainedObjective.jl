"""
$(TYPEDEF)
Quasi-static objective ``W(u)`` with the bounds
``\\ell_i \\le u_i \\le h_i`` on the unknowns ``i \\in \\mathcal{I}`` of one
field, e.g. the phase of a phase field fracture model, a port of OptimiSM's
`BoundConstrainedObjective` extended to two sided bounds. It is a function of
the scaled unknowns ``\\bar{u} = s \\circ u``, the augmented Lagrangian
```math
f(\\bar{u}; \\lambda, \\kappa) = W(s^{-1} \\circ \\bar{u})
  + \\sum_{i \\in \\mathcal{I}} \\phi(\\bar{u}_i - s_i \\ell_i, \\lambda^\\ell_i, \\kappa^\\ell_i)
  + \\phi(s_i h_i - \\bar{u}_i, \\lambda^h_i, \\kappa^h_i)
```
with the penalty ``\\phi`` of [`ConstrainedObjective`](@ref), so the
constraints, multipliers and penalties stack the lower bounds over the upper
bounds. With irreversibility the lower bound of each step is the solution of
the previous one, ``\\ell_i = \\max(\\ell_i, u_i^{n})``. The scaling
``s = \\sqrt{\\mathrm{diag}\\,H(u_0)}``, divided by
`constraint_stiffness_scaling` on ``\\mathcal{I}``, gives the scaled Hessian a
unit diagonal. Solve it with a `BoundConstrainedSolver`.
$(TYPEDFIELDS)
"""
mutable struct BoundConstrainedObjective{
    RT, RV, A, NF,
    O <: QuasiStaticObjective{RT, RV, A, NF},
    IV <: AbstractVector{<:Integer}
} <: AbstractSolidMechanicsObjective{RT, RV, A}
    assembler::A
    objective::O
    constrained_indices::IV
    constrained_dofs::IV
    lower_bounds::RV
    upper_bounds::RV
    irreversible::Bool
    scaling::RV
    inv_scaling::RV
    multipliers::RV
    penalty::RV
    ncp_scaling::RV
    constraint_values::RV
    constraint_scratch::RV
    unknowns::RV
    direction::RV
    gradient::RV
    hvp::RV
    constraint_force::RV
    constraint_energy::RT
    timer::TimerOutput
end

"""
$(TYPEDSIGNATURES)
Bound the unknowns of the field `field_name` of `objective` between
`lower_bound` and `upper_bound`. With `irreversible = true` the lower bound
of every step is raised to the solution of the previous step, so the field
can only grow. Following OptimiSM, the penalties start at `penalty` and the
lower bound multipliers at the positive part of the scaled gradient
``s^{-1} \\circ \\nabla W(u)`` on the bounded unknowns; the upper bound
multipliers start at zero. With `scale_unknowns = false` the scaling is one.
"""
function BoundConstrainedObjective(
    objective::QuasiStaticObjective, u, p;
    field_name::String = "phase",
    lower_bound::Real = 0.,
    upper_bound::Real = 1.,
    irreversible::Bool = true,
    constraint_stiffness_scaling::Real = 1.,
    penalty::Real = 0.25,
    scale_unknowns::Bool = true
)
    asm = assembler(objective)
    if FEC._is_condensed(asm.dof)
        throw(ArgumentError("BoundConstrainedObjective does not support condensed dof managers yet"))
    end
    if !(isfinite(lower_bound) && isfinite(upper_bound) && lower_bound < upper_bound)
        throw(ArgumentError("Bounds must be finite with lower_bound < upper_bound"))
    end
    dofs, idx = _field_unknowns(asm.dof, field_name)
    RT = eltype(u)

    s = fill!(similar(u), one(RT))
    if scale_unknowns
        H = hessian(objective, u, p)
        s .= sqrt.(abs.(diag(H)))
        s .= ifelse.(s .> 0, s, one(RT))
        view(s, idx) ./= constraint_stiffness_scaling
    end

    lb = fill!(similar(u, length(idx)), RT(lower_bound))
    ub = fill!(similar(u, length(idx)), RT(upper_bound))
    if irreversible
        lb .= max.(lb, view(u, idx))
    end

    g = gradient(objective, u, p)
    λ = fill!(similar(u, 2 * length(idx)), zero(RT))
    view(λ, 1:length(idx)) .= max.(view(g, idx) ./ view(s, idx), zero(RT))
    κ = fill!(similar(λ), RT(penalty))
    ux() = similar(u)
    return BoundConstrainedObjective(
        asm, objective, idx, dofs, lb, ub, irreversible,
        s, one(RT) ./ s,
        λ, κ, copy(κ), similar(λ), similar(λ),
        ux(), ux(), ux(), ux(), ux(),
        zero(RT), TimerOutput()
    )
end

# field dofs and unknown indices of the unknowns of the field field_name
function _field_unknowns(dof::DofManager, field_name::String)
    field_names = names(dof.var)
    k = findfirst(==(field_name), field_names)
    k === nothing && throw(ArgumentError("No field $field_name in $(field_names)"))
    NF = length(field_names)
    dofs = filter(n -> _unknown_index(dof, n) > 0, k:NF:length(dof))
    ids = [_unknown_index(dof, n) for n in dofs]
    keep = unique(i -> ids[i], eachindex(ids))
    return dofs[keep], ids[keep]
end

_num_bounded(o::BoundConstrainedObjective) = length(o.constrained_indices)
_lower(o::BoundConstrainedObjective, v) = view(v, 1:_num_bounded(o))
_upper(o::BoundConstrainedObjective, v) = view(v, _num_bounded(o) + 1:2 * _num_bounded(o))

"""
$(TYPEDSIGNATURES)
The multipliers of the bounds in the unscaled unknowns, the reaction forces
of the lower bounds stacked over those of the upper bounds. Both are
non-negative.
"""
function unscaled_multipliers(o::BoundConstrainedObjective)
    s = view(o.scaling, o.constrained_indices)
    return vcat(_lower(o, o.multipliers) .* s, _upper(o, o.multipliers) .* s)
end

"""
$(TYPEDSIGNATURES)
The reaction forces of the lower bounds in the unscaled unknowns.
"""
lower_bound_multipliers(o::BoundConstrainedObjective) =
    _lower(o, o.multipliers) .* view(o.scaling, o.constrained_indices)

"""
$(TYPEDSIGNATURES)
The reaction forces of the upper bounds in the unscaled unknowns.
"""
upper_bound_multipliers(o::BoundConstrainedObjective) =
    _upper(o, o.multipliers) .* view(o.scaling, o.constrained_indices)

FES.lagrange_multipliers(o::BoundConstrainedObjective) = o.multipliers
FES.penalty_parameters(o::BoundConstrainedObjective) = o.penalty
FES.ncp_scaling(o::BoundConstrainedObjective) = o.ncp_scaling
FES.dof_scaling(o::BoundConstrainedObjective) = o.scaling

_unscale!(o::BoundConstrainedObjective, x) = o.unknowns .= o.inv_scaling .* x

# c = [x̄ - s ℓ; s h - x̄] on the bounded unknowns, so the constraint Jacobian
# is J = [E; -E] with E the selection of the bounded unknowns
function FES.constraint_values(o::BoundConstrainedObjective, x, p)
    xb = view(x, o.constrained_indices)
    s = view(o.scaling, o.constrained_indices)
    c = o.constraint_values
    _lower(o, c) .= xb .- s .* o.lower_bounds
    _upper(o, c) .= s .* o.upper_bounds .- xb
    return c
end

function FES.constraint_jvp(o::BoundConstrainedObjective, x, v, p)
    vb = view(v, o.constrained_indices)
    w = o.constraint_scratch
    _lower(o, w) .= vb
    _upper(o, w) .= .-vb
    return w
end

function FES.constraint_vjp(o::BoundConstrainedObjective, x, w, p)
    F = fill!(o.constraint_force, zero(eltype(o.constraint_force)))
    view(F, o.constrained_indices) .= _lower(o, w) .- _upper(o, w)
    return F
end

# -Jᵀ (χ ∘ vλ) with χ the indicator of the active constraints
function FES.multiplier_jvp(o::BoundConstrainedObjective, x, vλ, p)
    c = FES.constraint_values(o, x, p)
    λ, κ = o.multipliers, o.penalty
    w = o.constraint_scratch
    w .= ifelse.(λ .>= κ .* c, vλ, zero(eltype(w)))
    F = fill!(o.constraint_force, zero(eltype(o.constraint_force)))
    view(F, o.constrained_indices) .= _upper(o, w) .- _lower(o, w)
    return F
end

function FES.value(o::BoundConstrainedObjective, x, p)
    e = value(o.objective, _unscale!(o, x), p)
    c = FES.constraint_values(o, x, p)
    w = o.constraint_scratch
    w .= _al_energy.(c, o.multipliers, o.penalty)
    o.constraint_energy = sum(w)
    return e + o.constraint_energy
end

function FES.gradient(o::BoundConstrainedObjective, x, p)
    g = o.gradient
    g .= o.inv_scaling .* gradient(o.objective, _unscale!(o, x), p)
    c = FES.constraint_values(o, x, p)
    w = o.constraint_scratch
    w .= _al_multiplier.(c, o.multipliers, o.penalty)
    view(g, o.constrained_indices) .-= _lower(o, w) .- _upper(o, w)
    return g
end

function FES.hvp(o::BoundConstrainedObjective, x, v, p)
    o.direction .= o.inv_scaling .* v
    Hv = o.hvp
    Hv .= o.inv_scaling .* FES.hvp(o.objective, _unscale!(o, x), o.direction, p)
    c = FES.constraint_values(o, x, p)
    w = o.constraint_scratch
    w .= _al_stiffness.(c, o.multipliers, o.penalty)
    view(Hv, o.constrained_indices) .+= (_lower(o, w) .+ _upper(o, w)) .* view(v, o.constrained_indices)
    return Hv
end

# s⁻¹ H s⁻¹ plus the diagonal penalty stiffness of the active bounds
function FES.hessian(o::BoundConstrainedObjective, x, p)
    H = hessian(o.objective, _unscale!(o, x), p)
    D = Diagonal(o.inv_scaling)
    H = D * H * D
    c = FES.constraint_values(o, x, p)
    m = _num_bounded(o)
    for (n, i) in enumerate(o.constrained_indices)
        H[i, i] += _al_stiffness(c[n], o.multipliers[n], o.penalty[n]) +
            _al_stiffness(c[m + n], o.multipliers[m + n], o.penalty[m + n])
    end
    return H
end

FES.initialize!(o::BoundConstrainedObjective, u, p) = FES.initialize!(o.objective, u, p)

FES.mass_matrix(o::BoundConstrainedObjective, u, p) = FES.mass_matrix(o.objective, u, p)

# u is unscaled here, the solver scales it
function step!(solver, o::BoundConstrainedObjective, u, p; verbose = true)
    FEC.update_time!(p)
    FEC.update_bc_values!(p, o.assembler)
    _step_begin_banner(o, p; verbose = verbose)
    if o.irreversible
        o.lower_bounds .= max.(o.lower_bounds, view(u, o.constrained_indices))
    end
    solve!(solver, o, u, p)

    # update values at end of step
    inner = o.objective
    gradient(inner, u, p)
    value(inner, u, p)

    copyto!(inner.solution_old, p.field)
    copyto!(p.state_old, p.state_new)

    _step_end_banner(o, p; verbose = verbose)
    return nothing
end

function _step_end_banner(o::BoundConstrainedObjective, p; verbose::Bool = true)
    if verbose
        inner = o.objective
        @info "External energy        = $(inner.external_energy)"
        @info "Internal energy        = $(inner.internal_energy)"
        @info "Min bounded value      = $(minimum(view(p.field.data, o.constrained_dofs)))"
        @info "Max bounded value      = $(maximum(view(p.field.data, o.constrained_dofs)))"
        @info "Total lower multiplier = $(sum(lower_bound_multipliers(o)))"
        @info "Total upper multiplier = $(sum(upper_bound_multipliers(o)))"
    end
end
