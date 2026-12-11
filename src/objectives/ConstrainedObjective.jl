###############################################################################
# Constraints
###############################################################################
"""
$(TYPEDEF)
Inequality constraints ``c(U) \\ge 0`` on the full field ``U``. A constraint
implements

- `num_constraints(con)`
- `constraint_values!(c, con, p)`, ``c(U)`` with ``U`` = `p.field`
- `constraint_jvp!(Jv, con, p, V)`, ``J V`` for a direction field `V`
- `constraint_vjp!(F, con, p, w)`, adds ``J^T w`` to the field `F`
- `constraint_jacobian_coo(con, p)`, the rows, field dofs and values of ``J``

and, if it is nonlinear,

- `constraint_hvp!(F, con, p, w, V)`, adds ``\\sum_i w_i \\nabla^2 c_i V`` to `F`
- `constraint_hessian_coo(con, p, w)`, the field dofs and values of ``\\sum_i w_i \\nabla^2 c_i``
"""
abstract type AbstractConstraint end

function num_constraints end
function constraint_values! end
function constraint_jvp! end
function constraint_vjp! end
function constraint_jacobian_coo end

constraint_hvp!(F, ::AbstractConstraint, p, w, V) = F

function constraint_hessian_coo(::AbstractConstraint, p, w)
    return Int[], Int[], eltype(w)[]
end

"""
$(TYPEDEF)
Nodes stay on the positive side of a rigid plane through `point` with unit
normal `normal`, one constraint per node:
``c_i = n \\cdot (X_i + U_i - x_0)``.
$(TYPEDFIELDS)
"""
struct RigidPlaneConstraint{ND, RT, IV <: AbstractVector{<:Integer}, RV <: AbstractVector{RT}} <: AbstractConstraint
    "field dofs of the constrained nodes, one index vector per direction"
    dofs::NTuple{ND, IV}
    "unit normal of the plane"
    normal::SVector{ND, RT}
    "signed distance of each node from the plane in the reference configuration"
    reference_distance::RV
end

"""
$(TYPEDSIGNATURES)
Constrain the nodes of the nodeset or sideset `set_name` of `mesh`.
"""
function RigidPlaneConstraint(mesh, set_name::String, point, normal)
    if haskey(mesh.nodeset_nodes, set_name)
        nodes = mesh.nodeset_nodes[set_name]
    elseif haskey(mesh.sideset_nodes, set_name)
        nodes = mesh.sideset_nodes[set_name]
    else
        throw(ArgumentError("No nodeset or sideset named $set_name"))
    end
    nodes = unique(nodes)
    X = mesh.nodal_coords
    ND = size(X, 1)
    n = SVector{ND}(normal) / norm(normal)
    x0 = SVector{ND}(point)
    dofs = ntuple(d -> ND .* (nodes .- 1) .+ d, ND)
    d0 = [dot(n, SVector{ND}(view(X.data, ND * (k - 1) + 1:ND * k)) - x0) for k in nodes]
    return RigidPlaneConstraint(dofs, n, d0)
end

num_constraints(con::RigidPlaneConstraint) = length(con.reference_distance)

function constraint_values!(c, con::RigidPlaneConstraint, p)
    return constraint_jvp!(c, con, p, p.field) .+= con.reference_distance
end

function constraint_jvp!(Jv, con::RigidPlaneConstraint{ND}, p, V) where ND
    fill!(Jv, zero(eltype(Jv)))
    for d in 1:ND
        Jv .+= con.normal[d] .* view(V.data, con.dofs[d])
    end
    return Jv
end

function constraint_vjp!(F, con::RigidPlaneConstraint{ND}, p, w) where ND
    for d in 1:ND
        view(F.data, con.dofs[d]) .+= con.normal[d] .* w
    end
    return F
end

function constraint_jacobian_coo(con::RigidPlaneConstraint{ND}, p) where ND
    nc = num_constraints(con)
    rows = repeat(1:nc, ND)
    cols = reduce(vcat, map(Array, con.dofs))
    vals = repeat(Array(con.normal), inner = nc)
    return rows, cols, vals
end

###############################################################################
# Objective
###############################################################################
# augmented Lagrangian penalty φ(c, λ, κ) of OptimiSM, its multiplier
# estimate σ = -∂φ/∂c and its curvature ∂²φ/∂c²
@inline _al_energy(c, λ, κ) = ifelse(λ >= κ * c, -c * λ + κ * c * c / 2, -λ * λ / (2 * κ))
@inline _al_multiplier(c, λ, κ) = ifelse(λ >= κ * c, λ - κ * c, zero(c))
@inline _al_stiffness(c, λ, κ) = ifelse(λ >= κ * c, κ, zero(κ))

"""
$(TYPEDEF)
Augmented Lagrangian of a quasi-static objective ``W`` with inequality
constraints ``c(U) \\ge 0``, a port of OptimiSM's `ConstrainedObjective`:
```math
f(u; \\lambda, \\kappa) = W(u) + \\sum_i \\phi(c_i, \\lambda_i, \\kappa_i), \\quad
\\phi = \\begin{cases}
-\\lambda c + \\frac{\\kappa}{2} c^2 & \\lambda \\ge \\kappa c \\\\
-\\frac{\\lambda^2}{2\\kappa} & \\text{otherwise}
\\end{cases}
```
Solve it with an `AugmentedLagrangeSolver`, which updates the multipliers
``\\lambda`` and penalties ``\\kappa`` stored here.
$(TYPEDFIELDS)
"""
mutable struct ConstrainedObjective{
    RT, RV, A, NF,
    O <: QuasiStaticObjective{RT, RV, A, NF},
    C <: AbstractConstraint
} <: AbstractSolidMechanicsObjective{RT, RV, A}
    "the assembler of the wrapped objective"
    assembler::A
    "the wrapped objective"
    objective::O
    constraint::C
    "Lagrange multipliers λ"
    multipliers::RV
    "penalty parameters κ"
    penalty::RV
    "initial penalty κ₀, which scales the NCP function"
    ncp_scaling::RV
    "constraint values at the last evaluation"
    constraint_values::RV
    "scratch on the constraints"
    constraint_scratch::RV
    "scratch on the unknowns"
    unknown_scratch::RV
    "scratch field for constraint forces"
    constraint_force::H1Field{RT, RV, NF}
    "scratch field for directions"
    direction::H1Field{RT, RV, NF}
    "constraint part of the value at the last call to `value`"
    constraint_energy::RT
    timer::TimerOutput
end

"""
$(TYPEDSIGNATURES)
Constrain `objective` by `constraint`. Following OptimiSM, the penalties start
at `penalty` and the multipliers at `multiplier_scale * |κ c(u)|`.
"""
function ConstrainedObjective(
    objective::QuasiStaticObjective, constraint::AbstractConstraint, u, p;
    penalty::Number = 4.,
    multiplier_scale::Number = 1.e-4
)
    asm = assembler(objective)
    if FEC._is_condensed(asm.dof)
        throw(ArgumentError("ConstrainedObjective does not support condensed dof managers yet"))
    end
    RT = eltype(asm.constraint_storage)
    nc = num_constraints(constraint)
    c = similar(u, nc)
    FEC._update_for_assembly!(p, asm.dof, u)
    constraint_values!(c, constraint, p)
    κ = fill!(similar(c), RT(penalty))
    λ = multiplier_scale .* abs.(κ .* c)
    return ConstrainedObjective(
        asm, objective, constraint,
        λ, κ, copy(κ), c, similar(c), create_unknowns(asm),
        create_field(asm), create_field(asm), zero(RT),
        TimerOutput()
    )
end

FES.lagrange_multipliers(o::ConstrainedObjective) = o.multipliers
FES.penalty_parameters(o::ConstrainedObjective) = o.penalty
FES.ncp_scaling(o::ConstrainedObjective) = o.ncp_scaling

function FES.constraint_values(o::ConstrainedObjective, u, p)
    FEC._update_for_assembly!(p, assembler(o).dof, u)
    return constraint_values!(o.constraint_values, o.constraint, p)
end

function FES.constraint_jvp(o::ConstrainedObjective, u, v, p)
    FEC._update_for_assembly!(p, assembler(o).dof, u)
    _direction!(o, v)
    return constraint_jvp!(o.constraint_scratch, o.constraint, p, o.direction)
end

# Jᵀw on the unknowns, assumes p.field is at u
function _constraint_vjp!(o::ConstrainedObjective, p, w)
    F = o.constraint_force
    fill!(F, zero(eltype(F)))
    constraint_vjp!(F, o.constraint, p, w)
    FEC.extract_field_unknowns!(o.unknown_scratch, assembler(o).dof, F)
    return o.unknown_scratch
end

function FES.constraint_vjp(o::ConstrainedObjective, u, w, p)
    FEC._update_for_assembly!(p, assembler(o).dof, u)
    return _constraint_vjp!(o, p, w)
end

# direction field of the unknowns v, zero on Dirichlet dofs
function _direction!(o::ConstrainedObjective, v)
    V = o.direction
    fill!(V, zero(eltype(V)))
    FEC.update_field_unknowns!(V, assembler(o).dof, v)
    return V
end

function FES.value(o::ConstrainedObjective, u, p)
    e = value(o.objective, u, p)
    c = constraint_values!(o.constraint_values, o.constraint, p)
    w = o.constraint_scratch
    w .= _al_energy.(c, o.multipliers, o.penalty)
    o.constraint_energy = sum(w)
    return e + o.constraint_energy
end

function FES.gradient(o::ConstrainedObjective, u, p)
    g = gradient(o.objective, u, p)
    c = constraint_values!(o.constraint_values, o.constraint, p)
    w = o.constraint_scratch
    w .= _al_multiplier.(c, o.multipliers, o.penalty)
    g .-= _constraint_vjp!(o, p, w)
    return g
end

function FES.hvp(o::ConstrainedObjective, u, v, p)
    Hv = FES.hvp(o.objective, u, v, p)
    c = constraint_values!(o.constraint_values, o.constraint, p)
    V = _direction!(o, v)
    w = o.constraint_scratch
    constraint_jvp!(w, o.constraint, p, V)
    w .*= _al_stiffness.(c, o.multipliers, o.penalty)
    F = o.constraint_force
    fill!(F, zero(eltype(F)))
    constraint_vjp!(F, o.constraint, p, w)
    # curvature of the constraints, -Σ σᵢ ∇²cᵢ V
    w .= .-_al_multiplier.(c, o.multipliers, o.penalty)
    constraint_hvp!(F, o.constraint, p, w, V)
    FEC.extract_field_unknowns!(o.unknown_scratch, assembler(o).dof, F)
    Hv .+= o.unknown_scratch
    return Hv
end

# H_W + Jᵀ diag(κ active) J - Σ σᵢ ∇²cᵢ on the unknowns
function FES.hessian(o::ConstrainedObjective, u, p)
    H = hessian(o.objective, u, p)
    c = Array(constraint_values!(o.constraint_values, o.constraint, p))
    λ, κ = Array(o.multipliers), Array(o.penalty)
    dof = assembler(o).dof
    n = size(H, 1)

    rows, cols, vals = constraint_jacobian_coo(o.constraint, p)
    keep = [_unknown_index(dof, k) > 0 for k in cols]
    J = sparse(rows[keep], [_unknown_index(dof, k) for k in cols[keep]], vals[keep], length(c), n)
    K = J' * Diagonal(_al_stiffness.(c, λ, κ)) * J

    Is, Js, Vs = constraint_hessian_coo(o.constraint, p, .-_al_multiplier.(c, λ, κ))
    Is = [_unknown_index(dof, k) for k in Is]
    Js = [_unknown_index(dof, k) for k in Js]
    keep = (Is .> 0) .& (Js .> 0)
    C = sparse(Is[keep], Js[keep], Vs[keep], n, n)
    return H + K + C
end

FES.initialize!(o::ConstrainedObjective, u, p) = FES.initialize!(o.objective, u, p)

FES.mass_matrix(o::ConstrainedObjective, u, p) = FES.mass_matrix(o.objective, u, p)

function step!(solver, o::ConstrainedObjective, u, p; verbose = true)
    FEC.update_time!(p)
    FEC.update_bc_values!(p, o.assembler)
    _step_begin_banner(o, p; verbose = verbose)
    solve!(solver, o, u, p)

    # update values at end of step
    gradient(o, u, p)
    value(o, u, p)

    copyto!(o.objective.solution_old, p.field)
    copyto!(p.state_old, p.state_new)

    _step_end_banner(o, p; verbose = verbose)
    return nothing
end

function _step_end_banner(o::ConstrainedObjective, p; verbose::Bool = true)
    if verbose
        inner = o.objective
        @info "External energy        = $(inner.external_energy)"
        @info "Internal energy        = $(inner.internal_energy)"
        @info "Constraint energy      = $(o.constraint_energy)"
        @info "Min constraint value   = $(minimum(o.constraint_values))"
        @info "Total multiplier       = $(sum(o.multipliers))"
    end
end
