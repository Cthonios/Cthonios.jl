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

The derivatives are always taken where `constraint_values!` was last called,
so it may store what they need. A constraint whose setup depends on the
configuration implements `update_constraint!(con, p, U_old)`, called at the
start of a load step with the field `U_old` at the end of the last one.

A constraint can add an energy ``Q(U, \\lambda)`` that is linear in the
multipliers, e.g. friction (OptimiSM's `ConstrainedQuasiObjective`), with

- `multiplier_energy(con, p, λ)`, ``Q``
- `multiplier_gradient!(F, con, p, λ)`, adds ``\\nabla_U Q`` to `F`
- `multiplier_hvp!(F, con, p, λ, V)`, adds ``\\nabla_U^2 Q V`` to `F`
- `multiplier_hessian_coo(con, p, λ)`, the field dofs and values of ``\\nabla_U^2 Q``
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

update_constraint!(::AbstractConstraint, p, U_old) = nothing

multiplier_energy(::AbstractConstraint, p, λ) = zero(eltype(λ))
multiplier_gradient!(F, ::AbstractConstraint, p, λ) = F
multiplier_hvp!(F, ::AbstractConstraint, p, λ, V) = F
multiplier_hessian_coo(::AbstractConstraint, p, λ) = Int[], Int[], eltype(λ)[]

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
-\\lambda c + \\frac{\\kappa}{2} c^2 & \\lambda \\ge \\kappa c \\
-\\frac{\\lambda^2}{2\\kappa} & \\text{otherwise}
\\end{cases}
```
plus the energy ``Q(u, \\lambda)`` of constraints with friction, for which the
multipliers are constants in the derivatives with respect to ``u``. Solve it with an `AugmentedLagrangeSolver`, which updates the multipliers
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
    "gradient of the constraint and multiplier terms at the last call to `gradient`, also used as scratch"
    constraint_force::H1Field{RT, RV, NF}
    "scratch field for directions"
    direction::H1Field{RT, RV, NF}
    "constraint and multiplier part of the value at the last call to `value`"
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
    update_constraint!(constraint, p, p.field)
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
    constraint_values!(o.constraint_values, o.constraint, p)
    return constraint_jvp!(o.constraint_scratch, o.constraint, p, o.direction)
end

# Jᵀw + ∇Q(λ) on the unknowns, assumes the constraint values are those at u
function _constraint_vjp!(o::ConstrainedObjective, p, w, λ = nothing)
    F = o.constraint_force
    fill!(F, zero(eltype(F)))
    constraint_vjp!(F, o.constraint, p, w)
    λ === nothing || multiplier_gradient!(F, o.constraint, p, λ)
    FEC.extract_field_unknowns!(o.unknown_scratch, assembler(o).dof, F)
    return o.unknown_scratch
end

function FES.constraint_vjp(o::ConstrainedObjective, u, w, p)
    FEC._update_for_assembly!(p, assembler(o).dof, u)
    constraint_values!(o.constraint_values, o.constraint, p)
    return _constraint_vjp!(o, p, w)
end

# Q is linear in λ, so its part is the gradient of Q at vλ
function FES.multiplier_jvp(o::ConstrainedObjective, u, vλ, p)
    FEC._update_for_assembly!(p, assembler(o).dof, u)
    c = constraint_values!(o.constraint_values, o.constraint, p)
    w = o.constraint_scratch
    w .= ifelse.(o.multipliers .>= o.penalty .* c, .-vλ, zero(eltype(w)))
    return _constraint_vjp!(o, p, w, vλ)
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
    o.constraint_energy = sum(w) + multiplier_energy(o.constraint, p, o.multipliers)
    return e + o.constraint_energy
end

function FES.gradient(o::ConstrainedObjective, u, p)
    g = gradient(o.objective, u, p)
    c = constraint_values!(o.constraint_values, o.constraint, p)
    w = o.constraint_scratch
    w .= .-_al_multiplier.(c, o.multipliers, o.penalty)
    g .+= _constraint_vjp!(o, p, w, o.multipliers)
    return g
end

function FES.hvp(o::ConstrainedObjective, u, v, p)
    Hv = FES.hvp(o.objective, u, v, p)
    Hv .+= _constraint_hvp!(o, p, _direction!(o, v))
    return Hv
end

# constraint and multiplier part of H V on the unknowns at the field in p
function _constraint_hvp!(o::ConstrainedObjective, p, V)
    c = constraint_values!(o.constraint_values, o.constraint, p)
    w = o.constraint_scratch
    constraint_jvp!(w, o.constraint, p, V)
    w .*= _al_stiffness.(c, o.multipliers, o.penalty)
    F = o.constraint_force
    fill!(F, zero(eltype(F)))
    constraint_vjp!(F, o.constraint, p, w)
    # curvature of the constraints, -Σ σᵢ ∇²cᵢ V
    w .= .-_al_multiplier.(c, o.multipliers, o.penalty)
    constraint_hvp!(F, o.constraint, p, w, V)
    multiplier_hvp!(F, o.constraint, p, o.multipliers, V)
    FEC.extract_field_unknowns!(o.unknown_scratch, assembler(o).dof, F)
    return o.unknown_scratch
end

# H_W + Jᵀ diag(κ active) J - Σ σᵢ ∇²cᵢ + ∇²Q on the unknowns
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

    Is, Js, Vs = map(
        vcat,
        constraint_hessian_coo(o.constraint, p, .-_al_multiplier.(c, λ, κ)),
        multiplier_hessian_coo(o.constraint, p, o.multipliers)
    )
    Is = [_unknown_index(dof, k) for k in Is]
    Js = [_unknown_index(dof, k) for k in Js]
    keep = (Is .> 0) .& (Js .> 0)
    C = sparse(Is[keep], Js[keep], Vs[keep], n, n)
    return H + K + C
end

function FES.initialize!(o::ConstrainedObjective, u, p)
    FES.initialize!(o.objective, u, p)
    update_constraint!(o.constraint, p, o.objective.solution_old)
    return nothing
end

FES.mass_matrix(o::ConstrainedObjective, u, p) = FES.mass_matrix(o.objective, u, p)

function step!(solver, o::ConstrainedObjective, u, p; verbose = true)
    FEC.update_time!(p)
    FEC.update_bc_values!(p, o.assembler)
    FEC._update_for_assembly!(p, o.assembler.dof, u)
    update_constraint!(o.constraint, p, o.objective.solution_old)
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

###############################################################################
# Predictor
###############################################################################
"""
$(TYPEDEF)
Warm start of OptimiSM's `augmented_lagrange_solve`: the linear response
``H \\delta u = -H_{ud} \\delta u_d`` to the increment ``\\delta u_d`` of the
Dirichlet dofs, with the Hessian ``H`` of the augmented Lagrangian at the end
of the last load step. A `TangentPredictor` leaves the constraints out of
``H``, so it needs bodies that are held without contact. Increments of
Neumann boundary conditions are not included.
"""
struct ConstrainedPredictor{D, S, F, V} <: FES.AbstractPredictor
    "dof manager without elimination, for increments of the Dirichlet dofs"
    dof::D
    linear_solver::S
    increment::F
    force::F
    rhs::V
    relative_tol::Float64
    timer::TimerOutput
end

function ConstrainedPredictor(
    o::ConstrainedObjective, u, p, timer = TimerOutput(); relative_tol::Real = 1.e-5
)
    asm = assembler(o)
    rhs = create_unknowns(asm)
    linear_solver = FES.KrylovSolver(Val{:cg}(), FES.hessian(o, u, p), rhs; timer = timer)
    dof = DofManager{true}(asm.dof.var)
    return ConstrainedPredictor(dof, linear_solver, create_field(asm), create_field(asm), rhs, Float64(relative_tol), timer)
end

function FES.solve!(predictor::ConstrainedPredictor, o::ConstrainedObjective, u, p, P)
    @timeit predictor.timer "ConstrainedPredictor - solve!" begin
        asm = assembler(o)
        ΔU, F, rhs = predictor.increment, predictor.force, predictor.rhs
        time = p.times.time_current

        FEC._update_for_assembly!(p, asm.dof, u)
        copyto!(ΔU, p.field)
        FEC.update_bc_values!(p.dirichlet_bcs, p.coords, time - p.times.Δt)
        FEC._update_for_assembly!(p, asm.dof, u)
        ΔU .-= p.field

        FES.update_preconditioner!(P, o, u, p)
        FEC.assemble_matrix_action!(
            F, asm.vector_pattern, predictor.dof, stiffness_action!, p.field.data, ΔU.data, p;
            use_inplace_methods = FEC._use_inplace_methods(asm)
        )
        # other actions take the Dirichlet entries of this field to be zero
        fill!(p.hvp_scratch_field, zero(eltype(F)))
        FEC.extract_field_unknowns!(rhs, asm.dof, F)
        rhs .+= _constraint_hvp!(o, p, ΔU)
        rhs .*= -1
        u .+= FES.solve!(
            predictor.linear_solver, FES.hessian(o, u, p), rhs, P;
            atol = 0., rtol = predictor.relative_tol
        )

        FEC.update_bc_values!(p.dirichlet_bcs, p.coords, time)
        FEC._update_for_assembly!(p, asm.dof, u)
    end
    return nothing
end
