# Interface of a constrained objective, i.e. the augmented Lagrangian
#   f(u; λ, κ) = W(u, λ) + Σᵢ φ(cᵢ(u), λᵢ, κᵢ)
# for inequality constraints c(u) ≥ 0, with value, gradient, hvp and
# hessian taken at the multipliers and penalties it stores. W depends on the
# multipliers with friction. multiplier_jvp is ∂(∇ᵤf)/∂λ times a vector.
"""
Multipliers ``\\lambda`` stored by a constrained objective.
"""
function lagrange_multipliers end
"""
Penalties ``\\kappa`` stored by a constrained objective.
"""
function penalty_parameters end
"""
Initial penalties ``\\kappa_0``, which scale the constraints in the NCP error.
"""
function ncp_scaling end
"""
Constraints ``c(u)``, called as `constraint_values(objective, u, p)`.
"""
function constraint_values end
"""
Product ``J v`` with ``J = \\partial c / \\partial u``, called as `constraint_jvp(objective, u, v, p)`.
"""
function constraint_jvp end
"""
Product ``J^T w``, called as `constraint_vjp(objective, u, w, p)`.
"""
function constraint_vjp end
"""
Derivative of the gradient in the multipliers times a vector, called as
`multiplier_jvp(objective, u, v, p)`.
"""
function multiplier_jvp end

"""
$(TYPEDFIELDS)
"""
Base.@kwdef struct AugmentedLagrangeSolverSettings
    penalty_scaling::Float64 = 4.
    target_constraint_decrease_factor::Float64 = 0.75
    relative_gmres_tol::Float64 = 2.e-2
    max_gmres_iters::Int = 100
    gmres_restart::Int = 20
    use_second_order_update::Bool = true
    use_newton_only::Bool = false
    num_initial_low_order_iterations::Int = 3
    inverse_ncp_hessian_bound::Float64 = 1.e-2
    max_al_iters::Int = 100
    max_line_search_iters::Int = 10
    initial_tol_scaling::Float64 = 100.
    tol_ramp_down_iters::Int = 3
    tol::Float64 = 1.e-8
    verbose::Bool = true
end

"""
$(TYPEDEF)
Augmented Lagrangian solver for inequality constrained minimization
``\\min_u W(u)`` subject to ``c(u) \\ge 0``, a port of OptimiSM's `AlSolver`.

Each iteration minimizes the augmented Lagrangian with a
[`TrustRegionSolver`](@ref), then updates the multipliers
``\\lambda \\leftarrow \\max(\\lambda - \\kappa c, 0)`` and multiplies the
penalty of constraints whose NCP error
``\\phi_{FB}(\\kappa_0 c, \\lambda) = \\sqrt{(\\kappa_0 c)^2 + \\lambda^2} - \\kappa_0 c - \\lambda``
did not decrease enough. After `num_initial_low_order_iterations`, each
iteration first takes a GMRES Newton step on the KKT system
``[\\nabla_u f; \\phi_{FB}] = 0`` in ``(u, \\lambda)``, kept only if it reduces the
KKT residual.

The objective implements [`lagrange_multipliers`](@ref),
[`penalty_parameters`](@ref), [`ncp_scaling`](@ref) (``\\kappa_0``),
[`constraint_values`](@ref), [`constraint_jvp`](@ref) and
[`multiplier_jvp`](@ref) along with the usual objective methods.
The warm start of OptimiSM is the predictor of an `ImplicitSolver`.
$(TYPEDFIELDS)
"""
struct AugmentedLagrangeSolver{S <: TrustRegionSolver, RV, W}
    subproblem_solver::S
    settings::AugmentedLagrangeSolverSettings
    y::RV
    vx::RV
    rx::RV
    c::RV
    dfb_dc::RV
    dfb_dl::RV
    λ_save::RV
    ncp_error::RV
    w::RV
    rhs::RV
    workspace::W
    timer::TimerOutput
end

"""
$(TYPEDSIGNATURES)
Keywords go to [`AugmentedLagrangeSolverSettings`](@ref), and
`subproblem_settings` to the settings of the [`TrustRegionSolver`](@ref).
"""
function AugmentedLagrangeSolver(
    objective, u, p,
    timer = TimerOutput();
    subproblem_settings = (;),
    kwargs...
)
    @timeit timer "AugmentedLagrangeSolver - setup" begin
        settings = AugmentedLagrangeSolverSettings(; kwargs...)
        # an inexact minimizer is good enough to continue from, as in OptimiSM
        subproblem_solver = TrustRegionSolver(
            objective, u, p, timer; error_at_max_trust_iters = false, subproblem_settings...
        )
        λ = lagrange_multipliers(objective)
        nx, nc = length(u), length(λ)
        ux() = create_unknowns(objective)
        uc() = zero(λ)
        rhs = similar(λ, nx + nc)
        workspace = Krylov.GmresWorkspace(nx + nc, nx + nc, typeof(rhs); memory = settings.gmres_restart)
    end
    return AugmentedLagrangeSolver(
        subproblem_solver, settings,
        ux(), ux(), ux(),
        uc(), uc(), uc(), uc(), uc(), uc(),
        rhs, workspace, timer
    )
end

@inline function _fischer_burmeister(c, λ, k)
    ck = c * k
    return sqrt(ck * ck + λ * λ) - ck - λ
end

# derivatives of _fischer_burmeister in c and λ, at c = λ = 0 the element
# (-k, -1) of its generalized gradient
@inline function _fischer_burmeister_dc(c, λ, k)
    t = sqrt((c * k)^2 + λ^2)
    return ifelse(t > 0, k * (c * k / t - 1), -k)
end

@inline function _fischer_burmeister_dl(c, λ, k)
    t = sqrt((c * k)^2 + λ^2)
    return ifelse(t > 0, (λ - t) / t, -one(t))
end

# norm of the KKT residual [∇ₓf; ϕ_FB(κ₀c, λ)] at Uu and the stored multipliers
function _total_residual_norm(solver::AugmentedLagrangeSolver, objective, Uu, p)
    g = gradient(objective, Uu, p)
    gg = dot(g, g)
    c = constraint_values(objective, Uu, p)
    w = solver.w
    w .= _fischer_burmeister.(c, lagrange_multipliers(objective), ncp_scaling(objective))
    return sqrt(gg + dot(w, w))
end

# Jacobian of the KKT residual in (u, λ)
struct _KKTJacobian{S, O, V, PT}
    solver::S
    objective::O
    Uu::V
    p::PT
end

Base.size(A::_KKTJacobian) = (length(A.solver.rhs), length(A.solver.rhs))
Base.size(A::_KKTJacobian, i::Integer) = size(A)[i]
Base.eltype(A::_KKTJacobian) = eltype(A.solver.rhs)

function LinearAlgebra.mul!(out, A::_KKTJacobian, v)
    solver, objective, Uu, p = A.solver, A.objective, A.Uu, A.p
    nx = length(Uu)
    vx, rx, w = solver.vx, solver.rx, solver.w
    vl = view(v, nx + 1:length(v))
    out_x = view(out, 1:nx)
    out_l = view(out, nx + 1:length(out))

    copyto!(vx, view(v, 1:nx))
    w .= vl
    copyto!(rx, multiplier_jvp(objective, Uu, w, p))
    out_x .= hvp(objective, Uu, vx, p) .+ rx
    out_l .= solver.dfb_dc .* constraint_jvp(objective, Uu, vx, p) .+ solver.dfb_dl .* vl
    return out
end

# block triangular preconditioner of OptimiSM, with ∂ϕ_FB/∂λ capped away from 0
struct _KKTPreconditioner{S, O, V, PT, PC}
    solver::S
    objective::O
    Uu::V
    p::PT
    P::PC
end

function LinearAlgebra.mul!(out, M::_KKTPreconditioner, v)
    solver, objective, Uu, p = M.solver, M.objective, M.Uu, M.p
    nx = length(Uu)
    cap = solver.settings.inverse_ncp_hessian_bound
    D, w, rx = solver.dfb_dl, solver.w, solver.rx
    lR = view(v, nx + 1:length(v))

    view(out, nx + 1:length(out)) .= lR ./ ifelse.(D .> -cap, -cap, D)
    # OptimiSM scales by D itself here (DInvCapped), kept for fidelity
    w .= lR .* ifelse.(D .> -cap, zero(eltype(D)), D)
    rx .= view(v, 1:nx) .- multiplier_jvp(objective, Uu, w, p)
    ldiv!(solver.vx, M.P, rx)
    copyto!(view(out, 1:nx), solver.vx)
    return out
end

# Newton step on the KKT system, left in solver.workspace.x
function _linear_update!(solver::AugmentedLagrangeSolver, objective, Uu, p, P)
    @timeit solver.timer "AugmentedLagrangeSolver - linear update" begin
        settings = solver.settings
        nx = length(Uu)
        λ, κ0 = lagrange_multipliers(objective), ncp_scaling(objective)
        c = solver.c

        g = gradient(objective, Uu, p)
        copyto!(view(solver.rhs, 1:nx), g)
        copyto!(c, constraint_values(objective, Uu, p))
        @. solver.dfb_dc = _fischer_burmeister_dc(c, λ, κ0)
        @. solver.dfb_dl = _fischer_burmeister_dl(c, λ, κ0)
        rhs_l = view(solver.rhs, nx + 1:length(solver.rhs))
        @. rhs_l = _fischer_burmeister(c, λ, κ0)
        solver.rhs .*= -1

        A = _KKTJacobian(solver, objective, Uu, p)
        N = _KKTPreconditioner(solver, objective, Uu, p, P)
        Krylov.gmres!(
            solver.workspace, A, solver.rhs;
            N = N, ldiv = false, restart = true,
            rtol = settings.relative_gmres_tol, atol = zero(settings.relative_gmres_tol),
            itmax = settings.max_gmres_iters * settings.gmres_restart
        )
        stats = solver.workspace.stats
        if settings.verbose
            @info "  Number of GMRES iters = $(stats.niter)"
        end
        return stats.solved
    end
end

# trust region solve of the augmented Lagrangian, then the multiplier and
# penalty updates
function _solve_sub_step!(solver::AugmentedLagrangeSolver, objective, Uu, p, P)
    settings = solver.settings
    λ, κ, κ0 = lagrange_multipliers(objective), penalty_parameters(objective), ncp_scaling(objective)
    success = solve!(solver.subproblem_solver, objective, Uu, p, P; update_preconditioner = false)

    c = constraint_values(objective, Uu, p)
    @. λ = max(λ - κ * c, zero(eltype(λ)))

    # poor progress unless the NCP error drops by the target factor or is
    # already small relative to the tolerance
    threshold = 10 * settings.tol / sqrt(length(λ))
    ncp_old, w = solver.ncp_error, solver.w
    @. w = abs(_fischer_burmeister(c, λ, κ0))
    @. ncp_old = ifelse(w > max(settings.target_constraint_decrease_factor * ncp_old, threshold), -w, w)
    n_poor = count(<(0), ncp_old)
    if n_poor > 0 && success
        settings.verbose && @info "Poor progress on ncp detected, increasing $n_poor penalty parameters"
        @. κ = ifelse(ncp_old < 0, settings.penalty_scaling * κ, κ)
    end
    @. ncp_old = abs(ncp_old)
    return success
end

"""
$(TYPEDSIGNATURES)
Solve the constrained problem from `Uu` in place. The multipliers and
penalties stored in `objective` carry over between calls.
"""
function solve!(solver::AugmentedLagrangeSolver, objective, Uu, p, P)
    @timeit solver.timer "AugmentedLagrangeSolver - solve!" begin
        settings = solver.settings
        sub_settings = solver.subproblem_solver.settings
        tol, cg_tol = sub_settings.tol, sub_settings.cg_tol
        λ = lagrange_multipliers(objective)
        nx = length(Uu)
        y, λ_save = solver.y, solver.λ_save

        update_preconditioner!(P, objective, Uu, p)

        huge_val = 1.e64
        fill!(solver.ncp_error, huge_val)
        error_norm = huge_val

        try
            for it in 0:settings.max_al_iters - 1
                tol_scaling = it < settings.tol_ramp_down_iters ?
                    settings.initial_tol_scaling^((settings.tol_ramp_down_iters - it) / settings.tol_ramp_down_iters) :
                    one(tol)
                sub_settings.tol = tol_scaling * tol
                sub_settings.cg_tol = tol_scaling * cg_tol

                update_precond = false
                if (settings.use_second_order_update && it >= settings.num_initial_low_order_iterations) ||
                    settings.use_newton_only

                    update_precond = !_linear_update!(solver, objective, Uu, p, P)
                    dxl = solver.workspace.x
                    dx = view(dxl, 1:nx)
                    dl = view(dxl, nx + 1:length(dxl))
                    copyto!(λ_save, λ)

                    for line_search in 1:settings.max_line_search_iters
                        if line_search == settings.max_line_search_iters
                            update_precond = true
                        end
                        y .= Uu .+ dx
                        λ .+= dl
                        trial_error_norm = _total_residual_norm(solver, objective, y, p)
                        if trial_error_norm < error_norm
                            settings.verbose && @info @sprintf "Total error after 2nd order update = %1.6e" trial_error_norm
                            error_norm = trial_error_norm
                            copyto!(Uu, y)
                            break
                        else
                            settings.verbose && @info @sprintf "Total error after 2nd order update = %1.6e, no improvement" trial_error_norm
                            copyto!(λ, λ_save)
                            dxl .*= 0.2
                        end
                    end
                end

                if update_precond
                    update_preconditioner!(P, objective, Uu, p)
                end

                if !settings.use_newton_only
                    _solve_sub_step!(solver, objective, Uu, p, P)
                    error_norm = _total_residual_norm(solver, objective, Uu, p)
                    if settings.verbose
                        @info @sprintf "AL iteration %d: force error = %1.6e, ncp error = %1.6e, total error = %1.6e" it norm(gradient(objective, Uu, p)) norm(solver.ncp_error) error_norm
                    end
                    if error_norm < settings.tol
                        return true
                    end
                end
            end
        finally
            sub_settings.tol = tol
            sub_settings.cg_tol = cg_tol
        end
    end
    error("Augmented Lagrangian solver failed to converge in $(solver.settings.max_al_iters) iterations")
end
