"""
$(TYPEDFIELDS)
"""
Base.@kwdef mutable struct TrustRegionSolverSettings #<: NonlinearSolverSettings
    t_1::Float64                                  = 0.25
    t_2::Float64                                  = 1.75
    η_1::Float64                                  = 1e-10
    η_2::Float64                                  = 0.1
    η_3::Float64                                  = 0.5
    max_trust_iters::Int64                        = 100
    error_at_max_trust_iters::Bool                = true
    tol::Float64                                  = 1.e-8
    max_cg_iters::Int64                           = 50
    max_cumulative_cg_iters::Int64                = 1000
    cg_tol::Float64                               = 0.2 * tol
    cg_inexact_solve_ratio::Float64               = 1e-5
    tr_size::Float64                              = 2.0
    min_tr_size::Float64                          = 1e-8
    check_stability::Bool                         = false
    use_preconditioned_inner_product_for_cg::Bool = true
    use_incremental_objective::Bool               = false
    debug_info::Bool                              = true
    over_iter::Int64                              = 0
    verbose::Bool                                 = true
end

function Base.show(io::IO, settings::TrustRegionSolverSettings)
  print(io, "  TrustRegionSolverSettings\n")
  for name in fieldnames(typeof(settings))
    print(io, "        ", rpad(name, 39), " = ", getfield(settings, name), "\n")
  end
  print(io, "\n")
end

"""
$(TYPEDEF)
Steihaug-Toint trust region solver with a dogleg between the Cauchy point and
the truncated preconditioned CG point. With `use_preconditioned_inner_product_for_cg`
the trust region is measured in the norm ``\\|z\\|_M = \\sqrt{z^T M z}`` of the
matrix ``M`` the preconditioner approximates, otherwise in the Euclidean norm.
$(TYPEDFIELDS)
"""
struct TrustRegionSolver{
    RV <: AbstractArray{<:Number, 1},
    Objective
}
    g::RV
    y::RV
    model_res::RV
    cauchy_point::RV
    z::RV
    r::RV
    Pr::RV
    d::RV
    step::RV
    Mv::RV
    objective::Objective
    settings::TrustRegionSolverSettings
    timer::TimerOutput
end

function TrustRegionSolver(
    objective, u, p,
    timer = TimerOutput();
    kwargs...
)
    @timeit timer "TrustRegionSolver - setup" begin
        settings = TrustRegionSolverSettings(; kwargs...)
        vs = ntuple(_ -> create_unknowns(objective), 10)
    end
    return TrustRegionSolver(vs..., objective, settings, timer)
end

_is_on_boundary(step_type::Symbol) = step_type == :boundary || step_type == :neg_curve

# ||v||^2 in the trust region norm, leaves M v in solver.Mv
function _tr_norm_sq(solver::TrustRegionSolver, P, v)
    if solver.settings.use_preconditioned_inner_product_for_cg
        mul!(solver.Mv, P, v)
        return dot(v, solver.Mv)
    end
    return dot(v, v)
end

# tau >= 0 with ||z + tau d|| = Δ given zz = z⋅z, zd = z⋅d, dd = d⋅d
_boundary_tau(tr_size, zz, zd, dd) = (sqrt((tr_size^2 - zz) * dd + zd^2) - zd) / dd

# steepest descent minimizer of the quadratic model, returns its squared norm
function _cauchy_point!(solver::TrustRegionSolver, objective, Uu, p, P, tr_size)
    @timeit solver.timer "Cauchy Point" begin
        g, cp = solver.g, solver.cauchy_point
        gHg = dot(g, hvp(objective, Uu, g, p))
        if gHg > 0
            cp .= (-dot(g, g) / gHg) .* g
            return _tr_norm_sq(solver, P, cp)
        end
        @warn "negative curvature unpreconditioned cauchy point direction found."
        cp .= (-tr_size / sqrt(_tr_norm_sq(solver, P, g))) .* g
        return tr_size * tr_size
    end
end

# Steihaug-Toint truncated CG on g⋅z + z⋅H z / 2, leaves the result in solver.z.
# The M-norm recurrences for z⋅Mz, z⋅Md and d⋅Md are from Gould et al.,
# doi:10.1137/S1052623497322735
function _steihaug_cg!(solver::TrustRegionSolver, objective, Uu, p, P, tr_size)
    @timeit solver.timer "Model Problem" begin
        settings = solver.settings
        z, r, Pr, d = solver.z, solver.r, solver.Pr, solver.d
        preconditioned_norm = settings.use_preconditioned_inner_product_for_cg

        fill!(z, zero(eltype(z)))
        copyto!(r, solver.g)
        rr = dot(r, r)
        cg_tol_sq = max(settings.cg_tol^2, settings.cg_inexact_solve_ratio^2 * rr)
        if rr < cg_tol_sq
            return :interior, 0
        end

        ldiv!(Pr, P, r)
        d .= -Pr
        rPr = dot(r, Pr)

        zz = zero(rPr)
        zd = zero(rPr)
        dd = preconditioned_norm ? rPr : dot(d, d)

        for i in 1:settings.max_cg_iters
            # hvp returns objective storage, used before anything else is assembled
            Hd = hvp(objective, Uu, d, p)
            curvature = dot(d, Hd)
            alpha = rPr / curvature
            zz_new = zz + 2 * alpha * zd + alpha * alpha * dd

            if curvature <= 0
                z .+= _boundary_tau(tr_size, zz, zd, dd) .* d
                return :neg_curve, i
            end
            if zz_new > tr_size^2
                z .+= _boundary_tau(tr_size, zz, zd, dd) .* d
                return :boundary, i
            end

            z .+= alpha .* d
            r .+= alpha .* Hd
            ldiv!(Pr, P, r)
            rPr_new = dot(r, Pr)

            if dot(r, r) < cg_tol_sq
                return :interior, i
            end

            beta = rPr_new / rPr
            rPr = rPr_new
            d .= beta .* d .- Pr

            zz = zz_new
            if preconditioned_norm
                zd = beta * (zd + alpha * dd)
                dd = rPr + beta * beta * dd
            else
                zd = dot(z, d)
                dd = dot(d, d)
            end
        end
        return :max_cg_iters, settings.max_cg_iters
    end
end

# dogleg path from the Cauchy point cp toward the quasi-Newton point,
# cc and nn are their squared trust region norms
function _dogleg_step!(solver::TrustRegionSolver, P, newton_point, cc, nn, tr_size)
    @timeit solver.timer "DogLegStep - solve!" begin
        cp, step = solver.cauchy_point, solver.step
        tt = tr_size * tr_size
        if cc >= tt
            step .= sqrt(tt / cc) .* cp
        elseif cc > nn
            @warn "cp outside newton, preconditioner likely inaccurate"
            copyto!(step, cp)
        elseif nn > tt
            step .= newton_point .- cp
            dd = _tr_norm_sq(solver, P, step)
            zd = solver.settings.use_preconditioned_inner_product_for_cg ?
                dot(cp, solver.Mv) : dot(cp, step)
            step .= cp .+ _boundary_tau(tr_size, cc, zd, dd) .* step
        else
            copyto!(step, newton_point)
        end
        return step
    end
end

function is_converged(solver::TrustRegionSolver, realO, modelO, res_norm, model_res_norm, cgIters, trSize)
    @timeit solver.timer "convergence check" begin
        if res_norm < solver.settings.tol
            print_min_banner(
                solver,
                realO, modelO,
                res_norm,
                model_res_norm,
                cgIters,
                trSize,
                :interior,
                true
            )

            if solver.settings.verbose
                @info "Converged"
                println("") # a bit of output formatting
            end

            if solver.settings.check_stability
                @assert false "hook this up"
            end
            return true
        end
    end
    return false
end

function print_banner(solver::TrustRegionSolver)
    if solver.settings.verbose
        @info "=============================================================================================================================="
        @info "Objective        Model Objective  Residual        Model Residual      CG    TR size"
        @info "=============================================================================================================================="
    end
end

function print_min_banner(
    solver::TrustRegionSolver,
    objective, modelObjective, res, modelRes,
    cgIters, trSize, onBoundary, willAccept
)
    if solver.settings.debug_info && solver.settings.verbose
        str = @sprintf "% 1.6e    % 1.6e    %1.6e    %1.6e    %6i    %1.6e    %s    %s" objective modelObjective res modelRes cgIters trSize onBoundary willAccept
        @info str
    end
    return nothing
end

"""
$(TYPEDSIGNATURES)
Minimize `objective` from `Uu` in place. Returns `true` when converged and
`false` when the trust region became too small or, without
`error_at_max_trust_iters`, the iterations ran out. The preconditioner is updated
at `Uu` first unless `update_preconditioner = false`.
"""
function solve!(solver::TrustRegionSolver, objective, Uu, p, P; update_preconditioner::Bool = true)
    @timeit solver.timer "TrustRegionSolver - solve!" begin
        settings = solver.settings
        g, y, model_res, cp = solver.g, solver.y, solver.model_res, solver.cauchy_point
        tr_size = settings.tr_size

        # gradient may return assembler storage, which every trial gradient
        # overwrites. it is called before value since the objective value
        # uses the external force the gradient assembles
        copyto!(g, gradient(objective, Uu, p))
        o = value(objective, Uu, p)
        g_norm = norm(g)

        if settings.verbose
            @info @sprintf "Initial objective = %1.6e" o
            @info @sprintf "Initial residual  = %1.6e" g_norm
        end

        if update_preconditioner
            update_preconditioner!(P, objective, Uu, p)
        end

        if is_converged(solver, 0.0, 0.0, g_norm, g_norm, 0, tr_size)
            return true
        end

        cumulative_cg_iters = 0
        print_banner(solver)

        tried_new_precond = false

        for i in 1:settings.max_trust_iters
            if i > 1 && i % 25 == 0
                print_banner(solver)
            end

            cc = _cauchy_point!(solver, objective, Uu, p, P, tr_size)

            if cc >= tr_size * tr_size
                @warn "unpreconditioned gradient cauchy point outside trust region at dist = $(sqrt(cc))"
                cp .*= tr_size / sqrt(cc)
                cc = tr_size * tr_size
                newton_point = cp
                step_type = :boundary
                cg_iters = 1
            else
                step_type, cg_iters = _steihaug_cg!(solver, objective, Uu, p, P, tr_size)
                newton_point = solver.z
            end
            nn = _tr_norm_sq(solver, P, newton_point)

            cumulative_cg_iters += cg_iters
            tr_size_used = tr_size
            happy_about_tr_size = false

            while !happy_about_tr_size
                d = _dogleg_step!(solver, P, newton_point, cc, nn, tr_size)

                Hd = hvp(objective, Uu, d, p)
                model_objective = dot(g, d) + 0.5 * dot(d, Hd)
                model_res .= g .+ Hd

                y .= Uu .+ d
                gy = gradient(objective, y, p)
                if settings.use_incremental_objective
                    # trapezoidal rule for the energy along the step
                    real_objective = 0.5 * (dot(g, d) + dot(gy, d))
                else
                    real_objective = value(objective, y, p) - o
                end

                real_res_norm = norm(gy)
                model_res_norm = norm(model_res)

                if is_converged(
                    solver, real_objective, model_objective,
                    real_res_norm, model_res_norm, cg_iters, tr_size_used
                )
                    copyto!(Uu, y)
                    return true
                end

                model_improve = -model_objective
                real_improve = -real_objective
                rho = real_improve / model_improve

                if model_objective > 0 && model_objective > eps(typeof(model_objective))
                    @warn "Found a positive model objective increase.  Debug if you see this."
                    @warn "modelObjective = $model_objective"
                    @warn "realObjective = $real_objective"
                    rho = real_improve / -model_improve
                end

                if !(rho >= settings.η_2)  # write it this way to handle NaNs
                    tr_size *= settings.t_1
                elseif rho > settings.η_3 && _is_on_boundary(step_type)
                    tr_size *= settings.t_2
                end

                will_accept = rho >= settings.η_1 ||
                    (rho >= 0 && real_res_norm <= g_norm)

                print_min_banner(
                    solver,
                    real_objective, model_objective,
                    real_res_norm, model_res_norm,
                    cg_iters, tr_size_used, step_type,
                    will_accept
                )

                if will_accept
                    copyto!(Uu, y)
                    copyto!(g, gy)
                    # equals value(objective, Uu, p) without another assembly
                    o += real_objective
                    g_norm = real_res_norm
                    tried_new_precond = false
                    happy_about_tr_size = true
                else
                    # the trust region shrinks until a step on its boundary is accepted
                    step_type = :boundary
                    cg_iters = 0
                end

                if cg_iters >= settings.max_cg_iters ||
                    cumulative_cg_iters >= settings.max_cumulative_cg_iters
                    update_preconditioner!(P, objective, Uu, p; verbose = settings.verbose)
                    cumulative_cg_iters = 0
                end

                tr_size_used = tr_size

                if tr_size < settings.min_tr_size
                    if !tried_new_precond
                        @info "The trust region is too small, updating precond and trying again."
                        update_preconditioner!(P, objective, Uu, p)
                        cumulative_cg_iters = 0
                        tried_new_precond = true
                        happy_about_tr_size = true
                        tr_size = settings.tr_size
                    else
                        @warn "The trust region is still too small.  Accepting, but be careful."
                        return false
                    end
                end
            end
        end
    end

    if solver.settings.error_at_max_trust_iters
        error("Trust region solver failed to converge in $(solver.settings.max_trust_iters) iterations")
    end
    @info "Reached the maximum number of trust region iterations"
    return false
end
