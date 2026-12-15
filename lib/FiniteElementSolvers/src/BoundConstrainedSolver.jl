"""
Scaling ``s`` of the unknowns of a bound constrained objective. Its value,
gradient, Hessian and constraints are functions of the scaled unknowns
``\\bar{u} = s \\circ u``.
"""
function dof_scaling end

"""
$(TYPEDEF)
Solver for minimization subject to simple bounds on some unknowns, such as
``0 \\le u_i \\le 1``, a port of OptimiSM's `bound_constrained_solve`. The objective works
in the unknowns scaled by [`dof_scaling`](@ref), typically
``s = \\sqrt{\\mathrm{diag}\\,H_0}`` so that the scaled Hessian has a unit
diagonal, and implements the interface of an [`AugmentedLagrangeSolver`](@ref)
in them. Each solve resets the penalties to their initial values
[`ncp_scaling`](@ref), scales the unknowns, solves with the
[`AugmentedLagrangeSolver`](@ref) and scales back. The multipliers carry over
between solves.

The warm start of OptimiSM is the predictor of an `ImplicitSolver`.
$(TYPEDFIELDS)
"""
struct BoundConstrainedSolver{S <: AugmentedLagrangeSolver, RV}
    al_solver::S
    scaled_unknowns::RV
    timer::TimerOutput
end

"""
$(TYPEDSIGNATURES)
Keywords go to the [`AugmentedLagrangeSolver`](@ref).
"""
function BoundConstrainedSolver(objective, u, p, timer = TimerOutput(); kwargs...)
    @timeit timer "BoundConstrainedSolver - setup" begin
        al_solver = AugmentedLagrangeSolver(objective, u, p, timer; kwargs...)
        scaled_unknowns = create_unknowns(objective)
    end
    return BoundConstrainedSolver(al_solver, scaled_unknowns, timer)
end

"""
$(TYPEDSIGNATURES)
Solve from the unscaled unknowns `Uu` in place.
"""
function solve!(solver::BoundConstrainedSolver, objective, Uu, p, P)
    @timeit solver.timer "BoundConstrainedSolver - solve!" begin
        s = dof_scaling(objective)
        copyto!(penalty_parameters(objective), ncp_scaling(objective))
        x = solver.scaled_unknowns
        x .= s .* Uu
        success = solve!(solver.al_solver, objective, x, p, P)
        Uu .= x ./ s
    end
    return success
end
