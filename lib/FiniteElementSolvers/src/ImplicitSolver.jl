Base.@kwdef struct ImplicitSolverSettings
    verbose::Bool = true
end

"""
$(TYPEDEF)
Solve a load or time step with a predictor followed by a nonlinear solver.
$(TYPEDFIELDS)
"""
struct ImplicitSolver{
    N,
    P1 <: AbstractPreconditioner,
    P2 <: AbstractPredictor,
}
    nonlinear_solver::N
    preconditioner::P1
    predictor::P2
    settings::ImplicitSolverSettings
    timer::TimerOutput

    function ImplicitSolver(
        nonlinear_solver, preconditioner, predictor;
        settings = ImplicitSolverSettings(),
        timer = TimerOutput()
    )
        new{typeof(nonlinear_solver), typeof(preconditioner), typeof(predictor)}(
            nonlinear_solver, preconditioner, predictor, settings, timer
        )
    end
end

function solve!(solver::ImplicitSolver, objective, u, p)
    P = solver.preconditioner
    # update_preconditioner!(P, objective, u, p)
    @info "ImplicitSolver"
    @info "  Predictor"
    solve!(solver.predictor, objective, u, p, P)
    @info "  Nonlinear solve"
    solve!(solver.nonlinear_solver, objective, u, p, P)
    return nothing
end
