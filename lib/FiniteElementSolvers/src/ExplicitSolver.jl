Base.@kwdef struct ExplicitSolverSettings
    verbose::Bool = true
end

struct ExplicitSolver
    settings::ExplicitSolverSettings
end

function ExplicitSolver(objective, u, p)
    return ExplicitSolver(ExplicitSolverSettings())
end
