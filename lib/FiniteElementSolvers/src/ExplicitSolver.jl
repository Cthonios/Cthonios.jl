Base.@kwdef struct ExplicitSolverSettings
    verbose::Bool = true
end

"""
$(TYPEDEF)
Placeholder solver of explicit dynamics, whose steps need no solve.
$(TYPEDFIELDS)
"""
struct ExplicitSolver
    settings::ExplicitSolverSettings
end

function ExplicitSolver(objective, u, p)
    return ExplicitSolver(ExplicitSolverSettings())
end
