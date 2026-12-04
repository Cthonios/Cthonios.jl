Base.@kwdef struct EigenSolverSettings
    n_eigs::Int
    max_iters::Int = 1000
end

struct EigenSolver
    settings::EigenSolverSettings
    timer::TimerOutput
end

function EigenSolver(objective, u, p, n_eigs; timer::TimerOutput = TimerOutput())
    return EigenSolver(
        EigenSolverSettings(n_eigs = n_eigs), timer
    )
end

function solve!(solver::EigenSolver, objective, u, p)
    n_eigs = solver.settings.n_eigs
    K = hessian(objective, u, p)
    M = mass_matrix(objective, u, p)
    vals, vecs = eigs(M, K, nev = n_eigs, which = :LM)
    objective.eigen_vals = vals
    objective.eigen_vecs = vecs
    return nothing
end
