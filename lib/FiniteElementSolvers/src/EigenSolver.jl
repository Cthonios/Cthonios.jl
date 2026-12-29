Base.@kwdef struct EigenSolverSettings
    n_eigs::Int
    max_iters::Int = 1000
end

"""
$(TYPEDEF)
Lowest natural frequencies of an eigen objective with Arpack.
$(TYPEDFIELDS)
"""
struct EigenSolver
    settings::EigenSolverSettings
    timer::TimerOutput
end

function EigenSolver(objective, u, p, n_eigs; timer::TimerOutput = TimerOutput())
    return EigenSolver(
        EigenSolverSettings(n_eigs = n_eigs), timer
    )
end

# function solve!(solver::EigenSolver, objective, u, p)
#     n_eigs = solver.settings.n_eigs
#     K = hessian(objective, u, p)
#     M = mass_matrix(objective, u, p)
#     vals, vecs = eigs(M, K, nev = n_eigs, which = :LM)
#     objective.eigen_vals = vals
#     objective.eigen_vecs = vecs
#     return nothing
# end

function solve!(solver::EigenSolver, objective, u, p)
    K = hessian(objective, u, p)
    M = mass_matrix(objective, u, p)

    # enforce exact symmetry
    K = (K + K') / 2
    M = (M + M') / 2

    vals, vecs, nconv = eigs(
        M, K;
        nev = solver.settings.n_eigs,
        which = :LM,
        maxiter = solver.settings.max_iters
    )
    nconv >= solver.settings.n_eigs || @warn "Only $nconv eigenpairs converged"

    ν = real.(vals)
    V = real.(vecs)
    order = sortperm(ν; rev = true)   # ascending frequency
    ν, V = ν[order], V[:, order]

    # mass normalize: v' M v = 1
    # for v in eachcol(V)
    #     v ./= sqrt(dot(v, M * v))
    # end

    objective.eigen_vals = ν
    objective.eigen_vecs = V
    return nothing
end
