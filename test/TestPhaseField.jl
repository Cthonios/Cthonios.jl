import FiniteElementSolvers as FES
using ConstitutiveModels
using Cthonios
using FiniteElementContainers
using LinearAlgebra
using Random
using Test

# material of OptimiSM's test_PhaseFieldThresholdPatch
const _pf_E = 1.
const _pf_ν = 0.25
const _pf_Gc = 0.2
const _pf_l = 0.25

function phase_field_sim_helper(ux, uy, n_steps; finite_deformations = true, objective_settings = (;))
    mesh_file = (@__DIR__) * "/mesh/phase_field_square.geo"
    output_file = joinpath(mktempdir(), "phase_field.exo")
    model = PhaseFieldThreshold(; finite_deformations = finite_deformations)
    physics = (; block_1 = PhaseFieldSolidMechanics(PlaneStrain(), model))
    props = Dict("block_1" => Dict{String, Any}(
        "density"                      => 1.,
        "Young's modulus"              => _pf_E,
        "Poisson's ratio"              => _pf_ν,
        "critical energy release rate" => _pf_Gc,
        "regularization length"        => _pf_l
    ))
    dirichlet_bcs = [
        DirichletBC("displ_x", ux; sideset_name = "boundary"),
        DirichletBC("displ_y", uy; sideset_name = "boundary")
    ]
    sim = SingleDomainSimulation(
        QuasiStaticObjective, mesh_file, output_file,
        TimeStepper(0., 1., n_steps), physics, props;
        dirichlet_bcs = dirichlet_bcs,
        objective_settings = objective_settings
    )
    u, p = Cthonios.get_unknowns_and_parameters(sim)
    return sim, Cthonios.get_objective(sim), u, p, output_file
end

function phase_field_solver_helper(o, u, p)
    timer = TimerOutput()
    preconditioner = CholeskyPreconditioner(o, u, p, timer)
    nonlinear_solver = BoundConstrainedSolver(
        o, u, p, timer;
        tol = 1.e-8, verbose = false, subproblem_settings = (; verbose = false)
    )
    return ImplicitSolver(nonlinear_solver, preconditioner, NoPredictor(); timer = timer)
end

# value, gradient, Hessian vector product and Hessian of the scaled augmented
# Lagrangian agree with each other and with finite differences
function test_bound_constrained_objective_derivatives(; kwargs...)
    Random.seed!(7)
    ux(x, t) = 0.
    uy(x, t) = 0.1 * t * x[2]
    sim, inner, u, p, _ = phase_field_sim_helper(ux, uy, 1; kwargs...)
    o = BoundConstrainedObjective(inner, u, p; constraint_stiffness_scaling = 0.5)
    @test o isa BoundConstrainedObjective
    # every node has an unknown phase
    @test length(o.constrained_indices) == size(sim.mesh.nodal_coords, 2)
    @test all(o.scaling .> 0)
    @test all(o.multipliers .>= 0)

    FiniteElementContainers.update_time!(p)
    FiniteElementContainers.update_bc_values!(p, o.assembler)
    x = o.scaling .* (0.05 .* rand(length(u)))
    x[o.constrained_indices] .-= 0.5 * maximum(x[o.constrained_indices])
    o.multipliers .= 0.1 .* rand(length(o.multipliers))
    o.penalty .= 1. .+ rand(length(o.penalty))
    c = FES.constraint_values(o, x, p)
    active = o.multipliers .>= o.penalty .* c
    @test any(active) && !all(active)

    v = randn(length(u))
    w = randn(length(c))
    @test dot(w, FES.constraint_jvp(o, x, v, p)) ≈ dot(FES.constraint_vjp(o, x, w, p), v)

    g = copy(FES.gradient(o, x, p))
    FES.value(o, x, p)
    H = FES.hessian(o, x, p)
    @test H ≈ H' rtol = 1.e-10
    @test copy(FES.hvp(o, x, v, p)) ≈ H * v rtol = 1.e-10

    phase_ids = o.constrained_indices[1:3]
    disp_ids = setdiff(1:length(u), o.constrained_indices)[1:3]
    h = 1.e-6
    for i in vcat(phase_ids, disp_ids)
        xp = copy(x); xp[i] += h
        xm = copy(x); xm[i] -= h
        gp = copy(FES.gradient(o, xp, p)); Ep = FES.value(o, xp, p)
        gm = copy(FES.gradient(o, xm, p)); Em = FES.value(o, xm, p)
        @test (Ep - Em) / (2h) ≈ g[i] rtol = 1.e-6 atol = 1.e-9
        @test norm((gp - gm) / (2h) - H[:, i]) < 1.e-6 * norm(H[:, i])
    end
end

# OptimiSM's test_patch_test, an affine displacement below the damage
# threshold, so the phase stays on its bound. As there, the solve starts from
# the affine field since the problem is not convex
function test_phase_field_patch_test()
    G = [0.1 -0.2; 0.4 -0.1]
    b = [0.5, -0.5]
    ux(x, t) = t * (G[1, 1] * x[1] + G[1, 2] * x[2] + b[1])
    uy(x, t) = t * (G[2, 1] * x[1] + G[2, 2] * x[2] + b[2])
    sim, inner, u, p, output_file = phase_field_sim_helper(ux, uy, 1)
    X = sim.mesh.nodal_coords
    U0 = create_field(inner)
    for n in axes(X, 2)
        U0[1, n] = ux(X[:, n], 1.)
        U0[2, n] = uy(X[:, n], 1.)
    end
    FiniteElementContainers.extract_field_unknowns!(u, inner.assembler.dof, U0)
    o = BoundConstrainedObjective(inner, u, p)
    solver = phase_field_solver_helper(o, u, p)
    Cthonios.run!(solver, o, u, p, sim.mesh, output_file; verbose = false)

    U = p.field
    @test maximum(abs, U[1, :] .- (G[1, 1] .* X[1, :] .+ G[1, 2] .* X[2, :] .+ b[1])) < 1.e-9
    @test maximum(abs, U[2, :] .- (G[2, 1] .* X[1, :] .+ G[2, 2] .* X[2, :] .+ b[2])) < 1.e-9
    @test maximum(abs, U[3, :]) < 1.e-8
    # every bound is active with a positive reaction
    @test all(Cthonios.unscaled_multipliers(o) .> 0)
    # the scaled Lagrangian is stationary
    x = o.scaling .* u
    @test norm(FES.gradient(o, x, p)) < 1.e-8
end

# beyond the threshold of uniaxial strain the phase grows. The homogeneous
# state d_h = 1 - 3 Gc / (16 l W0) is a critical point the minimizer can only
# improve on by localizing
function test_phase_field_uniaxial_strain(; objective_settings = (;))
    ε = 0.6
    ux(x, t) = 0.
    uy(x, t) = ε * t * x[2]
    sim, inner, u, p, output_file = phase_field_sim_helper(
        ux, uy, 2; finite_deformations = false, objective_settings = objective_settings
    )
    o = BoundConstrainedObjective(inner, u, p)
    solver = phase_field_solver_helper(o, u, p)
    FES.initialize!(o, u, p)

    # below the threshold at ε / 2
    Cthonios.step!(solver, o, u, p; verbose = false)
    @test maximum(abs, p.field[3, :]) < 1.e-8
    @test maximum(abs, p.field[2, :] .- ε / 2 .* sim.mesh.nodal_coords[2, :]) < 1.e-8

    Cthonios.step!(solver, o, u, p; verbose = false)
    d = p.field[3, :]
    λ = Cthonios.unscaled_multipliers(o)
    @test minimum(d) > -1.e-7
    @test maximum(d) > 0.1
    @test maximum(d) <= 1.
    @test all(λ .>= 0)
    @test maximum(abs, λ .* view(p.field.data, o.constrained_dofs)) < 1.e-8

    λ_lame = _pf_E * _pf_ν / (1 + _pf_ν) / (1 - 2 * _pf_ν)
    μ = _pf_E / 2 / (1 + _pf_ν)
    W0 = (λ_lame / 2 + μ) * ε^2
    c = 3 * _pf_Gc / 8 / _pf_l
    d_h = 1 - c / (2 * W0)
    energy_h = (1 - d_h)^2 * W0 + c * d_h
    @test inner.internal_energy <= energy_h + 1.e-8
end

@testset "Phase field" begin
    test_bound_constrained_objective_derivatives()
    test_bound_constrained_objective_derivatives(; finite_deformations = false)
    test_phase_field_patch_test()
    test_phase_field_uniaxial_strain()
    test_phase_field_uniaxial_strain(; objective_settings = (; assembled_hvp = true))
end
