import FiniteElementSolvers as FES
using Cthonios
using FiniteElementContainers
using LinearAlgebra
using Random
using Test

# The top unit square of the two block mesh is pushed down by δ onto a rigid
# plane a distance g0 below it. With ν = 0 and x fixed on its top edge the
# solution in contact is uniaxial with σ_yy = -E (δ - g0), which linear
# triangles reproduce exactly, so the multipliers sum to E (δ - g0).
const _al_E = 1.
const _al_g0 = 0.03

function constrained_sim_helper(δ, n_steps)
    mesh_file = Base.source_dir() * "/two_block_tri3_mesh.exo"
    output_file = joinpath(mktempdir(), "rigid_plane.exo")
    material = Dict{String, Any}(
        "density"       => 1.,
        "bulk modulus"  => _al_E / 3.,  # ν = 0
        "shear modulus" => _al_E / 2.
    )
    physics = (;
        bottom = SolidMechanics(PlaneStrain(), LinearElastic()),
        top = SolidMechanics(PlaneStrain(), LinearElastic())
    )
    props = Dict("bottom" => material, "top" => copy(material))
    fixed(x, t) = 0.
    pushed(x, t) = -δ * t
    dirichlet_bcs = [
        DirichletBC("displ_x", fixed; sideset_name = "bottom"),
        DirichletBC("displ_y", fixed; sideset_name = "bottom"),
        DirichletBC("displ_x", fixed; sideset_name = "top"),
        DirichletBC("displ_y", pushed; sideset_name = "top")
    ]
    sim = SingleDomainSimulation(
        QuasiStaticObjective,
        mesh_file, output_file,
        TimeStepper(0., 1., n_steps), physics, props;
        dirichlet_bcs = dirichlet_bcs
    )
    objective = Cthonios.get_objective(sim)
    u, p = Cthonios.get_unknowns_and_parameters(sim)
    y_plane = 0.50001 - _al_g0
    constraint = RigidPlaneConstraint(sim.mesh, "interface_top", [0., y_plane], [0., 1.])
    return sim, objective, constraint, u, p, output_file
end

# value, gradient, Hessian vector product and Hessian of the augmented
# Lagrangian agree with each other and with finite differences, with some
# constraints active and some not
function test_constrained_objective_derivatives()
    Random.seed!(11)
    sim, inner, constraint, u, p, _ = constrained_sim_helper(0.1, 1)
    FEC = FiniteElementContainers
    FEC.update_time!(p)
    FEC.update_bc_values!(p, inner.assembler)
    o = ConstrainedObjective(inner, constraint, u, p)
    @test o isa ConstrainedObjective
    @test Cthonios.num_constraints(constraint) == 11
    @test all(o.constraint_values .≈ _al_g0)

    # top block moved into the plane plus noise
    dof = o.assembler.dof
    U = create_field(o)
    top_nodes = unique(vec(sim.mesh.element_conns["top"]))
    U[2, top_nodes] .= -_al_g0
    U.data .+= 2.e-3 * randn(length(U.data))
    FEC.extract_field_unknowns!(u, dof, U)
    o.multipliers .= 1.e-3 .* rand(length(o.multipliers))
    o.penalty .= 1. .+ rand(length(o.penalty))
    c = copy(FES.constraint_values(o, u, p))
    active = o.multipliers .>= o.penalty .* c
    @test any(active) && !all(active)

    # constraint Jacobian and its transpose agree
    v = randn(length(u))
    w = randn(length(c))
    @test dot(w, FES.constraint_jvp(o, u, v, p)) ≈ dot(FES.constraint_vjp(o, u, w, p), v)

    g = copy(FES.gradient(o, u, p))
    E = FES.value(o, u, p)
    @test o.constraint_energy != 0.
    H = FES.hessian(o, u, p)
    @test H ≈ H' rtol = 1.e-10
    @test copy(FES.hvp(o, u, v, p)) ≈ H * v rtol = 1.e-10

    constrained_dofs = filter(>(0), [Cthonios._unknown_index(dof, k) for k in constraint.dofs[2]])
    h = 1.e-7
    for i in constrained_dofs
        up = copy(u); up[i] += h
        um = copy(u); um[i] -= h
        FES.gradient(o, up, p); Ep = FES.value(o, up, p)
        gp = copy(FES.gradient(o, up, p))
        FES.gradient(o, um, p); Em = FES.value(o, um, p)
        gm = copy(FES.gradient(o, um, p))
        @test (Ep - Em) / (2h) ≈ g[i] rtol = 1.e-5 atol = 1.e-8
        @test (gp - gm) / (2h) ≈ H[:, i] rtol = 1.e-4 atol = 1.e-6
    end
end

function test_constrained_objective_rigid_plane(; kwargs...)
    δ = 0.1
    sim, inner, constraint, u, p, output_file = constrained_sim_helper(δ, 4)
    o = ConstrainedObjective(inner, constraint, u, p)
    timer = TimerOutput()
    preconditioner = CholeskyPreconditioner(o, u, p, timer)
    predictor = TangentPredictor(o, u, p, Val{:gmres}(), timer)
    nonlinear_solver = AugmentedLagrangeSolver(
        o, u, p, timer;
        tol = 1.e-8, subproblem_settings = (; verbose = false), kwargs...
    )
    solver = ImplicitSolver(nonlinear_solver, preconditioner, predictor; timer = timer)
    Cthonios.run!(solver, o, u, p, sim.mesh, output_file; verbose = false)

    # in contact everywhere at the end, with the uniaxial contact force
    c = FES.constraint_values(o, u, p)
    @test maximum(abs, c) < 1.e-7
    @test minimum(o.multipliers) > 0.
    @test sum(o.multipliers) ≈ _al_E * (δ - _al_g0) rtol = 1.e-6
    interface = sim.mesh.sideset_nodes["interface_top"]
    @test all(isapprox.(p.field[2, interface], -_al_g0; atol = 1.e-7))
    @test norm(p.field[1, :]) < 1.e-7
    return nothing
end

@testset "ConstrainedObjective" begin
    test_constrained_objective_derivatives()
    test_constrained_objective_rigid_plane()
    test_constrained_objective_rigid_plane(; use_second_order_update = false)
end
