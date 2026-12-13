# Augmented Lagrangian contact between two meshed blocks, on the problem of
# TestContactObjective.jl.
function contact_constraint_helper(
    δ, n_steps; friction = nothing, shear = t -> 0., press = t -> t, penalty = 4.
)
    sim, _ = contact_sim_helper(δ, n_steps; shear = shear, press = press, contact_pairs = ContactPair[])
    u, p = Cthonios.get_unknowns_and_parameters(sim)
    constraint = ContactConstraint(
        sim.mesh, [ContactPair("interface_bottom", "interface_top")]; friction = friction
    )
    o = ConstrainedObjective(Cthonios.get_objective(sim), constraint, u, p; penalty = penalty)
    return sim, o, u, p
end

# tolerances and penalty growth of OptimiSM's FourBodyContact example
function contact_constraint_solver(o, u, p; kwargs...)
    timer = TimerOutput()
    nonlinear_solver = AugmentedLagrangeSolver(
        o, u, p, timer;
        tol = 2.e-7, penalty_scaling = 1.1, target_constraint_decrease_factor = 0.9, verbose = false,
        subproblem_settings = (; tol = 1.e-7, max_trust_iters = 500, verbose = false), kwargs...
    )
    return ImplicitSolver(
        nonlinear_solver, CholeskyPreconditioner(o, u, p, timer), NoPredictor(o, u, p); timer = timer
    )
end

# value, gradient, Hessian, Hessian vector product and multiplier derivative
# agree, with some points in contact and some not
function test_contact_constraint_derivatives(friction)
    Random.seed!(5)
    sim, o, u, p = contact_constraint_helper(0.1, 1; friction = friction)
    dof = o.assembler.dof
    U = create_field(o)
    U.data .+= 2.e-3 * randn(length(U.data))
    FiniteElementContainers.extract_field_unknowns!(u, dof, U)
    U_old = H1Field(U + 1.e-3 * randn(size(U)))
    FiniteElementContainers._update_for_assembly!(p, dof, u)
    Cthonios.update_constraint!(o.constraint, p, U_old)
    nc = length(o.multipliers)
    @test nc == Cthonios.num_constraints(o.constraint)
    o.multipliers .= 2.e-2 .* rand(nc)
    o.penalty .= 3. .+ rand(nc)
    c = copy(FES.constraint_values(o, u, p))
    active = o.multipliers .>= o.penalty .* c
    @test any(active) && !all(active)

    v, w = randn(length(u)), randn(nc)
    @test dot(w, FES.constraint_jvp(o, u, v, p)) ≈ dot(FES.constraint_vjp(o, u, w, p), v)

    # the external force in the value is that of the last gradient
    grad(u) = copy(FES.gradient(o, u, p))
    val(u) = (FES.gradient(o, u, p); FES.value(o, u, p))
    h = 1.e-7
    v ./= norm(v)
    @test (val(u + h * v) - val(u - h * v)) / (2h) ≈ dot(grad(u), v) rtol = 1.e-5
    H = FES.hessian(o, u, p)
    @test H ≈ H' rtol = 1.e-10
    @test copy(FES.hvp(o, u, v, p)) ≈ H * v rtol = 1.e-10
    @test (grad(u + h * v) - grad(u - h * v)) / (2h) ≈ H * v rtol = 1.e-5

    # gradient with respect to the multipliers, linear within the active set
    λ = copy(o.multipliers)
    dg = copy(FES.multiplier_jvp(o, u, w, p))
    o.multipliers .= λ .+ h .* w
    gp = grad(u)
    o.multipliers .= λ .- h .* w
    @test (gp - grad(u)) / (2h) ≈ dg rtol = 1.e-5
end

# without friction the gap closes exactly and the interface carries the
# uniaxial pressure p = (δ - g0) E / 2
function test_contact_constraint_two_blocks(; kwargs...)
    δ = 0.1
    _, o, u, p = contact_constraint_helper(δ, 2)
    solver = contact_constraint_solver(o, u, p; kwargs...)
    FES.initialize!(o, u, p)
    for _ in 1:2
        Cthonios.step!(solver, o, u, p; verbose = false)
    end
    @test maximum(abs, FES.constraint_values(o, u, p)) < 1.e-7
    @test sum(o.multipliers) ≈ (δ - _contact_g0) * _contact_E / 2. rtol = 1.e-5
end

# press then drag, see test_contact_objective_friction
function test_contact_constraint_friction(μ, slides; kwargs...)
    drag = 0.2
    sim, o, u, p = contact_constraint_helper(
        0.05, 4;
        press = t -> min(2. * t, 1.), shear = t -> drag * max(2. * t - 1., 0.),
        friction = CoulombFriction(μ, 1.e-5)
    )
    solver = contact_constraint_solver(o, u, p; kwargs...)
    top = unique(vec(sim.mesh.sideset_side_nodes["interface_top"]))
    bottom = unique(vec(sim.mesh.sideset_side_nodes["interface_bottom"]))
    con = o.constraint
    FES.initialize!(o, u, p)
    for n in 1:4
        Cthonios.step!(solver, o, u, p; verbose = false)
        @test norm(FES.gradient(o, u, p)) < 2.e-7
        @test minimum(FES.constraint_values(o, u, p)) > -1.e-7
        λ = sum(o.multipliers)
        @test λ > 0.
        Cthonios._set_normal_forces!(con, o.multipliers)
        R = CM.assemble_contact_vector!(create_field(o), con.friction_caches, con.contact_caches, p.coords, p.field)
        F = vec(sum(R[:, top], dims = 2))
        @test F ≈ -vec(sum(R[:, bottom], dims = 2)) atol = 1.e-10
        @test norm(F) <= μ * λ * (1. + 1.e-8)
        if n > 2
            slip = sum(p.field[1, top]) / length(top) - sum(p.field[1, bottom]) / length(bottom)
            if slides
                @test F[1] ≈ μ * λ rtol = 1.e-2
                @test slip > 0.1 * drag
            else
                @test 0. < F[1] < 0.9 * μ * λ
                @test abs(slip) < 0.02 * drag
            end
        end
    end
end

# the predictor removes the residual of a small load increment to first order,
# which takes the stiffness of the contact since the top block is pushed through it
function test_constrained_predictor(friction)
    press(t) = t < 0.75 ? 1. : 1. + 1.e-3
    sim, o, u, p = contact_constraint_helper(0.1, 2; friction = friction, press = press)
    solver = contact_constraint_solver(o, u, p)
    FES.initialize!(o, u, p)
    Cthonios.step!(solver, o, u, p; verbose = false)

    FiniteElementContainers.update_time!(p)
    FiniteElementContainers.update_bc_values!(p, o.assembler)
    FiniteElementContainers._update_for_assembly!(p, o.assembler.dof, u)
    Cthonios.update_constraint!(o.constraint, p, o.objective.solution_old)
    g0 = norm(FES.gradient(o, u, p))
    FES.solve!(ConstrainedPredictor(o, u, p), o, u, p, solver.preconditioner)
    @test p.times.time_current ≈ 1.
    @test norm(FES.gradient(o, u, p)) < 1.e-2 * g0
end

@testset "ContactConstraint" begin
    test_constrained_predictor(nothing)
    test_constrained_predictor(CoulombFriction(0.3, 1.e-5))
    test_contact_constraint_derivatives(nothing)
    test_contact_constraint_derivatives(CoulombFriction(0.3, 1.e-4))
    test_contact_constraint_derivatives(CoulombFriction(0.3, 1.e-1))
    for second_order in (true, false)
        test_contact_constraint_two_blocks(; use_second_order_update = second_order)
        test_contact_constraint_friction(0.1, true; use_second_order_update = second_order)
        test_contact_constraint_friction(5., false; use_second_order_update = second_order)
    end
end
