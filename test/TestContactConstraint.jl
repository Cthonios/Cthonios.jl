# Augmented Lagrangian contact between two meshed blocks, on the problem of
# TestContactObjective.jl.
function contact_constraint_helper(
    δ, n_steps; friction = nothing, shear = t -> 0., press = t -> t, penalty = 4., settings...
)
    sim, _ = contact_sim_helper(δ, n_steps; shear = shear, press = press, contact_pairs = ContactPair[])
    u, p = Cthonios.get_unknowns_and_parameters(sim)
    constraint = ContactConstraint(
        sim.mesh, [ContactPair("interface_bottom", "interface_top")]; friction = friction, settings...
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
function test_contact_constraint_derivatives(friction; helper = contact_constraint_helper, settings...)
    Random.seed!(5)
    sim, o, u, p = helper(0.1, 1; friction = friction, settings...)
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
function test_contact_constraint_two_blocks(; settings = (;), kwargs...)
    δ = 0.1
    _, o, u, p = contact_constraint_helper(δ, 2; settings...)
    solver = contact_constraint_solver(o, u, p; kwargs...)
    FES.initialize!(o, u, p)
    for _ in 1:2
        Cthonios.step!(solver, o, u, p; verbose = false)
    end
    @test maximum(abs, FES.constraint_values(o, u, p)) < 1.e-7
    @test sum(o.multipliers) ≈ (δ - _contact_g0) * _contact_E / 2. rtol = 1.e-5
end

# press then drag, see test_contact_objective_friction
function test_contact_constraint_friction(μ, slides; settings = (;), kwargs...)
    drag = 0.2
    sim, o, u, p = contact_constraint_helper(
        0.05, 4;
        press = t -> min(2. * t, 1.), shear = t -> drag * max(2. * t - 1., 0.),
        friction = CoulombFriction(μ, 1.e-5), settings...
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

# examples/mechanics/four_block_3d on a coarser mesh
function four_block_helper(
    δ, n_steps; friction = [CoulombFriction(μ, 1.e-4) for μ in (0.25, 0.65, 0.45)],
    press = t -> t, drag = (0., 0.), shear = t -> 0., total_slip = false, settings...
)
    mesh_file = (@__DIR__) * "/mesh/four_block.geo"
    output_file = joinpath(mktempdir(), "four_block.exo")
    material(E) = Dict{String, Any}("density" => 1., "Young's modulus" => E, "Poisson's ratio" => 0.3)
    physics = SolidMechanics(ThreeDimensional(), Hyperelastic(NeoHookean()))
    fixed(x, t) = 0.
    pushed(x, t) = -δ * press(t)
    dragged_x(x, t) = drag[1] * shear(t)
    dragged_z(x, t) = drag[2] * shear(t)
    sim = SingleDomainSimulation(
        QuasiStaticObjective, mesh_file, output_file, TimeStepper(0., 1., n_steps),
        (; block_1 = physics, block_2 = physics, block_3 = physics, block_4 = physics),
        Dict("block_1" => material(0.25), "block_2" => material(10.), "block_3" => material(0.25), "block_4" => material(10.));
        dirichlet_bcs = [
            DirichletBC("displ_x", fixed; sideset_name = "bottom_1"),
            DirichletBC("displ_y", fixed; sideset_name = "bottom_1"),
            DirichletBC("displ_z", fixed; sideset_name = "bottom_1"),
            DirichletBC("displ_x", dragged_x; sideset_name = "top_4"),
            DirichletBC("displ_y", pushed; sideset_name = "top_4"),
            DirichletBC("displ_z", dragged_z; sideset_name = "top_4")
        ]
    )
    u, p = Cthonios.get_unknowns_and_parameters(sim)
    constraint = ContactConstraint(
        sim.mesh, [ContactPair("top_$i", "bottom_$(i + 1)") for i in 1:3];
        friction = friction, total_slip = total_slip, settings...
    )
    o = ConstrainedObjective(Cthonios.get_objective(sim), constraint, u, p; penalty = 10.)
    return sim, o, u, p
end

function four_block_solver(o, u, p; tol = 2.e-7)
    timer = TimerOutput()
    nonlinear_solver = AugmentedLagrangeSolver(
        o, u, p, timer;
        tol = tol, penalty_scaling = 1.1, target_constraint_decrease_factor = 0.9,
        use_second_order_update = false, verbose = false,
        subproblem_settings = (;
            tol = tol / 2, max_trust_iters = 500, tr_size = 0.05, min_tr_size = 1.e-15,
            use_incremental_objective = true, use_preconditioned_inner_product_for_cg = false, verbose = false
        )
    )
    return ImplicitSolver(
        nonlinear_solver, CholeskyPreconditioner(o, u, p, timer), ConstrainedPredictor(o, u, p, timer); timer = timer
    )
end

# sum of the normal forces, friction force and total force on the upper block of every interface
function four_block_interface_forces(sim, o, p)
    con = o.constraint
    frictions = Cthonios._set_normal_forces!(con, o.multipliers)
    return map(1:3) do i
        cache = con.contact_caches[i]
        λ = Cthonios._gap_array(o.multipliers, Cthonios._constraint_ranges(con)[i]...)
        friction = CM.assemble_contact_vector!(create_field(o), frictions[i], cache, p.coords, p.field)
        contact = CM.gap_vjp!(create_field(o), cache, p.coords, p.field, -λ)
        upper = unique(vec(sim.mesh.sideset_side_nodes["bottom_$(i + 1)"]))
        lower = unique(vec(sim.mesh.sideset_side_nodes["top_$i"]))
        force(R, nodes) = vec(sum(R[:, nodes], dims = 2))
        @test force(friction, upper) ≈ -force(friction, lower) atol = 1.e-10
        return sum(λ), force(friction, upper), force(friction, upper) + force(contact, upper)
    end
end

function four_block_step!(solver, sim, o, u, p; tol = 2.e-7)
    Cthonios.step!(solver, o, u, p; verbose = false)
    @test norm(FES.gradient(o, u, p)) < tol
    @test minimum(FES.constraint_values(o, u, p)) > -tol
    forces = four_block_interface_forces(sim, o, p)
    total = forces[1][3]
    for ((λ, F, F_total), friction) in zip(forces, o.constraint.friction_caches)
        @test λ > 0.
        @test norm(F) <= friction.model.coefficient * λ * (1. + 1.e-8)
        # the blocks in between are in equilibrium
        @test F_total ≈ total atol = 10. * tol
    end
    return forces
end

# compressed as in the example, with no net shear by symmetry
function test_four_block_compression(; settings...)
    sim, o, u, p = four_block_helper(0.8, 16; total_slip = true, settings...)
    solver = four_block_solver(o, u, p)
    FES.initialize!(o, u, p)
    λ_old = 0.
    for _ in 1:16
        λ, _, F_total = four_block_step!(solver, sim, o, u, p)[1]
        @test λ > λ_old
        @test hypot(F_total[1], F_total[3]) < 1.e-4 * λ
        λ_old = λ
    end
end

# drag the top of the compressed stack obliquely to the mesh: the interface
# with a small μ slides along the drag and the others stick
function test_four_block_drag(; settings...)
    direction = [0.6, 0., -0.8]
    sim, o, u, p = four_block_helper(
        0.2, 12;
        friction = [CoulombFriction(μ, 1.e-4) for μ in (0.1, 0.65, 0.45)],
        press = t -> min(3. * t, 1.), shear = t -> max(1.5 * t - 0.5, 0.), drag = (0.24, -0.32), settings...
    )
    tol = 5.e-6 # the multipliers stall at tighter tolerances
    solver = four_block_solver(o, u, p; tol = tol)
    FES.initialize!(o, u, p)
    forces = [four_block_step!(solver, sim, o, u, p; tol = tol) for _ in 1:12][end]
    λ, F, _ = forces[1]
    @test norm(F) ≈ 0.1 * λ rtol = 1.e-3
    @test dot(F, direction) ≈ hypot(F[1], F[3]) rtol = 1.e-4
    for (i, μ) in ((2, 0.65), (3, 0.45))
        λ, F, _ = forces[i]
        @test norm(F) < 0.9 * μ * λ
    end
end

@testset "ContactConstraint" begin
    test_constrained_predictor(nothing)
    test_constrained_predictor(CoulombFriction(0.3, 1.e-5))
    for discretization in (GaussPointToSurface(), Mortar())
        settings = (; discretization = discretization)
        for friction in (nothing, CoulombFriction(0.3, 1.e-4), CoulombFriction(0.3, 1.e-1))
            test_contact_constraint_derivatives(friction; settings...)
            test_contact_constraint_derivatives(friction; helper = four_block_helper, settings...)
        end
        for second_order in (true, false)
            kwargs = (; settings = settings, use_second_order_update = second_order)
            test_contact_constraint_two_blocks(; kwargs...)
            test_contact_constraint_friction(0.1, true; kwargs...)
            test_contact_constraint_friction(5., false; kwargs...)
        end
        test_four_block_compression(; settings...)
        test_four_block_drag(; settings...)
    end
end
