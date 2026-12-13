using ConstitutiveModels
using Cthonios

# OptimiSM's FourBodyContact example: a stack of alternately soft and stiff
# blocks is compressed, with friction between them.

# file management
mesh_file = Base.source_dir() * "/four_body.geo"
output_file = splitext(mesh_file)[1] * "-output.exo"

# Times
# the next step does not converge, neither does it in OptimiSM
times = TimeStepper(0., 0.83, 166)

# Physics
physics = (;
    block_1 = SolidMechanics(PlaneStrain(), Hyperelastic(NeoHookean())),
    block_2 = SolidMechanics(PlaneStrain(), Hyperelastic(NeoHookean())),
    block_3 = SolidMechanics(PlaneStrain(), Hyperelastic(NeoHookean())),
    block_4 = SolidMechanics(PlaneStrain(), Hyperelastic(NeoHookean()))
)
soft = Dict{String, Any}(
    "density"         => 1.,
    "Young's modulus" => 0.25,
    "Poisson's ratio" => 0.3
)
stiff = Dict{String, Any}(
    "density"         => 1.,
    "Young's modulus" => 10.,
    "Poisson's ratio" => 0.3
)
props = Dict("block_1" => soft, "block_2" => stiff, "block_3" => soft, "block_4" => stiff)

# Boundary Conditions
total_displacement = 1.
fixed(x, t) = 0.
pushed(x, t) = -total_displacement * t

dirichlet_bcs = [
    DirichletBC("displ_x", fixed; sideset_name = "bottom_1"),
    DirichletBC("displ_y", fixed; sideset_name = "bottom_1"),
    DirichletBC("displ_x", fixed; sideset_name = "top_4"),
    DirichletBC("displ_y", pushed; sideset_name = "top_4")
]

# Simulation
sim = SingleDomainSimulation(
    QuasiStaticObjective,
    mesh_file, output_file,
    times, physics, props;
    dirichlet_bcs = dirichlet_bcs
)
u, p = Cthonios.get_unknowns_and_parameters(sim)

# Contact, with slip measured from the undeformed blocks as in OptimiSM
contact_pairs = [
    ContactPair("top_1", "bottom_2"),
    ContactPair("top_2", "bottom_3"),
    ContactPair("top_3", "bottom_4")
]
constraint = ContactConstraint(
    sim.mesh, contact_pairs;
    friction = [CoulombFriction(μ, 5.e-6) for μ in (0.25, 0.65, 0.45)],
    total_slip = true,
    q_degree = 3,
    gap_smoothing = 0.1 / 14,
    search_tolerance = Inf,
    projection_tolerance = Inf,
    max_neighbors = 4
)
objective = ConstrainedObjective(Cthonios.get_objective(sim), constraint, u, p; penalty = 1000.)

# Solver
timer = TimerOutput()
preconditioner = CholeskyPreconditioner(objective, u, p, timer)
predictor = ConstrainedPredictor(objective, u, p, timer)
nonlinear_solver = AugmentedLagrangeSolver(
    objective, u, p, timer;
    max_gmres_iters = 200,
    num_initial_low_order_iterations = 300,
    use_second_order_update = false,
    penalty_scaling = 1.01,
    target_constraint_decrease_factor = 0.9,
    tol = 2.e-7,
    subproblem_settings = (;
        use_incremental_objective = true,
        use_preconditioned_inner_product_for_cg = false,
        max_trust_iters = 500,
        tr_size = 0.05,
        min_tr_size = 1.e-15,
        tol = 1.e-7,
        verbose = false
    )
)
solver = ImplicitSolver(nonlinear_solver, preconditioner, predictor; timer = timer)
Cthonios.run!(solver, objective, u, p, sim.mesh, output_file)
