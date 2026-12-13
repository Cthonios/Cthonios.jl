using ConstitutiveModels
using Cthonios

# OptimiSM's TwoBodyContactOrig example: an arch is pushed onto another one
# without friction.

# file management
mesh_file = Base.source_dir() * "/two_body.geo"
output_file = splitext(mesh_file)[1] * "-output.exo"

# Times
# the next step does not converge, neither does it in OptimiSM
times = TimeStepper(0., 0.78, 39)

# Physics
physics = (;
    lower = SolidMechanics(PlaneStrain(), Hyperelastic(NeoHookean())),
    upper = SolidMechanics(PlaneStrain(), Hyperelastic(NeoHookean()))
)
props = Dict(
    "lower" => Dict{String, Any}(
        "density"         => 1.,
        "Young's modulus" => 10.,
        "Poisson's ratio" => 0.25
    ),
    "upper" => Dict{String, Any}(
        "density"         => 1.,
        "Young's modulus" => 10.,
        "Poisson's ratio" => 0.25
    )
)

# Boundary Conditions
total_displacement = 4.
fixed(x, t) = 0.
pushed(x, t) = -total_displacement * t

dirichlet_bcs = [
    DirichletBC("displ_x", fixed; sideset_name = "lower_feet"),
    DirichletBC("displ_y", fixed; sideset_name = "lower_feet"),
    DirichletBC("displ_x", fixed; sideset_name = "upper_feet"),
    DirichletBC("displ_y", pushed; sideset_name = "upper_feet")
]

# Simulation
sim = SingleDomainSimulation(
    QuasiStaticObjective,
    mesh_file, output_file,
    times, physics, props;
    dirichlet_bcs = dirichlet_bcs
)
u, p = Cthonios.get_unknowns_and_parameters(sim)

# Contact
constraint = ContactConstraint(
    sim.mesh, [ContactPair("lower_outer", "upper_outer")];
    q_degree = 3,
    gap_smoothing = 0.025,
    search_tolerance = Inf,
    projection_tolerance = Inf,
    max_neighbors = 4
)
objective = ConstrainedObjective(Cthonios.get_objective(sim), constraint, u, p; penalty = 20.)

# Solver
timer = TimerOutput()
preconditioner = CholeskyPreconditioner(objective, u, p, timer)
predictor = ConstrainedPredictor(objective, u, p, timer)
nonlinear_solver = AugmentedLagrangeSolver(
    objective, u, p, timer;
    max_gmres_iters = 50,
    num_initial_low_order_iterations = 5,
    use_second_order_update = true,
    penalty_scaling = 1.1,
    target_constraint_decrease_factor = 0.5,
    tol = 2.e-7,
    subproblem_settings = (;
        use_incremental_objective = false,
        use_preconditioned_inner_product_for_cg = false,
        min_tr_size = 1.e-15,
        tol = 1.e-7,
        verbose = false
    )
)
solver = ImplicitSolver(nonlinear_solver, preconditioner, predictor; timer = timer)
Cthonios.run!(solver, objective, u, p, sim.mesh, output_file)
