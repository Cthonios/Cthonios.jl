using ConstitutiveModels
using Cthonios

# 3D version of ../optimism_contact/four_body.jl on a coarse mesh: a stack of
# alternately soft and stiff blocks is compressed, with friction between them.

# file management
mesh_file = Base.source_dir() * "/four_block_tet.geo"
output_file = splitext(mesh_file)[1] * "-output.exo"

# Times
times = TimeStepper(0., 0.83, 40)

# Physics
physics = (;
    block_1 = SolidMechanics(ThreeDimensional(), Hyperelastic(NeoHookean())),
    block_2 = SolidMechanics(ThreeDimensional(), Hyperelastic(NeoHookean())),
    block_3 = SolidMechanics(ThreeDimensional(), Hyperelastic(NeoHookean())),
    block_4 = SolidMechanics(ThreeDimensional(), Hyperelastic(NeoHookean()))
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
    DirichletBC("displ_z", fixed; sideset_name = "bottom_1"),
    #
    DirichletBC("displ_x", fixed; sideset_name = "top_4"),
    DirichletBC("displ_y", pushed; sideset_name = "top_4"),
    DirichletBC("displ_z", fixed; sideset_name = "top_4")
]

# Simulation
sim = SingleDomainSimulation(
    QuasiStaticObjective,
    mesh_file, output_file,
    times, physics, props;
    dirichlet_bcs = dirichlet_bcs,
    objective_settings = (;
        assembled_hvp = true
    )
)
u, p = Cthonios.get_unknowns_and_parameters(sim)

# Contact, with slip measured from the undeformed blocks as in the 2D example
contact_pairs = [
    ContactPair("top_1", "bottom_2"),
    ContactPair("top_2", "bottom_3"),
    ContactPair("top_3", "bottom_4")
]
constraint = ContactConstraint(
    sim.mesh, contact_pairs;
    discretization = Mortar(),
    friction = [CoulombFriction(μ, 1.e-4) for μ in (0.25, 0.65, 0.45)],
    total_slip = true
)
# the middle blocks are held by contact only: with a much larger penalty
# large load steps throw them out of the stack
# the blocks start a tiny gap apart. a multiplier_scale above 1 makes every contact
# active from the start, or nothing would hold the middle blocks in the first step
objective = ConstrainedObjective(
    Cthonios.get_objective(sim), constraint, u, p;
    penalty = 10., multiplier_scale = 2.
)

# Solver
# finer meshes or more quadrature points need a looser tolerance, e.g. 5.e-6
tol = 2.e-7
timer = TimerOutput()
preconditioner = CholeskyPreconditioner(objective, u, p, timer)
predictor = ConstrainedPredictor(objective, u, p, timer)
nonlinear_solver = AugmentedLagrangeSolver(
    objective, u, p, timer;
    use_second_order_update = true,
    penalty_scaling = 1.1,
    target_constraint_decrease_factor = 0.9,
    tol = tol,
    subproblem_settings = (;
        use_incremental_objective = false,
        use_preconditioned_inner_product_for_cg = true,
        max_trust_iters = 50,
        tr_size = 0.05,
        min_tr_size = 1.e-15,
        tol = tol / 2,
        verbose = false
    )
)
solver = ImplicitSolver(nonlinear_solver, preconditioner, predictor; timer = timer)
Cthonios.run!(solver, objective, u, p, sim.mesh, output_file)
