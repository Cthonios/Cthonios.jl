# Mode I fracture of an edge notched square in plane strain with the
# PhaseFieldThreshold model of OptimiSM. The top edge is pulled up, the
# bottom edge is held, and the phase is bounded below by zero.
using ConstitutiveModels
using Cthonios

mesh_file = Base.source_dir() * "/notched_square.geo"
output_file = Base.source_dir() * "/notched_square-output.exo"

physics = (;
    block_1 = PhaseFieldSolidMechanics(PlaneStrain(), PhaseFieldThreshold())
)
props = Dict(
    "block_1" => Dict{String, Any}(
        "density"                      => 1.,
        "Young's modulus"              => 1.,
        "Poisson's ratio"              => 0.25,
        "critical energy release rate" => 0.005,
        "regularization length"        => 0.02
    )
)

δ = 0.15
fixed(x, t) = 0.
pulled(x, t) = δ * t
dirichlet_bcs = [
    DirichletBC("displ_x", fixed; sideset_name = "bottom"),
    DirichletBC("displ_y", fixed; sideset_name = "bottom"),
    DirichletBC("displ_x", fixed; sideset_name = "top"),
    DirichletBC("displ_y", pulled; sideset_name = "top")
]

sim = SingleDomainSimulation(
    QuasiStaticObjective,
    mesh_file, output_file,
    TimeStepper(0., 1., 50), physics, props;
    dirichlet_bcs = dirichlet_bcs,
    objective_settings = (; assembled_hvp = true)
)
u, p = Cthonios.get_unknowns_and_parameters(sim)
objective = BoundConstrainedObjective(
    Cthonios.get_objective(sim), u, p;
    field_name = "phase"
)

timer = TimerOutput()
preconditioner = CholeskyPreconditioner(objective, u, p, timer)
# predictor = TangentPredictor(objective, u, p, Val{:gmres}(), timer)
predictor = NoPredictor()
nonlinear_solver = BoundConstrainedSolver(
    objective, u, p, timer;
    tol = 1.e-7,
    use_second_order_update = false,
    num_initial_low_order_iterations = 1,
    target_constraint_decrease_factor = 1.,
    subproblem_settings = (;
        max_trust_iters = 250,
        tr_size = 0.1,
        min_tr_size = 1.e-12,
        cg_inexact_solve_ratio = 5.e-3,
        # max_cg_iters = 50,
        verbose = false
    )
)
solver = ImplicitSolver(nonlinear_solver, preconditioner, predictor; timer = timer)
Cthonios.run!(solver, objective, u, p, sim.mesh, output_file)
timer
