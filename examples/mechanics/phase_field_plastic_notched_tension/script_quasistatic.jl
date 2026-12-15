# Ductile mode I fracture of an edge notched square in plane strain with the
# PhaseFieldThresholdPlastic model of OptimiSM, J2 plasticity with linear
# hardening coupled to the threshold phase field. The yield stress is below
# the stress of the damage threshold, so the notch yields first, and the
# crack is driven by the hydrostatic tension ahead of the plastic zone. The
# top edge is pulled up, the bottom edge is held, and the phase is bounded
# irreversibly between zero and one and fixed at zero on the loaded edges.
using ConstitutiveModels
using Cthonios

mesh_file = Base.source_dir() * "/notched_square.geo"
output_file = Base.source_dir() * "/notched_square-output.exo"

physics = (;
    block_1 = PhaseFieldSolidMechanics(PlaneStrain(), PhaseFieldThresholdPlastic())
)
props = Dict(
    "block_1" => Dict{String, Any}(
        "density"                      => 1.,
        "Young's modulus"              => 1.,
        "Poisson's ratio"              => 0.25,
        "critical energy release rate" => 0.01,
        "regularization length"        => 0.02,
        "residual stiffness"           => 1.e-4,  # optional, zero by default
        "yield stress"                 => 0.3,
        "hardening modulus"            => 0.6
    )
)

δ = 0.2
fixed(x, t) = 0.
pulled(x, t) = δ * t
dirichlet_bcs = [
    DirichletBC("displ_x", fixed; sideset_name = "bottom"),
    DirichletBC("displ_y", fixed; sideset_name = "bottom"),
    DirichletBC("displ_x", fixed; sideset_name = "top"),
    DirichletBC("displ_y", pulled; sideset_name = "top"),
    DirichletBC("phase", fixed; sideset_name = "top"),
    DirichletBC("phase", fixed; sideset_name = "bottom")
]

sim = SingleDomainSimulation(
    QuasiStaticObjective,
    mesh_file, output_file,
    TimeStepper(0., 1., 100), physics, props;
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
predictor = NoPredictor()
nonlinear_solver = BoundConstrainedSolver(
    objective, u, p, timer;
    tol = 1.e-7,
    max_al_iters = 300,
    subproblem_settings = (;
        max_trust_iters = 500,
        tr_size = 0.1,
        min_tr_size = 1.e-12,
        cg_inexact_solve_ratio = 5.e-3,
        verbose = false
    )
)
solver = ImplicitSolver(nonlinear_solver, preconditioner, predictor; timer = timer)
Cthonios.run!(solver, objective, u, p, sim.mesh, output_file)
timer
