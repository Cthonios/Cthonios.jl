using ConstitutiveModels
using Cthonios

# file management
mesh_file = Base.source_dir() * "/two_block.geo"
output_file = splitext(mesh_file)[1] * "-friction-output.exo"

# Times
times = TimeStepper(0., 1., 20)

# Physics
physics = (;
    bottom = SolidMechanics(PlaneStrain(), Hyperelastic(NeoHookean())),
    top = SolidMechanics(PlaneStrain(), Hyperelastic(NeoHookean()))
)
props = Dict(
    "bottom" => Dict{String, Any}(
        "density"         => 1.,
        "Young's modulus" => 10.,
        "Poisson's ratio" => 0.3
    ),
    "top" => Dict{String, Any}(
        "density"         => 1.,
        "Young's modulus" => 10.,
        "Poisson's ratio" => 0.3
    )
)

# Boundary Conditions
# press the top block down in the first half and drag it sideways in the second
press_displacement = 0.1
drag_displacement = 0.3
fixed(x, t) = 0.
pushed(x, t) = -press_displacement * min(2. * t, 1.)
dragged(x, t) = drag_displacement * max(2. * t - 1., 0.)

dirichlet_bcs = [
    DirichletBC("displ_x", fixed; sideset_name = "bottom"),
    DirichletBC("displ_y", fixed; sideset_name = "bottom"),
    DirichletBC("displ_x", dragged; sideset_name = "top"),
    DirichletBC("displ_y", pushed; sideset_name = "top")
]

# Simulation
sim = SingleDomainSimulation(
    QuasiStaticObjective,
    mesh_file, output_file,
    times, physics, props;
    dirichlet_bcs = dirichlet_bcs
)
u, p = Cthonios.get_unknowns_and_parameters(sim)

# Contact with friction, enforced by an augmented Lagrangian as in OptimiSM.
# There is one constraint (gap ≥ 0) per quadrature point of the secondary
# surface (second sideset). Its multiplier is the contact force there, which
# also scales friction.
μ = 0.2
friction = CoulombFriction(μ, 1.e-5)
constraint = ContactConstraint(
    sim.mesh, [ContactPair("interface_bottom", "interface_top")];
    friction = friction
)
objective = ConstrainedObjective(Cthonios.get_objective(sim), constraint, u, p; penalty = 100.)

# Solver, with settings like those of OptimiSM's FourBodyContact example
timer = TimerOutput()
preconditioner = CholeskyPreconditioner(objective, u, p, timer)
predictor = NoPredictor(objective, u, p)
nonlinear_solver = AugmentedLagrangeSolver(
    objective, u, p, timer;
    tol = 2.e-7,
    penalty_scaling = 1.1,
    target_constraint_decrease_factor = 0.9,
    subproblem_settings = (; tol = 1.e-7, max_trust_iters = 500, verbose = false)
)
solver = ImplicitSolver(nonlinear_solver, preconditioner, predictor; timer = timer)
Cthonios.run!(solver, objective, u, p, sim.mesh, output_file)

# Summary of the final state
# (the interface deforms, so the horizontal contact force also has a part from
# the normal forces; friction is assembled on its own here)
interface_top = unique(vec(sim.mesh.sideset_side_nodes["interface_top"]))
normal_force = sum(objective.multipliers)
friction_field = Cthonios.create_field(objective)
Cthonios.ContactMechanics.assemble_contact_vector!(
    friction_field, constraint.friction_caches, constraint.contact_caches, p.coords, p.field
)
friction_force = sum(friction_field[1, interface_top])

println()
println("Final state")
println("  min gap                         = ", minimum(objective.constraint_values))
println("  normal force                    = ", normal_force)
println("  friction force                  = ", friction_force)
println("  friction force / normal force   = ", friction_force / normal_force, " (μ = $μ)")
println()
show(timer)
println()
