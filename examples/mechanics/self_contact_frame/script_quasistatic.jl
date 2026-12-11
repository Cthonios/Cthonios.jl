using ConstitutiveModels
using Cthonios

# A square frame with slender walls (square_frame.geo) is crushed between
# its top and bottom edges. The side walls buckle into the hole, fold at
# hinges and finally touch each other, all handled as self contact of one
# sideset holding the whole boundary.

# file management
mesh_file = Base.source_dir() * "/square_frame.geo"
output_file = splitext(mesh_file)[1] * "-output.exo"

# Times
n_steps = 75
times = TimeStepper(0., 1., n_steps)

# Physics
physics = (;
    frame = SolidMechanics(PlaneStrain(), Hyperelastic(NeoHookean()))
)
props = Dict(
    "frame" => Dict{String, Any}(
        "density"         => 1.,
        "Young's modulus" => 1.,
        "Poisson's ratio" => 0.3
    )
)

# Boundary Conditions
total_displacement = 0.75
fixed(x, t) = 0.
crushed(x, t) = -total_displacement * t

dirichlet_bcs = [
    DirichletBC("displ_x", fixed; sideset_name = "bottom"),
    DirichletBC("displ_y", fixed; sideset_name = "bottom"),
    DirichletBC("displ_x", fixed; sideset_name = "top"),
    DirichletBC("displ_y", crushed; sideset_name = "top")
]

# Self contact: a sideset paired with itself. The penetration is roughly
# contact pressure / κ; much more than about 5 E / h (h the element size)
# makes the trust region solver work hard when contact first closes.
penalty = 1.e2
contact_pairs = [ContactPair("boundary", "boundary")]

# Simulation
sim = SingleDomainSimulation(
    QuasiStaticObjective,
    mesh_file, output_file,
    times, physics, props;
    dirichlet_bcs = dirichlet_bcs,
    contact_pairs = contact_pairs,
    contact_formulation = PenaltyContact(penalty),
    contact_settings = (; max_neighbors = 8)
)
objective = Cthonios.get_objective(sim)
u, p = Cthonios.get_unknowns_and_parameters(sim)

# Solver
# The tangent predictor uses the bulk stiffness only; the contact search is
# repeated at the predicted configuration before the trust region solve.
timer = TimerOutput()
preconditioner = CholeskyPreconditioner(objective, u, p, timer)
predictor = TangentPredictor(objective, u, p, Val{:gmres}(), timer)
nonlinear_solver = TrustRegionSolver(objective, u, p, timer)
solver = ImplicitSolver(nonlinear_solver, preconditioner, predictor; timer = timer)
Cthonios.run!(
    solver, objective, u, p, sim.mesh, output_file;
    output_settings = Cthonios.OutputSettings(cauchy_stress = true)
)

# Summary of the final state
cache = only(objective.contact_caches)
gaps = Cthonios.ContactMechanics.contact_gaps(cache, p.coords, p.field)
active = filter(<(0.), gaps)
top = sim.mesh.sideset_nodes["top"]

println()
println("Final state")
println("  contact energy                  = ", objective.contact_energy)
println("  active contact points           = ", length(active), " of ", length(gaps))
println("  max penetration                 = ", isempty(active) ? 0. : -minimum(active))
println("  reaction on the top edge (y)    = ", sum(objective.objective.internal_force[2, top]))
println()
show(timer)
println()
