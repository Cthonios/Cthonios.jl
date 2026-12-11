using ConstitutiveModels
using Cthonios

# file management
mesh_file = Base.source_dir() * "/two_block.geo"
output_file = splitext(mesh_file)[1] * "-output.exo"

# Times
times = TimeStepper(0., 1., 20)

# Physics
physics = (;
    bottom = SolidMechanics(ThreeDimensional(), Hyperelastic(NeoHookean())),
    top = SolidMechanics(ThreeDimensional(), Hyperelastic(NeoHookean()))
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
total_displacement = 0.3
fixed(x, t) = 0.
pushed(x, t) = -total_displacement * t

dirichlet_bcs = [
    DirichletBC("displ_x", fixed; sideset_name = "bottom"),
    DirichletBC("displ_y", fixed; sideset_name = "bottom"),
    DirichletBC("displ_z", fixed; sideset_name = "bottom"),
    DirichletBC("displ_x", fixed; sideset_name = "top"),
    DirichletBC("displ_y", pushed; sideset_name = "top"),
    DirichletBC("displ_z", fixed; sideset_name = "top")
]

# Contact
# The primary surface (first sideset) is projected onto and the secondary
# surface (second sideset) is integrated over. The penalty parameter sets
# the penetration, roughly contact pressure / κ.
penalty = 1.e3
contact_pairs = [
    ContactPair("interface_bottom", "interface_top")
]

# Simulation
sim = SingleDomainSimulation(
    QuasiStaticObjective,
    mesh_file, output_file,
    times, physics, props;
    dirichlet_bcs = dirichlet_bcs,
    contact_pairs = contact_pairs,
    contact_formulation = PenaltyContact(penalty),
    contact_settings = (; max_neighbors = 16)
)
objective = Cthonios.get_objective(sim)
u, p = Cthonios.get_unknowns_and_parameters(sim)

# Solver
# The tangent predictor only knows the bulk stiffness, not contact, so no
# predictor is used here.
timer = TimerOutput()
preconditioner = CholeskyPreconditioner(objective, u, p, timer)
predictor = NoPredictor(objective, u, p)
nonlinear_solver = TrustRegionSolver(objective, u, p, timer)
# nonlinear_solver = Cthonios.NewtonSolver(objective, u, p, timer)
solver = ImplicitSolver(nonlinear_solver, preconditioner, predictor; timer = timer)
Cthonios.run!(solver, objective, u, p, sim.mesh, output_file)

# Summary of the final state
cache = only(values(objective.contact_caches))
gaps = Cthonios.ContactMechanics.contact_gaps(cache, p.coords, p.field)
active = filter(<(0.), gaps)
interface_bottom = unique(vec(sim.mesh.sideset_side_nodes["interface_bottom"]))
interface_top = unique(vec(sim.mesh.sideset_side_nodes["interface_top"]))
contact_force_y = sum(objective.contact_force[2, interface_top])

println()
println("Final state")
println("  contact energy                  = ", objective.contact_energy)
println("  active contact points           = ", length(active), " of ", length(gaps))
println("  max penetration                 = ", isempty(active) ? 0. : -minimum(active))
println("  mean contact pressure (κ |g|)   = ", isempty(active) ? 0. : -penalty * sum(active) / length(active))
println("  contact force on top block (y)  = ", -contact_force_y)
println("  interface x extent, bottom      = ", extrema(p.coords[1, interface_bottom] .+ p.field[1, interface_bottom]))
println("  interface x extent, top         = ", extrema(p.coords[1, interface_top] .+ p.field[1, interface_top]))
println("  interface z extent, bottom      = ", extrema(p.coords[3, interface_bottom] .+ p.field[3, interface_bottom]))
println("  interface z extent, top         = ", extrema(p.coords[3, interface_top] .+ p.field[3, interface_top]))
println()
show(timer)
println()
