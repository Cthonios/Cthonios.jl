using ConstitutiveModels
using Cthonios

# The crushed square frame of script_quasistatic.jl with OptimiSM's barrier
# contact in place of the penalty. With ĝ = 1 + g / δ the contact energy
# density is κ (1 / ĝ + ĝ - 2) wherever the gap g is negative, so the overlap
# can never reach δ: the energy is infinite there and the trust region solver
# rejects any step that would get there.

# file management
mesh_file = Base.source_dir() * "/square_frame.geo"
output_file = splitext(mesh_file)[1] * "-barrier-output.exo"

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

# Self contact with a barrier. The largest overlap δ is a small fraction of
# the element size (thickness / n_thickness in square_frame.geo). For small
# overlaps the barrier acts like a penalty 2 κ / δ², so κ is set to match the
# penalty of script_quasistatic.jl there; deeper overlaps stiffen without
# bound.
element_size = 0.05 / 4
max_overlap = 0.25 * element_size
small_overlap_penalty = 1.e2
stiffness = 0.5 * small_overlap_penalty * max_overlap^2
formulation = BarrierContact(stiffness, max_overlap)
contact_pairs = [ContactPair("boundary", "boundary")]

# Simulation
sim = SingleDomainSimulation(
    QuasiStaticObjective,
    mesh_file, output_file,
    times, physics, props;
    dirichlet_bcs = dirichlet_bcs,
    contact_pairs = contact_pairs,
    contact_formulation = formulation,
    contact_settings = (; max_neighbors = 8)
)
objective = Cthonios.get_objective(sim)
u, p = Cthonios.get_unknowns_and_parameters(sim)

# Solver
# The tangent predictor uses the bulk stiffness only, so it may predict an
# overlap past the barrier; the predicted increment is then halved until the
# energy is finite, and the contact search is repeated there.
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
max_penetration = isempty(active) ? 0. : -minimum(active)
top = sim.mesh.sideset_nodes["top"]

println()
println("Final state")
println("  contact energy                  = ", objective.contact_energy)
println("  active contact points           = ", length(active), " of ", length(gaps))
println("  max penetration                 = ", max_penetration)
println("  max penetration / max overlap   = ", max_penetration / max_overlap)
println("  reaction on the top edge (y)    = ", sum(objective.objective.internal_force[2, top]))
println()
show(timer)
println()
