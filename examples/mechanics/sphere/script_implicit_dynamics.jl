using ConstitutiveModels
using Cthonios
using FiniteElementContainers

# file management
mesh_file = Base.source_dir() * "/sphere.g"
output_file = splitext(mesh_file)[1] * "-output.exo"

# Times
times = TimeStepper(0., 1., 125)

# Physics
physics = (;
    sphere = SolidMechanics(
        ThreeDimensional(), Hyperelastic(NeoHookean())
    )
)
props = Dict(
    "sphere" => Dict{String, Any}(
        "density"         => 1.e3,
        "Young's modulus" => 1.e4,
        "Poisson's ratio" => 0.33
    )
)

# Boundary Conditions
a = 10
func_x(x) = -a * x[2] * x[3]
func_y(x) = a * x[1] * x[3]
func_z(x) = 0.0

vel_ics = InitialCondition[
    InitialCondition("displ_x", func_x; nodeset_name = "sphere_surf")
    InitialCondition("displ_y", func_y; nodeset_name = "sphere_surf")
    InitialCondition("displ_z", func_z; nodeset_name = "sphere_surf")
]

# Simulation
sim = SingleDomainSimulation(
    ImplicitDynamicsObjective,
    mesh_file, output_file, 
    times, physics, props
)
objective = Cthonios.get_objective(sim)
u, p = Cthonios.get_unknowns_and_parameters(sim)
vel_ics = InitialConditions(sim.mesh, Cthonios.assembler(objective).dof, vel_ics)

solver = ImplicitSolver(
    TrustRegionSolver(objective, u, p),
    CholeskyPreconditioner(objective, u, p),
    NoPredictor(objective, u, p)
)
Cthonios.run!(
    solver, objective, u, p, sim.mesh, output_file;
    initialize_settings = (; vel_ics = vel_ics)
)
