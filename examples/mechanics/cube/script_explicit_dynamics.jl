using ConstitutiveModels
using Cthonios
using FiniteElementContainers

# file management
mesh_file = Base.source_dir() * "/cube.g"
output_file = splitext(mesh_file)[1] * "-output.exo"

# Times
times = TimeStepper(0., 1., 11)

# Physics
physics = (;
    cube = SolidMechanics(
        ThreeDimensional(), Hyperelastic(NeoHookean())
    )
)
props = Dict(
    "cube" => Dict{String, Any}(
        "density"         => 1.,
        "Young's modulus" => 1.,
        "Poisson's ratio" => 0.45
    )
)

# Boundary Conditions
func(_) = 1.0

vel_ics = InitialCondition[
    InitialCondition("displ_z", func; block_name = "cube")
]

# Simulation
sim = SingleDomainSimulation(
    ExplicitDynamicsObjective,
    mesh_file, output_file, 
    times, physics, props
)
objective = Cthonios.get_objective(sim)
u, p = Cthonios.get_unknowns_and_parameters(sim)
vel_ics = InitialConditions(sim.mesh, Cthonios.assembler(objective).dof, vel_ics)

solver = ExplicitSolver(objective, u, p)
Cthonios.run!(
    solver, objective, u, p, sim.mesh, output_file;
    initialize_settings = (; CFL = 0.1, vel_ics = vel_ics)
)
