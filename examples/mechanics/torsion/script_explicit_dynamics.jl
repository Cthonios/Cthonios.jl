using ConstitutiveModels
using Cthonios
using FiniteElementContainers

# file management
mesh_file = Base.source_dir() * "/torsion.g"
output_file = splitext(mesh_file)[1] * "-output.exo"

# Times
times = TimeStepper(0., 1.e-3, 11)

# Physics
physics = (;
    torsion = SolidMechanics(
        ThreeDimensional(), Hyperelastic(NeoHookean())
    )
)
props = Dict(
    "torsion" => Dict{String, Any}(
        "density"         => 1.e3,
        "Young's modulus" => 1.e9,
        "Poisson's ratio" => 0.25
    )
)

# Boundary Conditions
a = 8000
func_x(x) = -a * x[2] * x[3]
func_y(x) = a * x[1] * x[3]
func_z(x) = 0.0

vel_ics = InitialCondition[
    InitialCondition("displ_x", func_x; block_name = "torsion")
    InitialCondition("displ_y", func_y; block_name = "torsion")
    InitialCondition("displ_z", func_z; block_name = "torsion")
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
