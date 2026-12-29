using ConstitutiveModels
using Cthonios
using FiniteElementContainers

# Mesh
mesh_file = Base.source_dir() * "/clamped.g"
output_file = splitext(mesh_file)[1] * "-output.exo"

# Times
times = TimeStepper(0., 1.e-5, 101)

# Physics
physics = (;
    clamped = LinearSolidMechanics(
        ThreeDimensional(), LinearElastic()
    )
)
props = Dict(
    "clamped" => Dict{String, Any}(
        "density"         => 1000.0,
        "Young's modulus" => 1.0e+9,
        "Poisson's ratio" => 0.0
    )
)

# Initial conditions
a = 0.01
s = 0.02
func_1(x) = a * exp(-x[3] * x[3] / s / s / 2)

displ_ics = InitialCondition[
    InitialCondition("displ_z", func_1; block_name = "clamped")
]

# Boundary Conditions
func_2(x, t) = 0.0

dirichlet_bcs = DirichletBC[
    DirichletBC("displ_x", func_2; nodeset_name = "nsx-")
    DirichletBC("displ_x", func_2; nodeset_name = "nsx+")
    DirichletBC("displ_y", func_2; nodeset_name = "nsy-")
    DirichletBC("displ_y", func_2; nodeset_name = "nsy+")
    DirichletBC("displ_z", func_2; nodeset_name = "nsz-")
    DirichletBC("displ_z", func_2; nodeset_name = "nsz+")

]

# Simulation setup
sim = SingleDomainSimulation(
    ExplicitDynamicsObjective,
    mesh_file, output_file,
    times, physics, props;
    dirichlet_bcs=dirichlet_bcs
)
objective = Cthonios.get_objective(sim)
u, p = Cthonios.get_unknowns_and_parameters(sim)
displ_ics = InitialConditions(sim.mesh, Cthonios.assembler(objective).dof, displ_ics)

solver = ExplicitSolver(objective, u, p)
Cthonios.run!(
    solver, objective, u, p, sim.mesh, output_file;
    initialize_settings = (; CFL = 0.2, displ_ics = displ_ics)
)
