using ConstitutiveModels
using Cthonios
using FiniteElementContainers

# Mesh
mesh_file = Base.source_dir() * "/mesh/hole_array.exo"
output_file = splitext(mesh_file)[1] * "-output.exo"

# Times
times = TimeStepper(0., 1., 100)

# Physics
physics = (;
    Block1 = SolidMechanics(
        PlaneStrain(), Hyperelastic(NeoHookean())
    )
)
props = Dict(
    "Block1" => Dict{String, Any}(
        "density"         => 1.,
        "Young's modulus" => 1.,
        "Poisson's ratio" => 0.3
    )
)

# Boundary Conditions
func_1(x, t) = -1. * t
func_2(x, t) = 0.0

dirichlet_bcs = DirichletBC[
    DirichletBC("displ_x", func_2; sideset_name = "yminus_sideset"),
    DirichletBC("displ_y", func_2; sideset_name = "yminus_sideset"),
    DirichletBC("displ_x", func_2; sideset_name = "yplus_sideset"),
    DirichletBC("displ_y", func_1; sideset_name = "yplus_sideset")
]

# Simulation
sim = SingleDomainSimulation(
    ImplicitDynamicsObjective,
    mesh_file, output_file,
    times, physics, props;
    dirichlet_bcs=dirichlet_bcs
)
objective = Cthonios.get_objective(sim)
u, p = Cthonios.get_unknowns_and_parameters(sim)

solver = ImplicitSolver(
    TrustRegionSolver(objective, u, p),
    CholeskyPreconditioner(objective, u, p),
    NoPredictor(objective, u, p)
)
Cthonios.run!(solver, objective, u, p, sim.mesh, output_file)
