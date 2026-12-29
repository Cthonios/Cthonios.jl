using ConstitutiveModels
using Cthonios
using FiniteElementContainers

# file management
mesh_file = Base.source_dir() * "/mesh/hole_array.exo"
output_file = splitext(mesh_file)[1] * "-output.exo"
eigen_output_file = splitext(mesh_file)[1] * "-eigen-output.exo"

# Times
times = TimeStepper(0., 1., 40)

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
        "Poisson's ratio" => 0.45
    )
)

# Boundary Conditions
func_1(x, t) = -0.0 * t
func_2(x, t) = 0.0

dirichlet_bcs = [
    DirichletBC("displ_x", func_2; sideset_name = "yminus_sideset"),
    DirichletBC("displ_y", func_2; sideset_name = "yminus_sideset"),
    DirichletBC("displ_x", func_2; sideset_name = "yplus_sideset"),
    DirichletBC("displ_y", func_1; sideset_name = "yplus_sideset")
]

# Preload
sim = SingleDomainSimulation(
    QuasiStaticObjective,
    mesh_file, output_file,
    times, physics, props;
    dirichlet_bcs=dirichlet_bcs
)
objective = Cthonios.get_objective(sim)
u, p = Cthonios.get_unknowns_and_parameters(sim)

solver = ImplicitSolver(
    TrustRegionSolver(objective, u, p),
    CholeskyPreconditioner(objective, u, p),
    TangentPredictor(objective, u, p)
)
Cthonios.run!(solver, objective, u, p, sim.mesh, output_file)

# Frequencies about the loaded state
objective = EigenObjective(Cthonios.assembler(objective))
solver = EigenSolver(objective, u, p, 10)
Cthonios.run!(solver, objective, u, p, sim.mesh, eigen_output_file)
