using ConstitutiveModels
using Cthonios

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
func_1(x, t) = 1.0 * t
func_2(x, t) = 0.0

dirichlet_bcs = [
    DirichletBC("displ_x", func_2; sideset_name = "ssx-"),
    DirichletBC("displ_y", func_2; sideset_name = "ssy-"),
    DirichletBC("displ_z", func_2; sideset_name = "ssz-"),
    DirichletBC("displ_z", func_1; sideset_name = "ssz+")
]

# Simulation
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
