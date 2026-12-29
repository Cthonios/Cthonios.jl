using ConstitutiveModels
using Cthonios

# file management
mesh_file = Base.source_dir() * "/mesh/hole_array.exo"
output_file = splitext(mesh_file)[1] * "-output.exo"

# Times
times = TimeStepper(0., 1., 20)

# Physics
physics = (;
    Block1 = SolidMechanics(
        PlaneStrain(), Hyperelastic(NeoHookean())
    )
)
props = Dict(
    "Block1" => Dict{String, Any}(
        "density"       => 1.,
        "bulk modulus"  => 1000.,
        "shear modulus" => 1.
    )
)

# Boundary Conditions
func_1(x, t) = 0.0
func_2(x, t) = @SVector [0., -0.025 * t]

dirichlet_bcs = [
    DirichletBC("displ_x", func_1; sideset_name = "yminus_sideset"),
    DirichletBC("displ_y", func_1; sideset_name = "yminus_sideset")
]
neumann_bcs = [
    NeumannBC("displ", func_2, "yplus_sideset")
]

# Simulation
sim = SingleDomainSimulation(
    QuasiStaticObjective,
    mesh_file, output_file,
    times, physics, props;
    dirichlet_bcs=dirichlet_bcs,
    neumann_bcs=neumann_bcs
)
objective = Cthonios.get_objective(sim)
u, p = Cthonios.get_unknowns_and_parameters(sim)

solver = ImplicitSolver(
    TrustRegionSolver(objective, u, p),
    CholeskyPreconditioner(objective, u, p),
    TangentPredictor(objective, u, p)
)
Cthonios.run!(solver, objective, u, p, sim.mesh, output_file)
