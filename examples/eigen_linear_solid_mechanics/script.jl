using ConstitutiveModels
using Cthonios
using Gmsh

mesh_file = Base.source_dir() * "/beam_hex8.geo"
output_file = splitext(mesh_file)[1] * "-output.exo"

times = TimeStepper(0., 1., 30)

# Physics
physics = (;
    body = LinearSolidMechanics(
        ThreeDimensional(), LinearElastic()
    )
)
props = Dict(
  "body" => Dict{String, Any}(
    "density"         => 7850.0,
    "Young's modulus" => 200.0e9,
    "Poisson's ratio" => 0.3
  )
)

# Functions for BCs
func_1(x, t) = 0.0

# Boundary conditions
# dirichlet_bcs = [
#     DirichletBC("displ_x", func_1; sideset_name = "xmin")
#     DirichletBC("displ_x", func_1; sideset_name = "xmax")
#     DirichletBC("displ_y", func_1; sideset_name = "ymin")
#     DirichletBC("displ_y", func_1; sideset_name = "ymax")
#     DirichletBC("displ_z", func_1; sideset_name = "zmin")
#     DirichletBC("displ_z", func_1; sideset_name = "zmax")
# ]
dirichlet_bcs = [
    DirichletBC("displ_x", func_1; sideset_name = "xmin")
    DirichletBC("displ_y", func_1; sideset_name = "xmin")
    DirichletBC("displ_z", func_1; sideset_name = "xmin")
]

sim = SingleDomainSimulation(
    # QuasiStaticObjective,
    EigenObjective,
    mesh_file, output_file, 
    times, physics, props;
    dirichlet_bcs = dirichlet_bcs
)

# objective and solution/parameters setup
objective = Cthonios.get_objective(sim)
u, p = Cthonios.get_unknowns_and_parameters(sim)

# solver setup
timer = TimerOutput()
solver = EigenSolver(objective, u, p, 100)

Cthonios.run!(solver, objective, u, p, sim.mesh, "output.exo")

#md # # Interactive plotting
# exo = ExodusDatabase("output.e", "r")
# mesh = SimpleMesh(exo, 20)
# viz(mesh)