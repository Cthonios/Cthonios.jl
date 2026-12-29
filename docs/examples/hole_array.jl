# # Hole array
#
# A soft elastomer sheet with a square array of holes is compressed between two
# rigid grips. Beyond a critical strain the ligaments between the holes buckle
# together and the circular holes collapse into alternating ellipses, the
# pattern transformation behind many mechanical metamaterials.
#
# ![Compressed hole array coloured by Mises stress](hole_array.gif)
#
# This example introduces the usual workflow: describe the problem, let
# [`Cthonios.run!`](@ref) step through time and write an Exodus file, then read
# the file back for plotting.
#
# ## Problem description

using ConstitutiveModels
using Cthonios
using Logging

mesh_file = joinpath(pkgdir(Cthonios), "examples", "mechanics", "hole_array", "mesh", "hole_array.exo")
output_file = joinpath(mktempdir(), "hole_array.exo")

times = TimeStepper(0., 1., 40)
nothing #hide

# Physics and properties are keyed by the name of the element block they apply
# to. The nearly incompressible Neo-Hookean model comes from
# [ConstitutiveModels.jl](https://cthonios.github.io/ConstitutiveModels.jl/dev/modules/hyperelasticity/neohookean/).

physics = (;
    Block1 = SolidMechanics(PlaneStrain(), Hyperelastic(NeoHookean()))
)
props = Dict(
    "Block1" => Dict{String, Any}(
        "density"         => 1.,
        "Young's modulus" => 1.,
        "Poisson's ratio" => 0.48
    )
)
nothing #hide

# The bottom edge is clamped and the top edge is pushed down by 7.5, about 15 %
# of the height of the sheet.

fixed(x, t) = 0.
pushed(x, t) = -7.5 * t

dirichlet_bcs = [
    DirichletBC("displ_x", fixed; sideset_name = "yminus_sideset"),
    DirichletBC("displ_y", fixed; sideset_name = "yminus_sideset"),
    DirichletBC("displ_x", fixed; sideset_name = "yplus_sideset"),
    DirichletBC("displ_y", pushed; sideset_name = "yplus_sideset")
]

sim = SingleDomainSimulation(
    QuasiStaticObjective,
    mesh_file, output_file,
    times, physics, props;
    dirichlet_bcs = dirichlet_bcs
)
objective = Cthonios.get_objective(sim)
u, p = Cthonios.get_unknowns_and_parameters(sim)
nothing #hide

# ## Solver
#
# Every load step minimizes the potential energy with a trust region solver, see
# [Mechanics as minimization](../theory/minimization.md). The Cholesky factor of
# the stiffness preconditions the inner conjugate gradient iterations, and the
# tangent predictor extrapolates the boundary motion to a better starting point.

timer = TimerOutput()
preconditioner = CholeskyPreconditioner(objective, u, p, timer)
predictor = TangentPredictor(objective, u, p, Val{:gmres}(), timer)
nonlinear_solver = TrustRegionSolver(objective, u, p, timer; verbose = false)
solver = ImplicitSolver(nonlinear_solver, preconditioner, predictor; timer = timer)
nothing #hide

# The solver logs every step. A `NullLogger` silences it; leave it out to follow
# the iterations.

with_logger(NullLogger()) do
    Cthonios.run!(
        solver, objective, u, p, sim.mesh, output_file;
        output_settings = Cthonios.OutputSettings(cauchy_stress = true),
        verbose = false
    )
end

# ## Results
#
# The file can be opened in ParaView, or read with
# [Exodus.jl](https://github.com/cmhamel/Exodus.jl). The helpers used here are
# in [`docs/plotting.jl`](https://github.com/Cthonios/Cthonios.jl/blob/main/docs/plotting.jl).

include(joinpath(pkgdir(Cthonios), "docs", "plotting.jl"))

displacements = read_displacements(output_file, 2)
mises = read_mises_stress(output_file)
animate(
    "hole_array.gif", sim.mesh, displacements, mises;
    label = "Mises stress / E", colorrange = (0., 0.3)
)

# The animation at the top of this page is the result. Stress concentrates in
# the ligaments that act as hinges, while the material between them mostly
# rotates.
#
# ## Things to try
#
# - Replace the material with `FeFv()` for a viscoelastic sheet that relaxes
#   while the grips are held, as in `examples/mechanics/hole_array/script_quasistatic.jl`.
# - Use an [`EigenObjective`](@ref Cthonios.EigenObjective) at the deformed state to see how compression
#   changes the natural frequencies, as the same script does.
