# # Column buckling
#
# A slender column with clamped ends is shortened by a third of its length. It
# first compresses, then buckles sideways and folds, in three dimensions and
# with finite deformations throughout.
#
# ![Buckling column coloured by lateral displacement](column_buckle.gif)
#
# Buckling is a good test of a solver. The stiffness is indefinite near the
# critical load, where Newton's method may converge to the unstable straight
# column or not at all. The trust region solver follows directions of negative
# curvature downhill, to a configuration that is stable.
#
# This example also shows how to step through time by hand, to record a
# load-displacement curve as the simulation runs.
#
# ## Problem description

using ConstitutiveModels
using Cthonios
using Logging

mesh_file = joinpath(pkgdir(Cthonios), "examples", "mechanics", "column_buckle", "mesh.g")
output_file = joinpath(mktempdir(), "column_buckle.exo")

n_steps = 50
times = TimeStepper(0., 1., n_steps)

physics = (;
    block_1 = SolidMechanics(ThreeDimensional(), Hyperelastic(NeoHookean()))
)
κ, μ = 10., 1.
props = Dict(
    "block_1" => Dict{String, Any}(
        "density"       => 1.,
        "bulk modulus"  => κ,
        "shear modulus" => μ
    )
)
nothing #hide

# The straight column remains an equilibrium beyond the critical load. On a
# perfectly symmetric mesh the gradient has no lateral component at all, and
# only round-off would decide when, or whether, the column leaves it. A lateral
# offset of the top end by up to ``10^{-3}``, 1 % of the width, makes the result
# reproducible.

fixed(x, t) = 0.
offset(x, t) = 1.e-3 * t
shortened(x, t) = -0.5 * t

dirichlet_bcs = [
    DirichletBC("displ_x", fixed; sideset_name = "sset_y_negative"),
    DirichletBC("displ_y", fixed; sideset_name = "sset_y_negative"),
    DirichletBC("displ_z", fixed; sideset_name = "sset_y_negative"),
    DirichletBC("displ_x", offset; sideset_name = "sset_y_positive"),
    DirichletBC("displ_y", shortened; sideset_name = "sset_y_positive"),
    DirichletBC("displ_z", fixed; sideset_name = "sset_y_positive")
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
# The first buckled step ends far from where it started, so an extrapolation of
# the previous step does not help and the predictor is turned off.

timer = TimerOutput()
preconditioner = CholeskyPreconditioner(objective, u, p, timer)
predictor = NoPredictor(objective, u, p)
nonlinear_solver = TrustRegionSolver(objective, u, p, timer; max_trust_iters = 500, verbose = false)
solver = ImplicitSolver(nonlinear_solver, preconditioner, predictor; timer = timer)
nothing #hide

# ## Stepping by hand
#
# [`Cthonios.run!`](@ref) is a loop over `Cthonios.step!`. Writing the loop
# yourself gives access to the state between steps. After a step `p.field`
# holds the full displacement field and `objective.internal_force` the nodal
# forces, whose sum over a loaded face is the reaction.

top = unique(sim.mesh.sideset_nodes["sset_y_positive"])
displacements = [Matrix(p.field)]
load = [0.]

with_logger(NullLogger()) do
    initialize!(objective, u, p)
    for _ in 1:n_steps
        Cthonios.step!(solver, objective, u, p; verbose = false)
        push!(displacements, Matrix(p.field))
        push!(load, -sum(objective.internal_force[2, top]))
    end
end

# ## Results

include(joinpath(pkgdir(Cthonios), "docs", "plotting.jl"))

lateral = [abs.(U[1, :]) for U in displacements]
animate(
    "column_buckle.gif", sim.mesh, displacements, lateral;
    label = "Lateral displacement", size = (560, 640)
)

# Euler's critical load for a column with clamped ends, length ``L`` and a square
# cross section of width ``b`` is
#
# ```math
# P_{cr} = \frac{4 \pi^2 E I}{L^2}, \qquad I = \frac{b^4}{12}, \qquad E = \frac{9 \kappa \mu}{3 \kappa + \mu}
# ```

L, b = 1.5, 0.1
E = 9 * κ * μ / (3 * κ + μ)
P_cr = 4 * π^2 * E * (b^4 / 12) / L^2

plot_curve(
    range(0., 0.5; length = n_steps + 1), load;
    xlabel = "Shortening", ylabel = "Load",
    reference = P_cr, reference_label = "Euler load"
)

# The column buckles about 12 % above Euler's load. Four linear elements across
# the width are somewhat too stiff in bending.
