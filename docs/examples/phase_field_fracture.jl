# # Phase field fracture
#
# A square plate with an edge notch is pried open. A crack starts at the
# notch and grows across the plate. It is not tracked as a surface but
# represented by a phase field ``d``, from 0 in intact to 1 in broken material,
# that is solved for along with the displacement.
#
# ![Phase field of the cracking plate](phase_field_fracture.gif)
#
# ## Mesh
#
# The band over which the crack is smeared scales with the regularization length
# ``\ell``, and the elements along the crack path have to resolve it. To keep
# this page quick to build, the mesh is coarser and ``\ell`` larger than in
# `examples/mechanics/phase_field_notched_tension`. The parameters of its
# geometry file are declared with `DefineConstant`, so a short file that sets
# one and includes the original overrides it.

using ConstitutiveModels
using Cthonios
using Logging

geometry = joinpath(pkgdir(Cthonios), "examples", "mechanics", "phase_field_notched_tension", "notched_square.geo")
output_dir = mktempdir()
mesh_file = joinpath(output_dir, "notched_square.geo")
output_file = joinpath(output_dir, "notched_square.exo")

write(mesh_file, """
    lc_fine = 0.02;
    Include "$(escape_string(geometry))";
    """)
nothing #hide

# ## Physics
#
# `PhaseFieldThreshold` stays linear in the logarithmic strain up to a damage threshold. Its energy is
# documented in [ConstitutiveModels.jl](https://cthonios.github.io/ConstitutiveModels.jl/dev/models/phase_field/)
# and the coupled problem in [Phase field fracture](../theory/phase_field.md).

physics = (;
    block_1 = PhaseFieldSolidMechanics(PlaneStrain(), PhaseFieldThreshold())
)
props = Dict(
    "block_1" => Dict{String, Any}(
        "density"                      => 1.,
        "Young's modulus"              => 1.,
        "Poisson's ratio"              => 0.25,
        "critical energy release rate" => 0.01,
        "regularization length"        => 0.03
    )
)
nothing #hide

# The phase is a third field with its own boundary conditions. It is held at
# zero on the loaded edges, where a crack along the boundary would cost only
# half the energy of one in the interior.
#
# The opening tapers from ``\delta`` at the notched side to zero at the other.
# The crack then releases less energy the longer it gets, so it grows
# steadily. Under a uniform opening, as in the original example, it crosses the
# whole plate in one step.

n_steps = 30
δ = 0.3
fixed(x, t) = 0.
pulled(x, t) = δ * t * (1. - x[1])

dirichlet_bcs = [
    DirichletBC("displ_x", fixed; sideset_name = "bottom"),
    DirichletBC("displ_y", fixed; sideset_name = "bottom"),
    DirichletBC("displ_x", fixed; sideset_name = "top"),
    DirichletBC("displ_y", pulled; sideset_name = "top"),
    DirichletBC("phase", fixed; sideset_name = "top"),
    DirichletBC("phase", fixed; sideset_name = "bottom")
]

sim = SingleDomainSimulation(
    QuasiStaticObjective,
    mesh_file, output_file,
    TimeStepper(0., 1., n_steps), physics, props;
    dirichlet_bcs = dirichlet_bcs,
    objective_settings = (; assembled_hvp = true)
)
u, p = Cthonios.get_unknowns_and_parameters(sim)
length(u) # number of unknowns

# ## Bounds and irreversibility
#
# The phase has to stay between 0 and 1, and a crack must not heal. Wrapping the
# objective in a [`BoundConstrainedObjective`](@ref Cthonios.BoundConstrainedObjective)
# adds both conditions: the lower bound of each step is the phase at the end of
# the previous one.

mechanics = Cthonios.get_objective(sim)
objective = BoundConstrainedObjective(mechanics, u, p; field_name = "phase")
nothing #hide

# The matching solver enforces the bounds with an augmented Lagrangian, each
# iteration of which is a trust region solve. A small initial trust region keeps
# the solution from jumping between the many local minima of this nonconvex
# energy.

timer = TimerOutput()
preconditioner = CholeskyPreconditioner(objective, u, p, timer)
nonlinear_solver = BoundConstrainedSolver(
    objective, u, p, timer;
    tol = 1.e-5,
    use_second_order_update = false,
    target_constraint_decrease_factor = 1.,
    verbose = false,
    subproblem_settings = (;
        max_trust_iters = 500,
        tr_size = 0.1,
        min_tr_size = 1.e-12,
        cg_inexact_solve_ratio = 5.e-3,
        verbose = false
    )
)
solver = ImplicitSolver(nonlinear_solver, preconditioner, NoPredictor(); timer = timer)
nothing #hide

# ## Solve

top = unique(sim.mesh.sideset_nodes["top"])
fields = [Matrix(p.field)]
load = [0.]

with_logger(NullLogger()) do
    initialize!(objective, u, p)
    for _ in 1:n_steps
        Cthonios.step!(solver, objective, u, p; verbose = false)
        push!(fields, Matrix(p.field))
        push!(load, sum(mechanics.internal_force[2, top]))
    end
end

# ## Results

include(joinpath(pkgdir(Cthonios), "docs", "plotting.jl"))

phase = [U[3, :] for U in fields]
animate(
    "phase_field_fracture.gif", sim.mesh, fields, phase;
    label = "Phase d", colorrange = (0., 1.), hide_above = 0.8
)

# Elements where the phase exceeds 0.8 have lost at least 96 % of their
# stiffness. They are not drawn, so that the crack opens up.

# The load rises almost linearly until the crack starts, then falls as the crack
# grows.

plot_curve(
    range(0., δ; length = n_steps + 1), load;
    xlabel = "Largest opening δ t", ylabel = "Load"
)

# ## Things to try
#
# - Set `lc_fine = 0.01`, a regularization length of `0.02` and the solver
#   settings of the original example for a sharper crack.
# - `PhaseFieldThresholdPlastic` adds plasticity for ductile fracture, see
#   `examples/mechanics/phase_field_plastic_notched_tension`.
