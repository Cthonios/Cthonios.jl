# # Self-contact in a crushed frame
#
# A square frame with slender walls is crushed to a quarter of its height. The
# side walls buckle into the hole, fold onto themselves and press against the
# top and bottom walls.
#
# ![Crushed frame coloured by Mises stress](self_contact_frame.gif)
#
# ## Problem description
#
# The mesh is a Gmsh geometry file. FiniteElementContainers meshes it when it is
# passed as the mesh file, see
# [Meshes](https://cthonios.github.io/FiniteElementContainers.jl/dev/meshes/) in its documentation.
# The side walls lean slightly into the hole, so they always buckle inward.

using ConstitutiveModels
using Cthonios
using Logging

mesh_file = joinpath(pkgdir(Cthonios), "examples", "mechanics", "self_contact_frame", "square_frame.geo")
output_file = joinpath(mktempdir(), "square_frame.exo")

times = TimeStepper(0., 1., 75)

physics = (;
    frame = SolidMechanics(PlaneStrain(), Hyperelastic(NeoHookean()))
)
props = Dict(
    "frame" => Dict{String, Any}(
        "density"         => 1.,
        "Young's modulus" => 1.,
        "Poisson's ratio" => 0.3
    )
)

fixed(x, t) = 0.
crushed(x, t) = -0.75 * t

dirichlet_bcs = [
    DirichletBC("displ_x", fixed; sideset_name = "bottom"),
    DirichletBC("displ_y", fixed; sideset_name = "bottom"),
    DirichletBC("displ_x", fixed; sideset_name = "top"),
    DirichletBC("displ_y", crushed; sideset_name = "top")
]
nothing #hide

# ## Contact
#
# Which walls will touch is not known in advance. The sideset `boundary` holds
# every edge of the frame, and pairing it with itself lets any part of it touch
# any other. A penalty of ``10^2`` allows an overlap of about the contact
# pressure over ``10^2``. The theory is in [Contact](../theory/contact.md).

contact_pairs = [ContactPair("boundary", "boundary")]

sim = SingleDomainSimulation(
    QuasiStaticObjective,
    mesh_file, output_file,
    times, physics, props;
    dirichlet_bcs = dirichlet_bcs,
    contact_pairs = contact_pairs,
    contact_formulation = PenaltyContact(1.e2),
    contact_settings = (; max_neighbors = 8)
)
objective = Cthonios.get_objective(sim)
u, p = Cthonios.get_unknowns_and_parameters(sim)
length(u) # number of unknowns

# ## Solve
#
# The objective is now a [`ContactObjective`](@ref Cthonios.ContactObjective), but the solver is set up as before.

timer = TimerOutput()
preconditioner = CholeskyPreconditioner(objective, u, p, timer)
predictor = TangentPredictor(objective, u, p, Val{:gmres}(), timer)
nonlinear_solver = TrustRegionSolver(objective, u, p, timer; verbose = false)
solver = ImplicitSolver(nonlinear_solver, preconditioner, predictor; timer = timer)

with_logger(NullLogger()) do
    Cthonios.run!(
        solver, objective, u, p, sim.mesh, output_file;
        output_settings = Cthonios.OutputSettings(cauchy_stress = true),
        verbose = false
    )
end

# ## Results

include(joinpath(pkgdir(Cthonios), "docs", "plotting.jl"))

displacements = read_displacements(output_file, 2)
mises = read_mises_stress(output_file)
animate(
    "self_contact_frame.gif", sim.mesh, displacements, mises;
    label = "Mises stress / E", colorrange = (0., 0.3)
)

# A penalty always leaves some overlap. It is worth checking that the largest
# one is small compared to the element size, here ``0.0125``.

cache = only(objective.contact_caches)
gaps = Cthonios.ContactMechanics.contact_gaps(cache, p.coords, p.field)
(;
    points_in_contact = count(<(0.), gaps),
    largest_overlap = max(0., -minimum(gaps))
)

# ## Things to try
#
# - `BarrierContact` keeps the overlap below a limit you choose, as in
#   `examples/mechanics/self_contact_frame/script_quasistatic_barrier.jl`.
# - Pass `contact_friction = CoulombFriction(μ, s_reg)` to add friction.
