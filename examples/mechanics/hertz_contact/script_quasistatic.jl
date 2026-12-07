using ConstitutiveModels
using Cthonios
using LinearAlgebra
using Printf

# Plane strain Hertz contact of an elastic cylinder (radius R) on an elastic
# block, compared with the line contact solution (Johnson, Contact Mechanics,
# section 4.3). For a load P per unit thickness
#
#   a  = sqrt(4 P R / (π E*))               contact half-width
#   p0 = 2 P / (π a) = sqrt(P E* / (π R))   peak pressure
#   p(x) = p0 sqrt(1 - x² / a²)             pressure distribution
#
#   1 / E* = (1 - ν₁²) / E₁ + (1 - ν₂²) / E₂
#
# The half x >= 0 is modeled, so the contact force on the model is P / 2.
# The indentation depth of a 2D contact depends on the size of the bodies,
# so the check is on a(P) and p(x), which do not.

# file management
mesh_file = Base.source_dir() * "/hertz_cylinder.geo"
output_file = splitext(mesh_file)[1] * "-output.exo"

# geometry, matching hertz_cylinder.geo
R = 1.0

# Materials: linear elasticity, as in Hertz theory
E, ν = 1.0, 0.3
E_star = 1. / (2. * (1. - ν^2) / E)
material = Dict{String, Any}(
    "density"         => 1.,
    "Young's modulus" => E,
    "Poisson's ratio" => ν
)
physics = (;
    block    = SolidMechanics(PlaneStrain(), LinearElastic()),
    indenter = SolidMechanics(PlaneStrain(), LinearElastic())
)
props = Dict("block" => material, "indenter" => copy(material))

# Loading: the indenter's top edge moves down by δ
n_steps = 10
δ = 0.03
times = TimeStepper(0., 1., n_steps)

fixed(x, t) = 0.
pushed(x, t) = -δ * t
dirichlet_bcs = [
    DirichletBC("displ_x", fixed;  sideset_name = "block_bottom"),
    DirichletBC("displ_y", fixed;  sideset_name = "block_bottom"),
    DirichletBC("displ_x", fixed;  sideset_name = "block_symmetry"),
    DirichletBC("displ_x", fixed;  sideset_name = "indenter_symmetry"),
    DirichletBC("displ_x", fixed;  sideset_name = "indenter_top"),
    DirichletBC("displ_y", pushed; sideset_name = "indenter_top")
]

# Contact: the flat block surface is the primary surface and the pressure is
# integrated over the indenter's arc. The penetration is about p0 / κ, well
# below the element size at the contact. A penalty much larger than about
# 5 E / h_min makes the trust region solver struggle on the first step.
penalty = 1.e3
contact_pairs = [ContactPair("block_top", "indenter_arc")]

sim = SingleDomainSimulation(
    QuasiStaticObjective,
    mesh_file, output_file,
    times, physics, props;
    dirichlet_bcs = dirichlet_bcs,
    contact_pairs = contact_pairs,
    contact_formulation = PenaltyContact(penalty)
)
objective = Cthonios.get_objective(sim)
u, p = Cthonios.get_unknowns_and_parameters(sim)

timer = TimerOutput()
preconditioner = CholeskyPreconditioner(objective, u, p, timer)
predictor = NoPredictor(objective, u, p)
nonlinear_solver = TrustRegionSolver(objective, u, p, timer)
solver = ImplicitSolver(nonlinear_solver, preconditioner, predictor; timer = timer)

# Nodal contact pressure on the indenter: contact force over tributary length
# (side nodes are stored flattened, one side after another)
n_sides = length(sim.mesh.sideset_sides["indenter_arc"])
arc_sides = reshape(vec(sim.mesh.sideset_side_nodes["indenter_arc"]), :, n_sides)
arc_nodes = unique(vec(arc_sides))
tributary = Dict(n => 0. for n in arc_nodes)
for side in eachcol(arc_sides)
    L = norm(p.coords[:, side[1]] - p.coords[:, side[end]])
    for n in side
        tributary[n] += L / length(side)
    end
end

function contact_state(objective, p)
    F = objective.contact_force
    P = -2. * sum(F[2, n] for n in arc_nodes)
    x = [p.coords[1, n] + p.field[1, n] for n in arc_nodes]
    pressure = [norm(F[:, n]) / tributary[n] for n in arc_nodes]
    order = sortperm(x)
    return P, x[order], pressure[order]
end

# Least squares fit of p² = p0² (1 - x² / a²) over the loaded nodes, leaving
# out the outermost one, which is only partly in contact
function hertz_fit(x, pressure)
    loaded = findall(>(0.), pressure)
    loaded = loaded[1:end - 1]
    A = hcat(ones(length(loaded)), x[loaded] .^ 2)
    c = A \ (pressure[loaded] .^ 2)
    return sqrt(-c[1] / c[2]), sqrt(c[1])
end

hertz_a(P) = sqrt(4. * P * R / (π * E_star))
hertz_p0(P) = 2. * P / (π * hertz_a(P))

# Load steps, recording the Hertz quantities after each one
output_settings = Cthonios.OutputSettings(cauchy_stress = true)
pp = Cthonios.initialize_postprocessor(sim.mesh, output_file, objective, output_settings)
Cthonios.FES.initialize!(objective, u, p)
Cthonios.postprocess!(pp, output_settings, 2, objective, u, p)
history = []
try
    for n in 1:n_steps
        Cthonios.step!(solver, objective, u, p; verbose = false)
        Cthonios.postprocess!(pp, output_settings, n + 2, objective, u, p)
        P, x, pressure = contact_state(objective, p)
        a_fit, p0_fit = hertz_fit(x, pressure)
        push!(history, (; t = Cthonios.FEC.current_time(p.times), P, a_fit, p0_fit, n_loaded = count(>(0.), pressure)))
    end
finally
    close(pp)
end

println()
println("Hertz line contact, E* = $(round(E_star; sigdigits = 4)), R = $R")
@printf("%6s %11s %10s %10s %8s %10s %10s %8s %8s\n",
        "t", "P", "a Hertz", "a model", "error", "p0 Hertz", "p0 model", "error", "nodes")
for h in history
    a_H, p0_H = hertz_a(h.P), hertz_p0(h.P)
    @printf("%6.2f %11.4e %10.4e %10.4e %7.2f%% %10.4e %10.4e %7.2f%% %8d\n",
            h.t, h.P, a_H, h.a_fit, 100 * (h.a_fit / a_H - 1),
            p0_H, h.p0_fit, 100 * (h.p0_fit / p0_H - 1), h.n_loaded)
end

# Final pressure distribution against Hertz at the same load
P, x, pressure = contact_state(objective, p)
a_H, p0_H = hertz_a(P), hertz_p0(P)
println()
println("Pressure distribution at P = $(round(P; sigdigits = 4))")
@printf("%10s %12s %12s\n", "x / a", "p / p0 Hertz", "p / p0 model")
for (xi, pi) in zip(x, pressure)
    xi > 1.25 * a_H && break
    @printf("%10.3f %12.4f %12.4f\n", xi / a_H, sqrt(max(0., 1. - (xi / a_H)^2)), pi / p0_H)
end
println()
show(timer)
println()
