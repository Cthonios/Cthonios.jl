using ConstitutiveModels
using Cthonios
using LinearAlgebra
using Printf

# Plane strain Hertz contact of an elastic cylinder (radius R) on a rigid
# plane, with the non-penetration constraint enforced by an augmented
# Lagrangian. For a load P per unit thickness (Johnson, Contact Mechanics,
# section 4.3)
#
#   a  = sqrt(4 P R / (π E*))    contact half-width
#   p0 = 2 P / (π a)             peak pressure
#   p(x) = p0 sqrt(1 - x² / a²)  pressure distribution
#
# with E* = E / (1 - ν²) for a rigid plane. The half x >= 0 is modeled, so the
# contact force on the model is P / 2.
#
# Each node of the arc has the constraint c = y ≥ 0 (its height above the
# plane), and its Lagrange multiplier is the nodal contact force.

# file management
mesh_file = Base.source_dir() * "/quarter_disk.geo"
output_file = splitext(mesh_file)[1] * "-output.exo"

# geometry, matching quarter_disk.geo
R = 1.0

# Materials: linear elasticity, as in Hertz theory
E, ν = 1.0, 0.3
E_star = E / (1. - ν^2)
physics = (;
    disk = SolidMechanics(PlaneStrain(), LinearElastic())
)
props = Dict(
    "disk" => Dict{String, Any}(
        "density"         => 1.,
        "Young's modulus" => E,
        "Poisson's ratio" => ν
    )
)

# Loading: the top edge moves down by δ
n_steps = 10
δ = 0.02
times = TimeStepper(0., 1., n_steps)

fixed(x, t) = 0.
pushed(x, t) = -δ * t
dirichlet_bcs = [
    DirichletBC("displ_x", fixed;  sideset_name = "symmetry"),
    DirichletBC("displ_x", fixed;  sideset_name = "top"),
    DirichletBC("displ_y", pushed; sideset_name = "top")
]

sim = SingleDomainSimulation(
    QuasiStaticObjective,
    mesh_file, output_file,
    times, physics, props;
    dirichlet_bcs = dirichlet_bcs
)
u, p = Cthonios.get_unknowns_and_parameters(sim)

# Constrained objective: the arc stays above the plane y = 0
constraint = RigidPlaneConstraint(sim.mesh, "arc", [0., 0.], [0., 1.])
objective = ConstrainedObjective(Cthonios.get_objective(sim), constraint, u, p; penalty = 4.)

# Solver: the tangent predictor plays the role of OptimiSM's warm start
timer = TimerOutput()
preconditioner = CholeskyPreconditioner(objective, u, p, timer)
predictor = TangentPredictor(objective, u, p, Val{:gmres}(), timer)
nonlinear_solver = AugmentedLagrangeSolver(
    objective, u, p, timer;
    tol = 1.e-8,
    subproblem_settings = (; verbose = false)
)
solver = ImplicitSolver(nonlinear_solver, preconditioner, predictor; timer = timer)

# Nodal contact pressure: multiplier over tributary length, in the order of
# the constraint (side nodes are stored flattened, one side after another)
constrained_nodes = constraint.dofs[2] .÷ 2
n_sides = length(sim.mesh.sideset_sides["arc"])
arc_sides = reshape(vec(sim.mesh.sideset_side_nodes["arc"]), :, n_sides)
tributary = Dict(n => 0. for n in constrained_nodes)
for side in eachcol(arc_sides)
    L = norm(p.coords[:, side[1]] - p.coords[:, side[end]])
    for n in side
        tributary[n] += L / length(side)
    end
end

function contact_state(objective, p)
    λ = objective.multipliers
    P = 2. * sum(λ)
    x = [p.coords[1, n] + p.field[1, n] for n in constrained_nodes]
    pressure = [λ[i] / tributary[n] for (i, n) in enumerate(constrained_nodes)]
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
        push!(history, (;
            t = Cthonios.FEC.current_time(p.times), P, a_fit, p0_fit,
            n_loaded = count(>(0.), pressure),
            min_c = minimum(objective.constraint_values)
        ))
    end
finally
    close(pp)
end

println()
println("Hertz line contact on a rigid plane, E* = $(round(E_star; sigdigits = 4)), R = $R")
@printf("%6s %11s %10s %10s %8s %10s %10s %8s %6s %11s\n",
        "t", "P", "a Hertz", "a model", "error", "p0 Hertz", "p0 model", "error", "nodes", "min c")
for h in history
    a_H, p0_H = hertz_a(h.P), hertz_p0(h.P)
    @printf("%6.2f %11.4e %10.4e %10.4e %7.2f%% %10.4e %10.4e %7.2f%% %6d %11.3e\n",
            h.t, h.P, a_H, h.a_fit, 100 * (h.a_fit - a_H) / a_H,
            p0_H, h.p0_fit, 100 * (h.p0_fit - p0_H) / p0_H, h.n_loaded, h.min_c)
end
println()
show(timer)
println()
