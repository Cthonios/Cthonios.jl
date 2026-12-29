```@meta
CurrentModule = Cthonios
```

# Getting started

This page stretches a cube of rubber-like material and compares the result with
the exact solution. Every Cthonios script has the same parts.

## Times, physics and properties

```@example cube
using ConstitutiveModels
using Cthonios
using Logging

mesh_file = joinpath(pkgdir(Cthonios), "examples", "mechanics", "cube", "cube.g")
output_file = joinpath(mktempdir(), "cube.exo")

times = TimeStepper(0., 1., 5)

physics = (;
    cube = SolidMechanics(ThreeDimensional(), Hyperelastic(NeoHookean()))
)
κ, μ = 10., 1.
props = Dict(
    "cube" => Dict{String, Any}(
        "density"       => 1.,
        "bulk modulus"  => κ,
        "shear modulus" => μ
    )
)
nothing # hide
```

`TimeStepper` takes the start time, the end time and the number of steps. In a
quasi-static problem time only orders the loads.

`physics` and `props` are keyed by the names of the element blocks of the mesh,
here a single block called `cube`.

## Boundary conditions

A Dirichlet condition prescribes one component of the displacement on a sideset,
nodeset or block as a function of the position and time. Pulling one face in ``x``
while the whole block is held in ``y`` and ``z`` gives uniaxial strain.

```@example cube
fixed(x, t) = 0.
pulled(x, t) = 0.5 * t

dirichlet_bcs = [
    DirichletBC("displ_x", fixed; sideset_name = "ssx-"),
    DirichletBC("displ_x", pulled; sideset_name = "ssx+"),
    DirichletBC("displ_y", fixed; block_name = "cube"),
    DirichletBC("displ_z", fixed; block_name = "cube")
]
nothing # hide
```

## Simulation

The first argument of `SingleDomainSimulation` is the kind of problem to solve.

```@example cube
sim = SingleDomainSimulation(
    QuasiStaticObjective,
    mesh_file, output_file,
    times, physics, props;
    dirichlet_bcs = dirichlet_bcs
)
objective = Cthonios.get_objective(sim)
u, p = Cthonios.get_unknowns_and_parameters(sim)
length(u)
```

`u` holds the unknown displacements, those without a Dirichlet condition. `p`
holds everything else that the energy depends on: coordinates, properties, state
variables, boundary conditions and the full displacement field `p.field`.

## Solver

```@example cube
timer = TimerOutput()
preconditioner = CholeskyPreconditioner(objective, u, p, timer)
predictor = NoPredictor(objective, u, p)
nonlinear_solver = TrustRegionSolver(objective, u, p, timer; verbose = false)
solver = ImplicitSolver(nonlinear_solver, preconditioner, predictor; timer = timer)

with_logger(NullLogger()) do # leave this out to see the progress of the solver
    Cthonios.run!(solver, objective, u, p, sim.mesh, output_file; verbose = false)
end
nothing # hide
```

`run!` steps through time and writes the displacement of each step to an
Exodus file for [ParaView](https://www.paraview.org).

## Checking the result

At a stretch ``\lambda`` in uniaxial strain, the
[Neo-Hookean](https://cthonios.github.io/ConstitutiveModels.jl/dev/modules/hyperelasticity/neohookean/)
model has the stress

```math
P_{11} = \frac{\kappa}{2}\left(\lambda - \frac{1}{\lambda}\right)
  + \frac{2 \mu}{3} \lambda^{-5/3} \left(\lambda^2 - 1\right)
```

The cube has unit sides, so this is also the reaction on the pulled face. A
sideset lists a node once for each face it belongs to, hence the `unique`.

```@example cube
face = unique(sim.mesh.sideset_nodes["ssx+"])
reaction = sum(objective.internal_force[1, face])

λ = 1.5
exact = κ / 2 * (λ - 1 / λ) + 2 * μ / 3 * λ^(-5 / 3) * (λ^2 - 1)

(; reaction, exact)
```

## Next steps

The [hole array](generated/hole_array.md) applies the same recipe to a problem
with instabilities, and shows how to plot the output.
