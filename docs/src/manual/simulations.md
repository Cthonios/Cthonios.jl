```@meta
CurrentModule = Cthonios
```

# Simulations

A simulation collects the mesh, the physics and the loads. Its constructor is

```julia
sim = SingleDomainSimulation(
    objective_type,          # what to solve, e.g. QuasiStaticObjective
    mesh_file, output_file,
    times, physics, props;
    dirichlet_bcs = DirichletBC[],
    neumann_bcs = NeumannBC[],
    contact_pairs = ContactPair[],
    contact_formulation = nothing,
    contact_friction = nothing,
    contact_settings = (;),
    objective_settings = (;)
)
objective = Cthonios.get_objective(sim)
u, p = Cthonios.get_unknowns_and_parameters(sim)
```

## Meshes

The format follows from the file extension. Exodus files (`.g`, `.e`, `.exo`) and Gmsh
geometries (`.geo`), which are meshed on the fly, are the most common. The names
of blocks, sidesets and nodesets, or of physical groups in Gmsh, are those used in the script.
See [Meshes](https://cthonios.github.io/FiniteElementContainers.jl/dev/meshes/) in the
FiniteElementContainers documentation for all formats.

Parameters that a `.geo` file declares with `DefineConstant` can be overridden by a
second file that sets them and includes the first:

```
lc_fine = 0.02;
Include "notched_square.geo";
```

## Physics and properties

`physics` is a `NamedTuple` and `props` a `Dict` with one entry per element block.

| Physics | Fields | Material |
|:---|:---|:---|
| `SolidMechanics(formulation, model)` | `displ_x`, `displ_y`, `displ_z` | Finite deformation models, e.g. `Hyperelastic(NeoHookean())`, `FeFv()` |
| `LinearSolidMechanics(formulation, LinearElastic())` | `displ_x`, `displ_y`, `displ_z` | Small strain linear elasticity |
| `PhaseFieldSolidMechanics(PlaneStrain(), model)` | `displ_x`, `displ_y`, `phase` | `PhaseFieldThreshold()`, `PhaseFieldThresholdPlastic()` |
| `HeatConduction()` | `temperature` | Fourier's law |

The formulation is `ThreeDimensional()` or `PlaneStrain()`. The models and the names of
their properties are documented in
[ConstitutiveModels.jl](https://cthonios.github.io/ConstitutiveModels.jl/dev/). Any two
elastic constants define an isotropic material, see
[Elastic constants](https://cthonios.github.io/ConstitutiveModels.jl/dev/utils/elastic_constants/).

## Boundary conditions

```julia
DirichletBC("displ_x", (x, t) -> 0.1 * t; sideset_name = "right")
NeumannBC("displ", (x, t) -> @SVector([0., -0.1 * t]), "top")
```

A `DirichletBC` prescribes one component on a sideset, nodeset (`nodeset_name`) or block
(`block_name`). A `NeumannBC` applies to the whole field and its function returns a vector.
That vector is added to the residual, the gradient of the energy, so a traction
``\bar{\mathbf{t}}`` enters as ``-\bar{\mathbf{t}}``.
More in [Boundary conditions](https://cthonios.github.io/FiniteElementContainers.jl/dev/boundary_conditions/).

## Running

[`Cthonios.run!`](@ref) steps to the end time and writes an Exodus file:

```julia
Cthonios.run!(
    solver, objective, u, p, sim.mesh, output_file;
    output_settings = Cthonios.OutputSettings(cauchy_stress = true),
    verbose = false
)
```

`OutputSettings` selects what is written. `displacement` is on by default for
solid mechanics, `cauchy_stress` adds the stress at every
quadrature point, and `output_exodus_every = n` keeps every `n`-th step.

To look at the solution between steps, write the loop yourself:

```julia
initialize!(objective, u, p)
for n in 1:n_steps
    Cthonios.step!(solver, objective, u, p)
    # p.field and objective.internal_force are up to date here
end
```

[Column buckling](../generated/column_buckle.md) records a load-displacement curve this way.

!!! warning "Summing over a sideset"
    With FiniteElementContainers 0.19 and an Exodus mesh, `mesh.sideset_nodes[name]` lists a node once for
    every face it belongs to. Apply `unique` before summing nodal forces.

## Logging

Progress is reported through Julia's logging system. `verbose = false` in the solver and in
`run!` removes most of it, and running inside
`with_logger(NullLogger()) do ... end` from the `Logging` standard library all of it.
Showing the `timer` that was passed to the solvers tells where the time was spent.

## Input files

The application in `apps/analyze` runs quasi-static, explicit dynamic and eigenvalue analyses of an Exodus mesh from a TOML or
YAML file:

```
julia --project=apps/analyze -e 'using Pkg; Pkg.instantiate()'
cd examples/mechanics/hole_array
../../../scripts/run_cthonios quasistatic -d 2 -i quasistatic.yaml -l hole_array.log -o hole_array.exo
```

The mesh, functions, boundary conditions, materials and times are read by
[AppTools](https://cthonios.github.io/FiniteElementContainers.jl/dev/app_tools/), whose documentation lists their keys.
The application adds

| Section | Keys |
|:--|:--|
| `physics` | `kinematics` (`PlaneStrain`, `ThreeDimensional`) and `material assignment`, which gives the `blocks` and the `model` (`NeoHookean`, `Gent`) of each material |
| `solver` | `nonlinear solver`, `preconditioner` and `predictor`, each with a `type`, and `number of modes` for `eigen` |
| `time` | `CFL` for `explicit`, 0.1 by default |

- `preconditioner` is `cholesky`, `amg`, `lldl`, `jacobi` or `none`, and `predictor` is `tangent` or `none`.
- Other keys of `nonlinear solver` are settings of `TrustRegionSolver`, e.g. `max cg iters`.
- In `explicit` the initial conditions are velocities.

`make.jl` is meant to compile the application with JuliaC, but does not produce an executable yet.
