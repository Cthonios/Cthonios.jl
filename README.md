# Cthonios

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://cthonios.github.io/Cthonios.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://cthonios.github.io/Cthonios.jl/dev/)
[![Build Status](https://github.com/Cthonios/Cthonios.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/Cthonios/Cthonios.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/Cthonios/Cthonios.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/Cthonios/Cthonios.jl)
[![PkgEval](https://JuliaCI.github.io/NanosoldierReports/pkgeval_badges/C/Cthonios.svg)](https://JuliaCI.github.io/NanosoldierReports/pkgeval_badges/C/Cthonios.html)

Cthonios - Continuum THermodynamic Optimization-based Numerical Implementations Of Solid mechanics

This is a collection of tools for solving solid mechanics problems via optimization methods. This is larrgely inspired by the python package [OptimiSM](https://github.com/sandialabs/optimism).

The tools build on several other packages such as [Exodus.jl](https://github.com/cmhamel/Exodus.jl), [ReferenceFiniteElements.jl](https://github.com/Cthonios/ReferenceFiniteElements.jl), [FiniteElementContainers.jl](https://github.com/Cthonios/FiniteElementContainers.jl), and [ConstitutiveModels.jl](https://github.com/Cthonios/ConstitutiveModels.jl) to name a few of the direct dependencies developed by the [Cthonios organization](https://github.com/Cthonios).

# Table of Contents
1. [Installation](#installation)
2. [Documentation](#documentation)
3. [Example Script Solving a Forward Problem](#example-script-solving-a-forward-problem)
4. [Usage as an application](#usage-as-an-application)
5. [Contributing](#contributing)

## Installation
From the julia package manager (which can be entered by typing the "]" key after starting up julia) one can do the following
```
pkg> add Cthonios
```

Or one can use the ```Pkg``` module inside julia as follows
```julia
using Pkg
Pkg.add("Cthonios")
```

## Documentation
Documentation deployed from main branch can be found [here](https://cthonios.github.io/Cthonios.jl/dev/)

## Example Script Solving a Forward Problem
Below is an example julia script for solving a column buckling problem in 3D with a trust region solver

```julia
using ConstitutiveModels
using Cthonios

# File management
mesh_file = joinpath(pkgdir(Cthonios), "examples", "mechanics", "column_buckle", "mesh.g")
output_file = "column_buckle.exo"

times = TimeStepper(0., 1., 50)

# Physics and properties, keyed by block name
physics = (;
    block_1 = SolidMechanics(ThreeDimensional(), Hyperelastic(NeoHookean()))
)
props = Dict(
    "block_1" => Dict{String, Any}(
        "density"       => 1.0,
        "bulk modulus"  => 10.0,
        "shear modulus" => 1.0
    )
)

# Boundary conditions, with a small offset that triggers buckling
fixed(x, t) = 0.0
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

# Simulation setup
sim = SingleDomainSimulation(
    QuasiStaticObjective,
    mesh_file, output_file,
    times, physics, props;
    dirichlet_bcs = dirichlet_bcs
)
objective = Cthonios.get_objective(sim)
u, p = Cthonios.get_unknowns_and_parameters(sim)

# Solver setup
preconditioner = CholeskyPreconditioner(objective, u, p)
predictor = NoPredictor(objective, u, p)
nonlinear_solver = TrustRegionSolver(objective, u, p; max_trust_iters = 500)
solver = ImplicitSolver(nonlinear_solver, preconditioner, predictor)

Cthonios.run!(solver, objective, u, p, sim.mesh, output_file)
```

![](./assets/column-buckle-3d.gif)

More examples, including metamaterials, self-contact and fracture, are worked out in the [documentation](https://cthonios.github.io/Cthonios.jl/dev/).

![](./assets/hole-array-quasi-static.gif)

## Usage as an application
`apps/analyze` runs quasi-static, explicit dynamic and eigenvalue analyses from a TOML or YAML input file:
```
julia --project=apps/analyze -e 'using Pkg; Pkg.instantiate()'
cd examples/mechanics/hole_array
../../../scripts/run_cthonios quasistatic -d 2 -i quasistatic.yaml -l hole_array.log -o hole_array.exo
```

## Contributing
Please file issues, open PRs, open discussions, etc.