```@meta
CurrentModule = Cthonios
```

# Cthonios

**C**ontinuum **TH**ermodynamic **O**ptimization-based **N**umerical **I**mplementations **O**f **S**olid mechanics.

Cthonios solves problems in nonlinear solid mechanics by minimizing an energy
instead of finding the root of a residual. That makes it well suited to problems
where Newton's method struggles: buckling, contact, fracture and other
instabilities. It is written in Julia and largely inspired by the Python package
[OptimiSM](https://github.com/sandialabs/optimism).

| | |
|:---:|:---:|
| [![Hole array](generated/hole_array.gif)](generated/hole_array.md) | [![Buckling column](generated/column_buckle.gif)](generated/column_buckle.md) |
| [Hole array](generated/hole_array.md) | [Column buckling](generated/column_buckle.md) |
| [![Crushed frame](generated/self_contact_frame.gif)](generated/self_contact_frame.md) | [![Phase field fracture](generated/phase_field_fracture.gif)](generated/phase_field_fracture.md) |
| [Self-contact](generated/self_contact_frame.md) | [Phase field fracture](generated/phase_field_fracture.md) |

## Installation

Cthonios needs Julia 1.12 or newer.

```julia
using Pkg
Pkg.add("Cthonios")
```

## Where to go next

- [Getting started](getting_started.md) solves a first problem and explains the parts of a script.
- The examples are complete problems, solved each time this documentation is built.
- The theory pages derive what is solved: [energy minimization](theory/minimization.md),
  [contact](theory/contact.md), [phase field fracture](theory/phase_field.md) and [dynamics](theory/dynamics.md).
- The manual describes the options of each part of a simulation.

## The packages underneath

Cthonios builds on other packages of the [Cthonios organization](https://github.com/Cthonios).
Their documentation covers the topics that these pages only touch on.

| Package | Provides | Documentation |
|:---|:---|:---|
| ReferenceFiniteElements.jl | Shape functions and quadrature on reference elements | [Quick start](https://cthonios.github.io/ReferenceFiniteElements.jl/dev/quick_start/), [element types](https://cthonios.github.io/ReferenceFiniteElements.jl/dev/element_types/) |
| FiniteElementContainers.jl | Meshes, function spaces, boundary conditions, assembly, GPU support | [Getting started](https://cthonios.github.io/FiniteElementContainers.jl/dev/getting_started/), [solid mechanics tutorial](https://cthonios.github.io/FiniteElementContainers.jl/dev/tutorials/5_solid_mechanics/) |
| ConstitutiveModels.jl | Material models: energies, stresses, tangents and state updates | [Home](https://cthonios.github.io/ConstitutiveModels.jl/dev/), [notation](https://cthonios.github.io/ConstitutiveModels.jl/dev/notation/) |
