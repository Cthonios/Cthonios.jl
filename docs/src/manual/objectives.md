```@meta
CurrentModule = Cthonios
```

# Objectives

An objective is the function that a solver minimizes. It provides a value, a
gradient, a Hessian and Hessian vector products.

| Objective | Problem | Solver |
|:---|:---|:---|
| [`QuasiStaticObjective`](@ref) | Equilibrium under slowly varying loads | `ImplicitSolver` |
| [`ImplicitDynamicsObjective`](@ref) | Newmark time integration | `ImplicitSolver` |
| [`ExplicitDynamicsObjective`](@ref) | Central differences | `ExplicitSolver` |
| [`EigenObjective`](@ref) | Natural frequencies and modes | `EigenSolver` |
| [`HeatConductionObjective`](@ref) | Heat conduction, not exported | `ImplicitSolver` with `NewtonSolver` |

These are the first argument of `SingleDomainSimulation`. The
following ones wrap a `QuasiStaticObjective`.

| Objective | Adds | Solver |
|:---|:---|:---|
| [`ContactObjective`](@ref) | Penalty or barrier contact, created by the `contact_pairs` keyword | `ImplicitSolver` |
| [`ConstrainedObjective`](@ref) | Inequality constraints such as `ContactConstraint` and `RigidPlaneConstraint` | `AugmentedLagrangeSolver` |
| [`BoundConstrainedObjective`](@ref) | Bounds on one field, e.g. the phase of a crack | `BoundConstrainedSolver` |

## Assembled or matrix-free products

By default a Hessian vector product evaluates the material tangent at every quadrature
point. With

```julia
objective_settings = (; assembled_hvp = true)
```

the `QuasiStaticObjective` assembles the stiffness once per linearization and multiplies
with that. The results are the same. It is faster when the linear solves take more than a few
iterations and the matrix fits in memory.
