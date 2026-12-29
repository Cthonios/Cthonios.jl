# Solvers

A solver for quasi-static and implicit problems has three parts:

```julia
timer = TimerOutput()
preconditioner = CholeskyPreconditioner(objective, u, p, timer)
predictor = TangentPredictor(objective, u, p, Val{:gmres}(), timer)
nonlinear_solver = TrustRegionSolver(objective, u, p, timer)
solver = ImplicitSolver(nonlinear_solver, preconditioner, predictor; timer = timer)
```

The methods are described in [Mechanics as minimization](../theory/minimization.md).

## Trust region solver

`TrustRegionSolver` is the default choice. Its settings are keyword arguments, for example

| Setting | Default | Meaning |
|:---|:---|:---|
| `tol` | `1e-8` | Convergence tolerance for the norm of the gradient, not scaled by the load |
| `max_trust_iters` | `100` | Iterations before giving up. Buckling may need several hundred |
| `tr_size` | `2.0` | Initial size of the trust region. Reduce it when a step ends in a distant minimum |
| `max_cg_iters` | `50` | Conjugate gradient iterations per step |
| `cg_inexact_solve_ratio` | `1e-5` | Relative tolerance of the conjugate gradients |
| `use_incremental_objective` | `false` | Integrate the energy change from the gradient |
| `verbose` | `true` | Log each iteration |

All of them are listed under [Solvers](../api/solvers.md) in the API reference.

## Newton solver

`NewtonSolver` finds a root of the gradient without a globalization strategy. It is only
suited to linear and mildly nonlinear problems, such as heat conduction.

## Constrained solvers

`AugmentedLagrangeSolver` handles inequality constraints and `BoundConstrainedSolver` bounds. Both
repeatedly call a trust region solver, whose settings are passed as `subproblem_settings`:

```julia
BoundConstrainedSolver(
    objective, u, p, timer;
    tol = 1.e-7,
    subproblem_settings = (; tr_size = 0.1, max_trust_iters = 500)
)
```

## Predictors

- `TangentPredictor` moves the interior along with the boundary before the minimization. It
  helps most when the prescribed displacements change by more than an element size per step.
- `NoPredictor` starts from the last solution. Use it when the solution
  jumps within a step, as in buckling, or with phase fields.

## Preconditioners

| Preconditioner | Notes |
|:---|:---|
| `CholeskyPreconditioner` | Default. Shifts the diagonal if the Hessian is indefinite |
| `AMGPreconditioner` | Smoothed aggregation multigrid, for large 3D problems. Shifts the diagonal if a level shows that the Hessian is indefinite |
| `LLDLPreconditioner` | Incomplete factorization, needs little memory |
| `JacobiPreconditioner` | Diagonal of the Hessian, the cheapest to update |
| `LUPreconditioner` | For matrices that are not symmetric |
| `NoPreconditioner` | For testing |

`AMGPreconditioner`, `LLDLPreconditioner` and `JacobiPreconditioner` are approximate, so the trust region solver needs
more CG iterations with them. Raise its `max_cg_iters` from the default of 50 for `JacobiPreconditioner` and
`LLDLPreconditioner`.

### Algebraic multigrid

A coarse level of multigrid has to represent the displacements that cost almost no energy. For a solid those
are the rigid body motions, which `AMGPreconditioner` takes from
[`rigid_body_modes`](https://cthonios.github.io/FiniteElementContainers.jl/dev/function_spaces/) of
FiniteElementContainers and passes to
[AlgebraicMultigrid.jl](https://github.com/JuliaLinearAlgebra/AlgebraicMultigrid.jl) as the near null space. The
rotations are about the current node positions, since the tangent of a rotated body does not vanish for those about the
initial ones.

CG iterations to a relative residual of ``10^{-8}`` for a 10 × 1 × 1 cantilever of hexahedra:

| Unknowns | None | Jacobi | LLDL | AMG without rigid body modes | AMG |
|---:|---:|---:|---:|---:|---:|
| 3 000 | 264 | 208 | 92 | 97 | 26 |
| 19 440 | 473 | 416 | 202 | 170 | 26 |
| 94 500 | 784 | 726 | 389 | 278 | 48 |

`CholeskyPreconditioner` was still the fastest at these sizes. Multigrid pays off once a factorization takes too much time or
memory. Keyword arguments go to `AlgebraicMultigrid.smoothed_aggregation`.

## When a step fails

1. Use more load steps.
2. Increase `max_trust_iters`.
3. Reduce `tr_size`, or switch the predictor.
4. With penalty contact, reduce the penalty.
