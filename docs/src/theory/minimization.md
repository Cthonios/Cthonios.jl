# Mechanics as minimization

## The energy

Let a body occupy ``\Omega`` in its reference configuration and deform by the
displacement ``\mathbf{u}(\mathbf{X})``, with deformation gradient
``\mathbf{F} = \mathbf{I} + \nabla\mathbf{u}``. For a hyperelastic material with
free energy ``\psi`` per reference volume, body force ``\mathbf{b}`` and traction
``\bar{\mathbf{t}}``, the potential energy is

```math
\Pi(\mathbf{u}) = \int_\Omega \psi(\nabla\mathbf{u})\,dV
  - \int_\Omega \mathbf{b}\cdot\mathbf{u}\,dV
  - \int_{\Gamma_t} \bar{\mathbf{t}}\cdot\mathbf{u}\,dA
```

Setting its first variation to zero gives the familiar weak form of
equilibrium with the first Piola-Kirchhoff stress
``\mathbf{P} = \partial\psi/\partial\mathbf{F}``,

```math
\int_\Omega \mathbf{P} : \nabla\delta\mathbf{u}\,dV
  = \int_\Omega \mathbf{b}\cdot\delta\mathbf{u}\,dV
  + \int_{\Gamma_t} \bar{\mathbf{t}}\cdot\delta\mathbf{u}\,dA
  \qquad \forall\,\delta\mathbf{u}
```

Every solution of the weak form is a stationary point of ``\Pi``, but only the
local minima are stable. A straight column under a load beyond its critical one
is in equilibrium, and yet is never observed. Newton's method applied to the weak
form cannot tell the difference. A minimizer can, which is the reason to
keep the energy.

## Materials with history

Viscous and plastic materials do not have a potential in the usual sense, but one
can often be built for a single time step. With the state
``\mathcal{Z}_n`` at the start of the step, the incremental potential

```math
W(\nabla\mathbf{u}; \mathcal{Z}_n, \Delta t) = \min_{\mathcal{Z}}
  \left[\psi(\nabla\mathbf{u}, \mathcal{Z}) - \psi(\nabla\mathbf{u}_n, \mathcal{Z}_n)
  + \Delta t\,\phi\left(\frac{\mathcal{Z} - \mathcal{Z}_n}{\Delta t}\right)\right]
```

adds the dissipation potential ``\phi`` and is minimized over the internal
variables at each material point. Its derivative with respect to ``\mathbf{F}`` is
the stress at the end of the step, so each step is a minimization once more.
ConstitutiveModels.jl derives this for its
[finite viscoelastic model](https://cthonios.github.io/ConstitutiveModels.jl/dev/models/fe_fv/)
and [phase field plasticity](https://cthonios.github.io/ConstitutiveModels.jl/dev/models/phase_field/),
and its [notation](https://cthonios.github.io/ConstitutiveModels.jl/dev/notation/) is used here.

## Discretization

With shape functions ``N_a`` from
[ReferenceFiniteElements.jl](https://cthonios.github.io/ReferenceFiniteElements.jl/dev/),
``\mathbf{u}(\mathbf{X}) = \sum_a N_a(\mathbf{X})\,\mathbf{u}_a``, the energy becomes a
function of the unknown nodal values ``u``. Quadrature over the elements gives its
value, gradient and Hessian,

```math
\Pi = \sum_{e,q} w_q J_q\,\psi_q, \qquad
g_{ai} = \sum_{e,q} w_q J_q\,P_{iJ}\frac{\partial N_a}{\partial X_J}, \qquad
H_{ai,bj} = \sum_{e,q} w_q J_q\,\frac{\partial N_a}{\partial X_J}\mathbb{A}_{iJjL}\frac{\partial N_b}{\partial X_L}
```

without the external loads, where ``\mathbb{A} = \partial\mathbf{P}/\partial\mathbf{F}``.
These sums are the
[assemblers](https://cthonios.github.io/FiniteElementContainers.jl/dev/assemblers/) of
FiniteElementContainers.jl. In two dimensions,
[formulations](https://cthonios.github.io/FiniteElementContainers.jl/dev/formulations/) such as
`PlaneStrain` extend the displacement gradient to three dimensions before it
reaches the material model.

Each component of the energy is an *objective* in Cthonios, see
[Objectives](../manual/objectives.md).

## Trust region method

Around the current iterate the energy is approximated by the quadratic model

```math
m(\mathbf{d}) = g\cdot\mathbf{d} + \frac{1}{2}\,\mathbf{d}\cdot H\mathbf{d}
```

which is trusted only within a distance ``\Delta``,

```math
\min_{\mathbf{d}}\ m(\mathbf{d}) \quad \text{subject to} \quad \|\mathbf{d}\|_M \le \Delta
```

The step ``\mathbf{d}`` is found as follows.

1. The Steihaug-Toint conjugate gradient method minimizes ``m``, stopping when
   the model residual is small enough, when it reaches the boundary of the trust
   region, or when it finds a direction of negative curvature,
   ``\mathbf{d}\cdot H\mathbf{d} \le 0``. That direction is followed to the boundary.
2. A dogleg path connects the steepest descent minimizer, the Cauchy point, with
   the point found by conjugate gradients. The step is where this path leaves
   the trust region.
3. The actual decrease of the energy is compared with the predicted one,

```math
\rho = \frac{\Pi(u) - \Pi(u + \mathbf{d})}{-m(\mathbf{d})}
```

A step that lowers the energy is accepted. The trust region shrinks when the
model predicted poorly and grows when it did well on the boundary. An inverted
element or a crossed contact barrier gives a value of ``\rho`` that is not
acceptable, and the step is rejected and retried with a smaller region.

The conjugate gradients only need products ``H\mathbf{v}``, which can be evaluated
without assembling ``H``. They are preconditioned with a Cholesky factor of a
recent Hessian, shifted by a multiple of its diagonal if it is indefinite.
By default the matrix ``M`` of the preconditioner also defines the norm of the
trust region.

!!! note "Symmetric problems"
    The minimizer leaves an unstable equilibrium only if the gradient, or
    round-off, has some component along the unstable direction. In a
    perfectly symmetric problem add a small imperfection to the geometry or the
    loads, as in [Column buckling](../generated/column_buckle.md).

## Warm start

Applying the full increment of the boundary conditions to the last solution
squeezes the elements next to the boundary and may invert them. The
tangent predictor instead solves the linearized problem for the
unknowns ``u`` given the increment ``\Delta\bar{u}`` of the prescribed values,

```math
H_{uu}\,\Delta u = -H_{u\bar{u}}\,\Delta\bar{u}
```

and starts the minimization from ``u + \Delta u``.

## References

- T. Steihaug, *The conjugate gradient method and trust regions in large scale
  optimization*, SIAM J. Numer. Anal. 20 (1983).
- N. I. M. Gould, S. Lucidi, M. Roma, P. L. Toint, *Solving the trust-region
  subproblem using the Lanczos method*, SIAM J. Optim. 9 (1999),
  [doi:10.1137/S1052623497322735](https://doi.org/10.1137/S1052623497322735).
- M. Ortiz, L. Stainier, *The variational formulation of viscoplastic
  constitutive updates*, Comput. Methods Appl. Mech. Eng. 171 (1999).
