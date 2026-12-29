# Contact

## The gap

Contact is defined between two surfaces, a primary one ``\Gamma_a`` and a secondary
one ``\Gamma_b``. Each point ``\mathbf{x}`` of the secondary surface is projected to
its closest point ``\bar{\mathbf{x}}`` on the primary surface, and the gap

```math
g(\mathbf{x}) = (\mathbf{x} - \bar{\mathbf{x}})\cdot\mathbf{n}
```

is the signed distance along the outward normal ``\mathbf{n}`` of the primary
surface, negative in penetration. The surfaces may not pass through each other,

```math
g(\mathbf{x}) \ge 0 \qquad \text{on } \Gamma_b
```

A surface may be paired with itself, which is how self-contact is modeled. A
bounding volume search finds the facets that may touch at the start
of each load step, and again after the predictor.

## Energies

The simplest way to treat the constraint is to add an energy for penetration. For the
minimizer of [Mechanics as minimization](minimization.md) nothing else changes.
The energy is integrated over the secondary surface in the reference
configuration.

**Penalty.** Overlap costs a quadratic energy,

```math
\Pi_c = \int_{\Gamma_b} \frac{\kappa}{2}\langle -g\rangle^2\,dA
```

The contact pressure is ``\kappa\langle -g\rangle``, so the overlap is the pressure divided by
``\kappa``. A larger penalty gives less overlap and a problem that is harder to
solve.

**Barrier.** With the normalized gap ``\hat{g} = 1 + g/\delta``,

```math
\Pi_c = \int_{\Gamma_b} \kappa\left(\frac{1}{\hat{g}} + \hat{g} - 2\right) dA
  \qquad \text{where } g < 0
```

grows without bound as the overlap approaches ``\delta``, so ``\delta`` is a
strict limit. For small overlaps it acts like a penalty of
``2\kappa/\delta^2``.

## Constraints

The alternative is to enforce ``c(u) \ge 0`` with multipliers ``\lambda``. The
augmented Lagrangian of a constraint ``c_i`` is

```math
\phi(c_i, \lambda_i, \kappa_i) = \begin{cases}
  -\lambda_i c_i + \frac{\kappa_i}{2} c_i^2 & \lambda_i \ge \kappa_i c_i \\
  -\frac{\lambda_i^2}{2\kappa_i} & \text{otherwise}
\end{cases}
```

The solver alternates between minimizing over ``u`` with the trust region method
and the update ``\lambda_i \leftarrow \max(\lambda_i - \kappa_i c_i, 0)``. The
multipliers converge to the contact forces, and the overlap to zero at a
moderate ``\kappa``. This costs several minimizations per load step.

## From a gap to discrete constraints

- `GaussPointToSurface` uses the gap at each quadrature point of the secondary
  surface.
- `Mortar` averages the gap around each vertex ``A`` of the secondary surface with
  its hat function ``\Phi_A``,

```math
g_A = \frac{\int \Phi_A\,g\,dA}{\int \Phi_A\,dA}
```

  With constraints this avoids having more of them than the surface has degrees
  of freedom.

## Friction

Friction resists the slip ``r`` of a point since the last load step. The regularized
Coulomb model has the potential, per unit of normal force,

```math
\psi(r) = \mu \begin{cases} \dfrac{r^2}{2 s_{reg}} & r \le s_{reg} \\[1ex]
  r - \dfrac{s_{reg}}{2} & r > s_{reg} \end{cases}
```

The force grows linearly up to ``\mu`` times the normal force at the slip
``s_{reg}`` and is constant beyond it. Coulomb friction has no true potential,
because the normal force depends on the solution. It is frozen
during a minimization, which is repeated until the normal force settles.

The options are described in [Contact](../manual/contact.md), and
[Self-contact in a crushed frame](../generated/self_contact_frame.md) is a worked example.
