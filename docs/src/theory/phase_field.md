# Phase field fracture

Griffith's theory balances the elastic energy released by a crack with the
energy ``G_c`` needed to create its surface. A phase field model replaces the
unknown crack surface ``\Gamma`` with a smooth field ``d``, 0 in intact and 1 in
broken material,

```math
\int_\Gamma G_c\,dA \approx \int_\Omega
  \frac{3 G_c}{8}\left(\frac{d}{\ell} + \ell\,|\nabla d|^2\right) dV
```

As the length ``\ell`` tends to zero the right side approaches the left. This density, linear
in ``d``, is known as AT1. The energy to minimize over both fields is

```math
\Pi(\mathbf{u}, d) = \int_\Omega \left[g(d)\,\psi^+(\nabla\mathbf{u}) + \psi^-(\nabla\mathbf{u})
  + \frac{3 G_c}{8}\left(\frac{d}{\ell} + \ell\,|\nabla d|^2\right)\right] dV,
  \qquad g(d) = (1 - d)^2
```

Damage degrades only ``\psi^+``, the deviatoric energy and the energy of
expansion. The energy of volumetric compression ``\psi^-`` stays, so a crack
can close but not pass through itself.

The split, the stresses and the variant with plasticity are derived in the
[phase field page of ConstitutiveModels.jl](https://cthonios.github.io/ConstitutiveModels.jl/dev/models/phase_field/).

## Damage threshold

At ``d = 0`` the crack energy has the slope ``3 G_c / 8\ell``, so damage only starts
when

```math
\psi^+ > \frac{3 G_c}{16\,\ell}
```

Below it the material is elastic and the minimum would lie at negative ``d``.
The bound ``d \ge 0`` is therefore an essential part of the model. The length
``\ell`` also sets the strength, so it is a material parameter and not
only a numerical one.

## Bounds

A crack does not heal, so the phase of a step must not fall below that of the
step before it,

```math
0 \le d_n \le d_{n+1} \le 1
```

`BoundConstrainedObjective` imposes both bounds at the nodes with the augmented Lagrangian
described under [Contact](contact.md). The unknowns are scaled with the square
root of the diagonal of the Hessian, since displacement and phase have different
units.

## Discretization

Each node carries ``(u_x, u_y, d)``. The elements must resolve the band around a
crack, whose width is a few ``\ell``. Two elements per ``\ell`` along the crack path are
a practical minimum.

The energy is not convex in both fields together. A minimizer finds a local minimum near its
starting point, and a crack may run a long way within a single load step.
Small steps and a small initial trust region keep the solution on the physical
path.

[Phase field fracture](../generated/phase_field_fracture.md) is a worked example.

## References

- B. Bourdin, G. A. Francfort, J.-J. Marigo, *Numerical experiments in revisited
  brittle fracture*, J. Mech. Phys. Solids 48 (2000).
- K. Pham, H. Amor, J.-J. Marigo, C. Maurini, *Gradient damage models and their
  use to approximate brittle fracture*, Int. J. Damage Mech. 20 (2011).
