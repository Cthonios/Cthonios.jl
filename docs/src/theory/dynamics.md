# Dynamics and vibrations

With the density ``\rho`` the discrete equation of motion is

```math
M a + g(u, t) = 0, \qquad M_{ai,bj} = \delta_{ij}\int_\Omega \rho\,N_a N_b\,dV
```

where ``g`` is the gradient of the potential energy.

## Implicit dynamics

`ImplicitDynamicsObjective` uses the Newmark method,

```math
\begin{aligned}
u_{n+1} &= u_n + \Delta t\,v_n + \Delta t^2\left[\left(\tfrac{1}{2} - \beta\right)a_n + \beta\,a_{n+1}\right] \\
v_{n+1} &= v_n + \Delta t\left[(1 - \gamma)\,a_n + \gamma\,a_{n+1}\right]
\end{aligned}
```

With the predictor ``\tilde{u} = u_n + \Delta t\,v_n + \Delta t^2(\frac{1}{2} - \beta)a_n`` the
acceleration is ``a_{n+1} = (u_{n+1} - \tilde{u})/(\beta\Delta t^2)``, and a step is
again a minimization,

```math
u_{n+1} = \arg\min_u\ \Pi(u) + \frac{1}{2\beta\Delta t^2}(u - \tilde{u})\cdot M(u - \tilde{u})
```

The inertia adds a positive definite term to the Hessian, which makes small steps
easy to solve. The defaults ``\beta = \frac{1}{4}`` and ``\gamma = \frac{1}{2}`` are
second order accurate, and unconditionally stable for linear problems.

## Explicit dynamics

`ExplicitDynamicsObjective` uses central differences, ``\beta = 0`` and
``\gamma = \frac{1}{2}``, with a diagonal mass matrix. There is no system to solve, but the step is limited
by the time a pressure wave needs to cross the smallest element,

```math
\Delta t = C \frac{h_{min}}{c_p}, \qquad c_p = \sqrt{\frac{M_p}{\rho}}
```

with ``M_p`` the p-wave modulus of the material and ``C`` the `CFL` number. The diagonal mass matrix has the row sums
of ``M``, which keeps the total mass. They are not all positive for some quadratic elements, so use linear ones.

## Natural frequencies

Small vibrations about a state ``u`` satisfy

```math
H(u)\,\phi = \omega^2 M \phi
```

`EigenObjective` finds the lowest frequencies from the largest eigenvalues
``\nu = 1/\omega^2`` of ``M\phi = \nu H\phi``. As ``H`` is evaluated at the deformed state,
the frequencies change with load. One that approaches zero announces an
instability.
