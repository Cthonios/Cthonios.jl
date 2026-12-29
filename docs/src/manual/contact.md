```@meta
CurrentModule = Cthonios
```

# Contact

The theory is described in [Contact](../theory/contact.md).

## Penalty and barrier contact

Name the sidesets that may touch and choose a formulation:

```julia
sim = SingleDomainSimulation(
    QuasiStaticObjective,
    mesh_file, output_file, times, physics, props;
    dirichlet_bcs = dirichlet_bcs,
    contact_pairs = [ContactPair("primary", "secondary")],
    contact_formulation = PenaltyContact(1.e2)
)
```

- In `ContactPair(side_a, side_b)`, points of the secondary `side_b` are checked against the
  primary `side_a`. Use the surface with the finer mesh as `side_b`.
- For self-contact pair a sideset with itself.
- `PenaltyContact(κ)`: values up to about ``5E/h`` for elements of size ``h`` are easy to solve.
- `BarrierContact(κ, δ)` never lets the overlap reach ``\delta``. A fraction of the element
  size is a good choice.

`contact_settings` is passed to the contact search. The most useful are

| Setting | Meaning |
|:---|:---|
| `max_neighbors` | Candidate facets kept for each facet, by default 8 in 2D and 32 in 3D |
| `search_tolerance` | Growth of the bounding boxes relative to the facet size, by default 0.5 |
| `discretization` | `GaussPointToSurface()`, the default, or `Mortar()` |

## Friction

```julia
contact_friction = CoulombFriction(0.3, 1.e-4)
```

takes the coefficient of friction and the slip over which the force builds up.

## Contact with multipliers

Constraints reduce the overlap to the solver tolerance. Leave the contact keywords out of
the simulation and wrap the objective instead:

```julia
constraint = ContactConstraint(sim.mesh, [ContactPair("primary", "secondary")])
objective = ConstrainedObjective(Cthonios.get_objective(sim), constraint, u, p)
nonlinear_solver = AugmentedLagrangeSolver(objective, u, p, timer)
```

`examples/mechanics/four_block_3d` uses this with friction. `RigidPlaneConstraint` keeps a
set of nodes on one side of a plane, see `examples/mechanics/rigid_plane_contact`.

## Verification

`examples/mechanics/hertz_contact` compares penalty contact with the analytical solution
for a cylinder pressed on a block.
