function test_explicit_dynamics()
    # file management
    mesh_file = Base.source_dir() * "/mesh/sphere.g"
    output_file = splitext(mesh_file)[1] * "-output.exo"

    # Times
    times = TimeStepper(0., 0.01, 11)

    # Physics
    physics = (;
        sphere = SolidMechanics(
            ThreeDimensional(), Hyperelastic(NeoHookean())
        )
    )
    props = Dict(
        "sphere" => Dict{String, Any}(
            "density"         => 1.e3,
            "Young's modulus" => 1.e4,
            "Poisson's ratio" => 0.33
        )
    )

    # Boundary Conditions
    a = 10
    func_x(x) = -a * x[2] * x[3]
    func_y(x) = a * x[1] * x[3]
    func_z(x) = 0.0

    vel_ics = InitialCondition[
        InitialCondition("displ_x", func_x; nodeset_name = "sphere_surf")
        InitialCondition("displ_y", func_y; nodeset_name = "sphere_surf")
        InitialCondition("displ_z", func_z; nodeset_name = "sphere_surf")
    ]

    # Simulation
    sim = SingleDomainSimulation(
        ExplicitDynamicsObjective,
        mesh_file, output_file, 
        times, physics, props
    )
    objective = Cthonios.get_objective(sim)
    u, p = Cthonios.get_unknowns_and_parameters(sim)

    # small hack we should remove
    mesh = UnstructuredMesh(mesh_file)
    vel_ics = InitialConditions(mesh, sim.objective.assembler.dof, vel_ics)
    # small hack above we should removes

    # rigid translation
    Cthonios.initialize!(objective, u, p; CFL = 0.1)
    Δt = p.times.Δt
    FiniteElementContainers.assemble_mass!(
        objective.assembler, FiniteElementContainers.mass!, u, p
    )
    m = sum(FiniteElementContainers.mass(objective.assembler)) / 3
    @test sum(objective.lumped_mass) / 3 ≈ m
    objective.v .= 2.
    Cthonios.FES.value(objective, u, p)
    @test objective.kinetic_energy ≈ 0.5 * m * 3 * 2.0^2
    Cthonios.initialize!(objective, u, p; CFL = 0.2)
    @test p.times.Δt ≈ 2 * Δt
    fill!(objective.v, 0.)

    solver = FES.ExplicitSolver(objective, u, p)
    v_0 = create_unknowns(objective)
    V_0 = create_field(objective)
    FiniteElementContainers.update_ic_values!(vel_ics, p.coords)
    FiniteElementContainers.update_field_ics!(V_0, vel_ics)
    FiniteElementContainers.extract_field_unknowns!(v_0, objective.assembler.dof, V_0)

    Cthonios.run!(
        solver, objective, u, p, mesh, "test-explicit.exo";
        initialize_settings = (; 
            CFL = 0.1,
            vel_ics = vel_ics
        )
    )

    # no external forces
    energy_0 = 0.5 * dot(objective.lumped_mass, v_0 .^ 2)
    @test objective.kinetic_energy + objective.internal_energy ≈ energy_0 rtol = 1.e-2
end

test_explicit_dynamics()
