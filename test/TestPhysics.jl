function neohookean_props()
    props = Dict(
        "density"       => 1.0,
        "bulk modulus"  => 1000.,
        "shear modulus" => 1.0
    )
    return props
end

function test_sm_material_model_input_neohookean()
    props = neohookean_props()
    model = Hyperelastic(NeoHookean())
    formulation = PlaneStrain()
    physics = SolidMechanics(formulation, model)

    props = FiniteElementContainers.create_properties(physics, props)
    @test props[1] ≈ 1.0
    @test props[2] ≈ 1000.
    @test props[3] ≈ 1.

    state = FiniteElementContainers.create_initial_state(physics)
    @test state == SVector{0, Float64}()
end

test_sm_material_model_input_neohookean()


# mass kernels against the assembled matrix in 2D and 3D
function test_sm_mass_kernels(mesh_file, block, formulation)
    FEC = FiniteElementContainers
    sim = SingleDomainSimulation(
        QuasiStaticObjective, dirname(@__FILE__) * mesh_file, tempname() * ".exo",
        TimeStepper(0., 1., 1),
        NamedTuple{(Symbol(block),)}((SolidMechanics(formulation, Hyperelastic(NeoHookean())),)),
        Dict(block => Dict{String, Any}(
            "density" => 3., "bulk modulus" => 10., "shear modulus" => 1.
        ))
    )
    asm = Cthonios.assembler(Cthonios.get_objective(sim))
    u, p = Cthonios.get_unknowns_and_parameters(sim)
    FEC.assemble_mass!(asm, FEC.mass!, u, p)
    M = copy(FEC.mass(asm))
    v = randn(Xoshiro(1), length(u))
    FEC.assemble_matrix_free_action!(asm, FEC.mass_action, u, v, p)
    @test FEC.hvp(asm, v) ≈ M * v
    FEC.assemble_lumped_mass!(asm, FEC.lumped_mass, u, p)
    @test FEC.lumped_mass(asm) ≈ vec(sum(M; dims = 2))
end

test_sm_mass_kernels("/mesh/patch_test_mesh_quad4.g", "", PlaneStrain())
test_sm_mass_kernels("/mesh/sphere.g", "sphere", ThreeDimensional())
