# Hessian vector products of the quasi-static objective, matrix-free and with
# the assembled stiffness, agree with those on the host
function test_assembled_hvp_gpu(ArrayType)
    mesh_file = joinpath(dirname(@__DIR__), "examples/mechanics/hole_array/mesh/hole_array.exo")
    physics = (; Block1 = SolidMechanics(PlaneStrain(), Hyperelastic(NeoHookean())))
    props = Dict("Block1" => Dict{String, Any}(
        "density" => 1., "Young's modulus" => 1., "Poisson's ratio" => 0.3
    ))
    fixed(x, t) = 0.
    sim = SingleDomainSimulation(
        QuasiStaticObjective, mesh_file, joinpath(mktempdir(), "out.exo"),
        TimeStepper(0., 1., 1), physics, props;
        dirichlet_bcs = [
            DirichletBC("displ_x", fixed; sideset_name = "yminus_sideset"),
            DirichletBC("displ_y", fixed; sideset_name = "yminus_sideset")
        ]
    )
    o = Cthonios.get_objective(sim)
    u, p = Cthonios.get_unknowns_and_parameters(sim)
    u .= 1.e-3 .* sin.(eachindex(u))
    v = collect(cos.(eachindex(u)))

    gasm, gp, gu, gv = map(x -> adapt(ArrayType, x), (o.assembler, p, u, v))
    free = QuasiStaticObjective(gasm)
    assembled = QuasiStaticObjective(gasm; assembled_hvp = true)
    for scale in (1., 2.)
        u .*= scale
        gu .*= scale
        expected = FES.hvp(o, u, v, p)
        @test Array(FES.hvp(free, gu, gv, gp)) ≈ expected rtol = 1.e-10
        Hv = FES.hvp(assembled, gu, gv, gp)
        @test Hv isa ArrayType
        @test Array(Hv) ≈ expected rtol = 1.e-10
        H = assembled.tangent.matrix
        @test Array(FES.hvp(assembled, gu, gv, gp)) ≈ expected rtol = 1.e-10
        @test assembled.tangent.matrix === H
    end
end
