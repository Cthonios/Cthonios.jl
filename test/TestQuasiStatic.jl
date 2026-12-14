function test_quasistatic()
    # file management
    mesh_file = dirname(Base.source_dir()) * "/examples/mechanics/hole_array/mesh/hole_array.exo"
    output_file = splitext(mesh_file)[1] * "-output.exo"

    # Times
    times = TimeStepper(0., 1., 20)

    # Physics
    physics = (;
        Block1 = SolidMechanics(PlaneStrain(), Hyperelastic(NeoHookean()))
    )
    props = Dict(
        "Block1" => Dict{String, Any}(
            "density"         => 1.,
            "Young's modulus" => 1.,
            "Poisson's ratio" => 0.48,
        )
    )

    # Boundary Conditions
    func_1(x, t) = -0.75 * t
    func_2(x, t) = 0.0

    dirichlet_bcs = [
        DirichletBC("displ_x", func_2; sideset_name = "yminus_sideset"),
        DirichletBC("displ_y", func_2; sideset_name = "yminus_sideset"),
        DirichletBC("displ_x", func_2; sideset_name = "yplus_sideset"),
        DirichletBC("displ_y", func_1; sideset_name = "yplus_sideset")
    ]

    # Simulation
    sim = SingleDomainSimulation(
        QuasiStaticObjective,
        mesh_file, output_file, 
        times, physics, props;
        dirichlet_bcs = dirichlet_bcs
    )
    # u = create_unknowns(sim.objective)
    objective = Cthonios.get_objective(sim)
    u, p = Cthonios.get_unknowns_and_parameters(sim)

    timer = TimerOutput()
    preconditioner = CholeskyPreconditioner(objective, u, p, timer)
    predictor = TangentPredictor(objective, u, p, Val{:gmres}(), timer)
    nonlinear_solver = TrustRegionSolver(objective, u, p, timer)
    solver = ImplicitSolver(nonlinear_solver, preconditioner, predictor; timer = timer)
    Cthonios.run!(solver, objective, u, p, sim.mesh, output_file)
end

# Ramp then hold with a viscoelastic model. The first hold step used to give
# NaNs because the tangent predictor took the next step's bc increment, and the
# Cauchy stress written to the output must relax while the boundary is held.
function test_quasistatic_ramp_and_hold_relaxation()
    mesh_file = dirname(Base.source_dir()) * "/examples/mechanics/hole_array/mesh/hole_array.exo"
    output_file = joinpath(mktempdir(), "hole_array-relaxation.exo")

    # coarse ramp steps so a predictor that ignores the bc increment inverts
    # the elements along the loaded edge
    t_ramp = 1.0
    times = TimeStepper(0., 3., 12)
    physics = (;
        Block1 = SolidMechanics(PlaneStrain(), FeFv())
    )
    props = Dict(
        "Block1" => Dict{String, Any}(
            "density"         => 1.0,
            "bulk modulus"    => 100.0,
            "shear modulus"   => 1.0,
            "G neq"           => 5.0,
            "relaxation time" => 1.0
        )
    )

    func_1(x, t) = t >= t_ramp ? -2.0 : -2.0 * t / t_ramp
    func_2(x, t) = 0.0
    dirichlet_bcs = [
        DirichletBC("displ_x", func_2; sideset_name = "yminus_sideset"),
        DirichletBC("displ_y", func_2; sideset_name = "yminus_sideset"),
        DirichletBC("displ_x", func_2; sideset_name = "yplus_sideset"),
        DirichletBC("displ_y", func_1; sideset_name = "yplus_sideset")
    ]

    sim = SingleDomainSimulation(
        QuasiStaticObjective,
        mesh_file, output_file,
        times, physics, props;
        dirichlet_bcs = dirichlet_bcs
    )
    objective = Cthonios.get_objective(sim)
    u, p = Cthonios.get_unknowns_and_parameters(sim)

    timer = TimerOutput()
    preconditioner = CholeskyPreconditioner(objective, u, p, timer)
    predictor = TangentPredictor(objective, u, p, Val{:gmres}(), timer)
    nonlinear_solver = TrustRegionSolver(objective, u, p, timer)
    solver = ImplicitSolver(nonlinear_solver, preconditioner, predictor; timer = timer)
    Cthonios.run!(
        solver, objective, u, p, sim.mesh, output_file;
        output_settings = Cthonios.OutputSettings(cauchy_stress = true)
    )

    exo = FiniteElementContainers.Exodus.ExodusDatabase(output_file, "r")
    try
        Exo = FiniteElementContainers.Exodus
        names = Exo.read_names(exo, Exo.ElementVariable)
        nq = count(startswith("cauchy_stress_(YY)_"), names)
        @test nq > 0
        @test length(names) == 6 * nq

        ts = Exo.read_times(exo)
        @test ts[end] ≈ 3.0
        mean_σ_yy = map(eachindex(ts)) do n
            uy = Exo.read_values(exo, Exo.NodalVariable, n, 1, "displ_y")
            σ = mapreduce(q -> Exo.read_values(exo, Exo.ElementVariable, n, 1, "cauchy_stress_(YY)_$q"), +, 1:nq) ./ nq
            @test all(isfinite, uy)
            @test all(isfinite, σ)
            sum(σ) / length(σ)
        end

        hold = findall(t -> t >= t_ramp - 1e-12, ts)
        @test all(<(0), mean_σ_yy[hold])
        @test all(diff(abs.(mean_σ_yy[hold])) .< 0)
        @test abs(mean_σ_yy[end]) < 0.8 * abs(mean_σ_yy[hold[1]])
    finally
        close(exo)
    end
end

# The assembled stiffness gives the matrix-free products and follows every
# input of the tangent, here with a material with state
function test_quasistatic_assembled_hvp()
    mesh_file = dirname(Base.source_dir()) * "/examples/mechanics/hole_array/mesh/hole_array.exo"
    physics = (; Block1 = SolidMechanics(PlaneStrain(), FeFv()))
    props = Dict("Block1" => Dict{String, Any}(
        "density" => 1., "bulk modulus" => 100., "shear modulus" => 1.,
        "G neq" => 5., "relaxation time" => 1.
    ))
    fixed(x, t) = 0.
    pushed(x, t) = -0.1 * t
    sim = SingleDomainSimulation(
        QuasiStaticObjective, mesh_file, joinpath(mktempdir(), "out.exo"),
        TimeStepper(0., 1., 10), physics, props;
        dirichlet_bcs = [
            DirichletBC("displ_x", fixed; sideset_name = "yminus_sideset"),
            DirichletBC("displ_y", fixed; sideset_name = "yminus_sideset"),
            DirichletBC("displ_y", pushed; sideset_name = "yplus_sideset")
        ],
        objective_settings = (; assembled_hvp = true)
    )
    o = Cthonios.get_objective(sim)
    u, p = Cthonios.get_unknowns_and_parameters(sim)
    free = QuasiStaticObjective(o.assembler)
    u .= 1.e-3 .* sin.(eachindex(u))
    v = collect(cos.(eachindex(u)))

    previous = zero(u)
    function check()
        expected = copy(FES.hvp(free, u, v, p))
        @test !isapprox(expected, previous; rtol = 1.e-6)
        @test FES.hvp(o, u, v, p) ≈ expected rtol = 1.e-10
        # the matrix is kept, also when something else is assembled in between
        H = o.tangent.matrix
        FES.hessian(free, 2 .* u, p)
        @test FES.hvp(o, u, v, p) ≈ expected rtol = 1.e-10
        @test o.tangent.matrix === H
        copyto!(previous, expected)
    end
    check()
    u .*= 2
    check()
    FiniteElementContainers.update_time!(p)
    FiniteElementContainers.update_bc_values!(p, o.assembler)
    check()
    p.state_old.data .+= 1.e-2 .* sin.(eachindex(p.state_old.data))
    check()
    p.properties.data .*= 1.1
    check()

    asm = SparseMatrixAssembler(o.assembler.dof; matrix_free = true)
    @test_throws ArgumentError QuasiStaticObjective(asm; assembled_hvp = true)
end

test_quasistatic()
test_quasistatic_assembled_hvp()
test_quasistatic_ramp_and_hold_relaxation()
