import Cthonios.ContactMechanics as CM
import FiniteElementSolvers as FES
using Cthonios
using FiniteElementContainers
using LinearAlgebra
using Random
using Test

# Two unit squares of linear triangles stacked in y with a gap of 1e-5. With
# ν = 0, x fixed on the outer edges and the top edge pushed down by δ the
# solution is uniaxial: σ_yy = -p in both blocks with
#   p = (δ - g0) / (2 / E + 1 / κ)
# and a uniform gap of -p / κ at the interface, which linear triangles and
# penalty contact reproduce exactly.
const _contact_E = 1.
const _contact_κ = 100.
const _contact_g0 = 1.e-5

function contact_sim_helper(
    δ, n_steps;
    shear = t -> 0., press = t -> t, friction = nothing, formulation = PenaltyContact(_contact_κ),
    contact_pairs = [ContactPair("interface_bottom", "interface_top")], settings...
)
    mesh_file = Base.source_dir() * "/two_block_tri3_mesh.exo"
    output_file = joinpath(mktempdir(), "two_block_contact.exo")
    times = TimeStepper(0., 1., n_steps)
    material = Dict{String, Any}(
        "density"       => 1.,
        "bulk modulus"  => _contact_E / 3.,  # ν = 0
        "shear modulus" => _contact_E / 2.
    )
    physics = (;
        bottom = SolidMechanics(PlaneStrain(), LinearElastic()),
        top = SolidMechanics(PlaneStrain(), LinearElastic())
    )
    props = Dict("bottom" => material, "top" => copy(material))
    fixed(x, t) = 0.
    pushed(x, t) = -δ * press(t)
    sheared(x, t) = shear(t)
    dirichlet_bcs = [
        DirichletBC("displ_x", fixed; sideset_name = "bottom"),
        DirichletBC("displ_y", fixed; sideset_name = "bottom"),
        DirichletBC("displ_x", sheared; sideset_name = "top"),
        DirichletBC("displ_y", pushed; sideset_name = "top")
    ]
    sim = SingleDomainSimulation(
        QuasiStaticObjective,
        mesh_file, output_file,
        times, physics, props;
        dirichlet_bcs = dirichlet_bcs,
        contact_pairs = contact_pairs,
        contact_formulation = formulation,
        contact_friction = friction,
        contact_settings = NamedTuple(settings)
    )
    return sim, output_file
end

function test_contact_objective_requires_formulation()
    mesh_file = Base.source_dir() * "/two_block_tri3_mesh.exo"
    physics = (; bottom = SolidMechanics(PlaneStrain(), LinearElastic()), top = SolidMechanics(PlaneStrain(), LinearElastic()))
    material = Dict{String, Any}("density" => 1., "bulk modulus" => 1., "shear modulus" => 1.)
    @test_throws ArgumentError SingleDomainSimulation(
        QuasiStaticObjective, mesh_file, joinpath(mktempdir(), "out.exo"),
        TimeStepper(0., 1., 1), physics, Dict("bottom" => material, "top" => material);
        contact_pairs = [ContactPair("interface_bottom", "interface_top")]
    )
end

# gradient, Hessian and Hessian vector product of the objective are
# consistent with each other and with finite differences of the value in a
# state with the top block pushed into the bottom one
function test_contact_objective_derivatives(; friction = nothing, settings...)
    Random.seed!(7)
    sim, _ = contact_sim_helper(0.1, 1; friction = friction, settings...)
    o = Cthonios.get_objective(sim)
    u, p = Cthonios.get_unknowns_and_parameters(sim)
    @test o isa ContactObjective
    dof = o.assembler.dof

    # top block rigidly moved into the bottom one plus some noise
    U = create_field(o)
    top_nodes = unique(vec(sim.mesh.element_conns["top"]))
    U[2, top_nodes] .= -0.02
    U.data .+= 1.e-3 * randn(length(U.data))
    FiniteElementContainers.extract_field_unknowns!(u, dof, U)
    FEC = FiniteElementContainers
    FEC._update_for_assembly!(p, dof, u)
    Cthonios.update_contact_interactions!(o, p)
    if friction !== nothing
        # normal forces of this state and slip from a slightly different one
        U_old = copy(p.field)
        U_old.data .+= 1.e-3 * randn(length(U.data))
        CM.update_friction_points!(o.friction_caches, o.contact_caches, p.coords, U_old)
        CM.update_normal_forces!(o.friction_caches, o.formulation, o.contact_caches, p.coords, p.field)
        FES.gradient(o, u, p)
        @test norm(o.friction_force) > 0.
    end

    g = copy(FES.gradient(o, u, p))
    @test o.contact_energy == 0. # value not called yet
    E = FES.value(o, u, p)
    @test o.contact_energy > 0.
    @test norm(o.contact_force) > 0.

    # finite differences on dofs next to the interface
    interface_nodes = unique(vcat(
        vec(sim.mesh.sideset_side_nodes["interface_top"]),
        vec(sim.mesh.sideset_side_nodes["interface_bottom"])
    ))
    dofs = filter(>(0), [Cthonios._unknown_index(dof, 2 * (n - 1) + d) for n in interface_nodes for d in 1:2])
    dofs = dofs[randperm(length(dofs))[1:min(16, length(dofs))]]
    h = 1.e-6
    H = FES.hessian(o, u, p)
    @test H ≈ H' rtol = 1.e-10
    for i in dofs
        up = copy(u); up[i] += h
        um = copy(u); um[i] -= h
        FES.gradient(o, up, p); Ep = FES.value(o, up, p)
        gp = copy(FES.gradient(o, up, p))
        FES.gradient(o, um, p); Em = FES.value(o, um, p)
        gm = copy(FES.gradient(o, um, p))
        @test (Ep - Em) / (2h) ≈ g[i] rtol = 1.e-5 atol = 1.e-8
        @test (gp - gm) / (2h) ≈ H[:, i] rtol = 1.e-5 atol = 1.e-6
    end

    v = randn(length(u))
    Hv = copy(FES.hvp(o, u, v, p))
    @test Hv ≈ H * v rtol = 1.e-10
end

function test_contact_objective_two_blocks(; settings...)
    δ = 0.1
    sim, output_file = contact_sim_helper(δ, 4; settings...)
    objective = Cthonios.get_objective(sim)
    u, p = Cthonios.get_unknowns_and_parameters(sim)

    timer = TimerOutput()
    preconditioner = CholeskyPreconditioner(objective, u, p, timer)
    predictor = NoPredictor(objective, u, p)
    nonlinear_solver = TrustRegionSolver(objective, u, p, timer)
    solver = ImplicitSolver(nonlinear_solver, preconditioner, predictor; timer = timer)
    Cthonios.run!(solver, objective, u, p, sim.mesh, output_file; verbose = false)

    @test FiniteElementContainers.current_time(p.times) ≈ 1.
    @test norm(FES.gradient(objective, u, p)) < 1.e-6

    # exact contact pressure and gap
    pressure = (δ - _contact_g0) / (2. / _contact_E + 1. / _contact_κ)
    cache = only(values(objective.contact_caches))
    gaps = CM.contact_gaps(cache, p.coords, p.field)
    @test all(isfinite, gaps)
    @test all(g -> isapprox(g, -pressure / _contact_κ; rtol = 1.e-5), gaps)

    # the top block is compressed by p / E and the bottom block by the same
    top_nodes = unique(vec(sim.mesh.element_conns["top"]))
    interface_top = unique(vec(sim.mesh.sideset_side_nodes["interface_top"]))
    interface_bottom = unique(vec(sim.mesh.sideset_side_nodes["interface_bottom"]))
    @test all(x -> isapprox(x, -pressure / _contact_E; rtol = 1.e-5), p.field[2, interface_bottom])
    @test all(x -> isapprox(x, -δ + pressure / _contact_E; rtol = 1.e-5), p.field[2, interface_top])
    @test all(x -> abs(x) < 1.e-8, p.field[1, top_nodes])

    # contact energy is that of the uniform gap over the unit interface
    @test objective.contact_energy ≈ 0.5 * _contact_κ * (pressure / _contact_κ)^2 rtol = 1.e-5
end

# Plane strain Hertz contact of a cylinder on a block, the mesh of the
# hertz_contact example. For a load P per unit thickness the contact
# half-width is a = sqrt(4 P R / (π E*)) and the pressure is
# p(x) = p0 sqrt(1 - x² / a²) with p0 = 2 P / (π a).
function test_contact_objective_hertz(; settings...)
    mesh_file = dirname(Base.source_dir()) * "/examples/mechanics/hertz_contact/hertz_cylinder.geo"
    R, E, ν, δ, n_steps = 1., 1., 0.3, 0.03, 4
    E_star = E / (2. * (1. - ν^2))
    material = Dict{String, Any}("density" => 1., "Young's modulus" => E, "Poisson's ratio" => ν)
    physics = (;
        block    = SolidMechanics(PlaneStrain(), LinearElastic()),
        indenter = SolidMechanics(PlaneStrain(), LinearElastic())
    )
    fixed(x, t) = 0.
    pushed(x, t) = -δ * t
    dirichlet_bcs = [
        DirichletBC("displ_x", fixed;  sideset_name = "block_bottom"),
        DirichletBC("displ_y", fixed;  sideset_name = "block_bottom"),
        DirichletBC("displ_x", fixed;  sideset_name = "block_symmetry"),
        DirichletBC("displ_x", fixed;  sideset_name = "indenter_symmetry"),
        DirichletBC("displ_x", fixed;  sideset_name = "indenter_top"),
        DirichletBC("displ_y", pushed; sideset_name = "indenter_top")
    ]
    sim = SingleDomainSimulation(
        QuasiStaticObjective,
        mesh_file, joinpath(mktempdir(), "hertz.exo"),
        TimeStepper(0., 1., n_steps), physics,
        Dict("block" => material, "indenter" => copy(material));
        dirichlet_bcs = dirichlet_bcs,
        contact_pairs = [ContactPair("block_top", "indenter_arc")],
        contact_formulation = PenaltyContact(1.e3),
        contact_settings = NamedTuple(settings)
    )
    o = Cthonios.get_objective(sim)
    u, p = Cthonios.get_unknowns_and_parameters(sim)
    timer = TimerOutput()
    solver = ImplicitSolver(
        TrustRegionSolver(o, u, p, timer), CholeskyPreconditioner(o, u, p, timer),
        NoPredictor(o, u, p); timer = timer
    )

    # tributary length of every node on the indenter arc
    n_sides = length(sim.mesh.sideset_sides["indenter_arc"])
    sides = reshape(vec(sim.mesh.sideset_side_nodes["indenter_arc"]), :, n_sides)
    nodes = unique(vec(sides))
    tributary = Dict(n => 0. for n in nodes)
    for side in eachcol(sides), n in side
        tributary[n] += norm(p.coords[:, side[1]] - p.coords[:, side[end]]) / length(side)
    end

    FES.initialize!(o, u, p)
    for _ in 1:n_steps
        Cthonios.step!(solver, o, u, p; verbose = false)
        @test norm(FES.gradient(o, u, p)) < 1.e-6

        F = o.contact_force
        P = -2. * sum(F[2, n] for n in nodes)
        x = [p.coords[1, n] + p.field[1, n] for n in nodes]
        pressure = [norm(F[:, n]) / tributary[n] for n in nodes]
        a = sqrt(4. * P * R / (π * E_star))
        p0 = 2. * P / (π * a)

        # contact edge within an element (h = 0.005 at the contact) of a
        @test maximum(x[pressure .> 0.]) ≈ a atol = 0.005

        # pressure distribution away from the contact edge
        interior = findall(<(0.8 * a), x)
        @test length(interior) >= 5
        for i in interior
            @test pressure[i] ≈ p0 * sqrt(1. - (x[i] / a)^2) atol = 0.03 * p0
        end
    end
    @test FiniteElementContainers.current_time(p.times) ≈ 1.
end

function contact_solver(o, u, p)
    timer = TimerOutput()
    return ImplicitSolver(
        TrustRegionSolver(o, u, p, timer), CholeskyPreconditioner(o, u, p, timer),
        NoPredictor(o, u, p); timer = timer
    )
end

# press the top block down, then drag it sideways. With a small μ the whole
# interface slides and the shear force on it is μ times the normal force; with
# a large one it sticks and the blocks shear as one.
function test_contact_objective_friction(μ, slides; formulation = PenaltyContact(_contact_κ), settings...)
    δ, drag, s_reg = 0.05, 0.2, 1.e-5
    sim, _ = contact_sim_helper(
        δ, 4;
        press = t -> min(2. * t, 1.), shear = t -> drag * max(2. * t - 1., 0.),
        friction = CoulombFriction(μ, s_reg), formulation = formulation, settings...
    )
    o = Cthonios.get_objective(sim)
    u, p = Cthonios.get_unknowns_and_parameters(sim)
    solver = contact_solver(o, u, p)
    top = unique(vec(sim.mesh.sideset_side_nodes["interface_top"]))
    bottom = unique(vec(sim.mesh.sideset_side_nodes["interface_bottom"]))

    FES.initialize!(o, u, p)
    for n in 1:4
        Cthonios.step!(solver, o, u, p; verbose = false)
        @test norm(FES.gradient(o, u, p)) < 1.e-6
        # the normal forces that scale friction are those of this step
        @test CM.update_normal_forces!(
            o.friction_caches, o.formulation, o.contact_caches, p.coords, p.field;
            tolerance = 2. * o.friction_tolerance
        )
        λ = sum(only(o.friction_caches).normal_forces)
        @test λ > 0.
        F_top = vec(sum(o.friction_force[:, top], dims = 2))
        F_bottom = vec(sum(o.friction_force[:, bottom], dims = 2))
        @test F_top ≈ -F_bottom atol = 1.e-10
        @test norm(F_top) <= μ * λ * (1. + 1.e-8)
        if n > 2
            # friction holds back the top block, which moves in +x
            @test F_top[1] > 0.
            slip = sum(p.field[1, top]) / length(top) - sum(p.field[1, bottom]) / length(bottom)
            if slides
                @test F_top[1] ≈ μ * λ rtol = 1.e-2
                @test slip > 0.1 * drag
            else
                @test F_top[1] < 0.9 * μ * λ
                @test abs(slip) < 0.02 * drag
            end
        end
    end
end

function test_contact_objective_friction_per_pair()
    sim, _ = contact_sim_helper(0.1, 1; friction = [CoulombFriction(0.3, 1.e-4)])
    @test length(Cthonios.get_objective(sim).friction_caches) == 1
    @test_throws ArgumentError contact_sim_helper(0.1, 1; friction = fill(CoulombFriction(0.3, 1.e-4), 2))
    sim, _ = contact_sim_helper(0.1, 1)
    @test !Cthonios.has_friction(Cthonios.get_objective(sim))
end

@testset "ContactObjective" begin
    test_contact_objective_requires_formulation()
    test_contact_objective_friction_per_pair()
    for discretization in (GaussPointToSurface(), Mortar())
        settings = (; discretization = discretization)
        test_contact_objective_derivatives(; settings...)
        test_contact_objective_derivatives(; friction = CoulombFriction(0.3, 1.e-3), settings...)
        test_contact_objective_friction(0.1, true; settings...)
        test_contact_objective_friction(0.1, true; formulation = BarrierContact(1., 0.1), settings...)
        test_contact_objective_friction(5., false; settings...)
        # smoothing redistributes the uniform pressure near facet edges
        test_contact_objective_two_blocks(; gap_smoothing = 0., settings...)
        test_contact_objective_hertz(; settings...)
    end
end
