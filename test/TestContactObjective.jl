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

function contact_sim_helper(δ, n_steps)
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
    pushed(x, t) = -δ * t
    dirichlet_bcs = [
        DirichletBC("displ_x", fixed; sideset_name = "bottom"),
        DirichletBC("displ_y", fixed; sideset_name = "bottom"),
        DirichletBC("displ_x", fixed; sideset_name = "top"),
        DirichletBC("displ_y", pushed; sideset_name = "top")
    ]
    sim = SingleDomainSimulation(
        QuasiStaticObjective,
        mesh_file, output_file,
        times, physics, props;
        dirichlet_bcs = dirichlet_bcs,
        contact_pairs = [ContactPair("interface_bottom", "interface_top")],
        contact_formulation = PenaltyContact(_contact_κ)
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
function test_contact_objective_derivatives()
    Random.seed!(7)
    sim, _ = contact_sim_helper(0.1, 1)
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

function test_contact_objective_two_blocks()
    δ = 0.1
    sim, output_file = contact_sim_helper(δ, 4)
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

@testset "ContactObjective" begin
    test_contact_objective_requires_formulation()
    test_contact_objective_derivatives()
    test_contact_objective_two_blocks()
end
