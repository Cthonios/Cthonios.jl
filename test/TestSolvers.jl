abstract type TestObjective <: Cthonios.AbstractObjective{Float64, Vector{Float64}, Nothing} end

# struct MyDummyObjective1 <: TestObjective
# end

# function Cthonios.gradient(::MyDummyObjective1, x, p)
#     return [x[1]^3 - 2x[1] - 5]
# end

# function Cthonios.hessian(::MyDummyObjective1, x, p)
#     return [3x[1]^2 - x[1]]
# end

# function test_newton_solver_func_1(verbose)
#     objective = MyDummyObjective1()
#     x = ones(1)
#     p = nothing
#     P = NoPreconditioner(objective, x, p)
#     solver = Cthonios.NewtonSolver(objective, x, p; verbose = verbose)
#     Cthonios.solve!(solver, objective, x, p)
#     @test x[1] ≈ 2.094551481
# end

# function test_newton_solver_func_1_bad_guess()
#     objective_cache = MyDummyObjective1()
#     x = zeros(1)
#     p = nothing
#     P = NoPreconditioner(objective, x, p)
#     solver = Cthonios.NewtonSolver(objective, x, p; verbose = false)
#     @test_throws ErrorException Cthonios.solve!(solver, x, p, P)
#     # @test x[1] ≈ 2.094551481
# end

struct MyDummyObjective2 <: TestObjective
end

function FES.gradient(::MyDummyObjective2, x, p)
    return [x[1]^2 + x[2]^2 - 4, x[1] - x[2]]
end

function FES.hessian(::MyDummyObjective2, x, p)
    return [
        2x[1] 2x[2];
        1. -1.
    ]
end

function test_newton_solver_func_2()
    objective = MyDummyObjective2()
    x = ones(2)
    p = nothing
    timer = TimerOutput()
    P = LUPreconditioner(objective, x, p)
    solver = FES.NewtonSolver(objective, x, p, timer)
    FES.solve!(solver, objective, x, p, P)
    @test x[1] ≈ sqrt(2)
    @test x[2] ≈ sqrt(2)
end

function test_newton_solver()
    # test_newton_solver_func_1(false)
    # test_newton_solver_func_1(true)
    # test_newton_solver_func_1_bad_guess()
    test_newton_solver_func_2()
end

struct MyDummyObjective3 <: TestObjective
end

function FES.value(::MyDummyObjective3, x, p)
    p = 1.
    return x[1] * (x[1] + 1) + 
           0.3 * x[2] * (x[2] - 0.2) + 
           0.2 * x[3] * (x[3] - 0.5) + 
           x[1] * x[1] * x[2] * x[2] + 
           p * x[1] * x[2] + 
           sin(x[1])

end

function FES.gradient(o::MyDummyObjective3, x, p)
    return ForwardDiff.gradient(z -> FES.value(o, z, p), x)
end

function FES.hessian(o::MyDummyObjective3, x, p)
    return ForwardDiff.hessian(z -> FES.value(o, z, p), x)
end

function FES.hvp(o::MyDummyObjective3, x, v, p)
    return FES.hessian(o, x, p) * v
end

function FiniteElementContainers.create_unknowns(::MyDummyObjective3)
    return zeros(3)
end

function test_trust_region_solver(verbose)
    objective = MyDummyObjective3()
    x = [2., 7., -1.]
    p = nothing
    preconditioner = NoPreconditioner(objective, x, p)
    solver = Cthonios.TrustRegionSolver(
        objective, x, p;
        verbose=verbose
    )
    FES.solve!(solver, objective, x, p, preconditioner)
    g = FES.gradient(objective, x, p)
    @test isapprox(norm(g), 0.; rtol=1.e7)
end

@testset "Newton solver" begin
    test_newton_solver()
end

@testset "Trust region solver" begin
    test_trust_region_solver(false)
    test_trust_region_solver(true)
end

# Hessian of varying sparsity, as with contact
mutable struct _MatrixObjective{M} <: FES.AbstractObjective{Float64, Vector{Float64}, Nothing}
    H::M
end
FES.hessian(o::_MatrixObjective, u, p) = o.H

@testset "CholeskyPreconditioner" begin
    sparse, sparsevec = Cthonios.SparseArrays.sparse, Cthonios.SparseArrays.sparsevec
    # large enough for a supernodal factorization
    m = 60
    T = sparse(SymTridiagonal(fill(2., m), fill(-1., m - 1)))
    L = kron(T, sparse(1. * I, m, m)) + kron(sparse(1. * I, m, m), T)
    A = kron(L, sparse([2. 1.; 1. 2.]))
    n = size(A, 1)
    o = _MatrixObjective(A)
    b, x, y = ones(n), zeros(n), zeros(n)
    P = CholeskyPreconditioner(o, nothing, nothing)
    solves(M) = (ldiv!(x, P, b); mul!(y, P, x); y ≈ b && M * x ≈ b)
    @test solves(A)

    # entries that are not in the first matrix
    v = sparsevec([1, n ÷ 2, n], [1., -2., 1.], n)
    o.H = A + v * v'
    FES.update_preconditioner!(P, o, nothing, nothing)
    @test solves(o.H)

    # indefinite, shifted by a multiple of the diagonal
    o.H = A - 1.e-2 * Diagonal(diag(A))
    @test !isposdef(Symmetric(o.H))
    FES.update_preconditioner!(P, o, nothing, nothing)
    @test solves(o.H + 1.e-2 * Diagonal(diag(o.H)))
    P = CholeskyPreconditioner(o, nothing, nothing)
    @test solves(o.H + 1.e-2 * Diagonal(diag(o.H)))

    # from a matrix that is already assembled
    FES.update_preconditioner!(P, A)
    @test solves(A)
end

# cantilever with a traction on its top
function _beam_helper(; clamped = true, traction = 0.)
    mesh_file = dirname(@__FILE__) * "/mesh/beam.geo"
    zero_func(x, t) = 0.
    dirichlet_bcs = [
        DirichletBC("displ_$d", zero_func; sideset_name = "left") for d in ("x", "y", "z")
    ]
    sim = SingleDomainSimulation(
        QuasiStaticObjective, mesh_file, tempname() * ".exo",
        TimeStepper(0., 1., 1),
        (; beam = SolidMechanics(ThreeDimensional(), Hyperelastic(NeoHookean()))),
        Dict("beam" => Dict{String, Any}(
            "density"         => 1.,
            "Young's modulus" => 1.e3,
            "Poisson's ratio" => 0.3
        ));
        dirichlet_bcs = clamped ? dirichlet_bcs : DirichletBC[],
        neumann_bcs = [NeumannBC("displ", (x, t) -> SVector{3, Float64}(0., traction * t, 0.), "top")]
    )
    objective = Cthonios.get_objective(sim)
    u, p = Cthonios.get_unknowns_and_parameters(sim)
    FiniteElementContainers.update_time!(p)
    FiniteElementContainers.update_bc_values!(p, Cthonios.assembler(objective))
    return objective, u, p
end

@testset "Preconditioners" begin
    cg = Cthonios.Krylov.cg
    objective, u, p = _beam_helper(; traction = 1.e-2)
    g = copy(FES.gradient(objective, u, p))
    H = copy(FES.hessian(objective, u, p))
    iterations(P) = cg(H, g; M = P, ldiv = true, atol = 0., rtol = 1.e-8, itmax = 1000)[2].niter
    n_none = iterations(I)
    x, y = randn(Xoshiro(1), length(u)), randn(Xoshiro(2), length(u))
    Px, Py = similar(u), similar(u)

    u_ref = copy(u)
    solver = TrustRegionSolver(objective, u, p; verbose = false, max_cg_iters = 500)
    @test FES.solve!(solver, objective, u_ref, p, CholeskyPreconditioner(objective, u, p))

    @testset "$T" for T in (AMGPreconditioner, JacobiPreconditioner, LLDLPreconditioner)
        P = T(objective, u, p)
        ldiv!(Px, P, x)
        ldiv!(Py, P, y)
        @test dot(Px, y) ≈ dot(x, Py)
        @test dot(Px, x) > 0
        @test iterations(P) < n_none

        # -H is negative definite
        if T !== AMGPreconditioner
            mul!(Py, P, Px)
            @test Py ≈ x
            FES.update_preconditioner!(P, -H)
            ldiv!(Px, P, x)
            @test dot(Px, x) > 0
        end

        v = copy(u)
        @test FES.solve!(solver, objective, v, p, P)
        @test v ≈ u_ref rtol = 1.e-6
    end

    @testset "AMG near null space" begin
        P = AMGPreconditioner(objective, u, p)
        @test size(P.near_null_space) == (length(u), 6)
        @test mul!(Px, P, x) ≈ H * x

        amg = FES.AMG
        without = amg.aspreconditioner(amg.smoothed_aggregation(H; coarse_solver = amg.Pinv))
        @test 2 * iterations(P) < iterations(without)

        # a level with a negative diagonal
        shifted = H - 1.5 * Diagonal(diag(H) .* (eachindex(u) .== 1))
        FES.update_preconditioner!(P, shifted)
        ldiv!(Px, P, x)
        @test P.matrix != shifted
        @test dot(Px, x) > 0

        # rotated by a finite angle, the tangent only keeps rotations about the current nodes
        free, v, q = _beam_helper(; clamped = false)
        X = reshape(q.coords.data, 3, :)
        c, s = cos(0.7), sin(0.7)
        v .= vec([c -s 0.; s c 0.; 0. 0. 1.] * X - X)
        K = copy(FES.hessian(free, v, q))
        B = FES._near_null_space(Cthonios.assembler(free), q)
        @test norm(K * B) < 1.e-10 * norm(K) * norm(B)
        fill!(q.field, 0.)
        B = FES._near_null_space(Cthonios.assembler(free), q)
        @test norm(K * B) > 1.e-4 * norm(K) * norm(B)
    end
end
