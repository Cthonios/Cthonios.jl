import Cthonios.ContactMechanics as CM
using FiniteElementContainers
using LinearAlgebra
using Random
using ReferenceFiniteElements
using StaticArrays
using Test

###############################################################################
# Helpers
###############################################################################
# node permutations that flip the orientation (normal) of a facet
const _flip = Dict(
    :edge2 => [2, 1],
    :edge3 => [2, 1, 3],
    :quad4 => [1, 4, 3, 2],
    :quad9 => [1, 4, 3, 2, 8, 7, 6, 5, 9],
    :tri3 => [1, 3, 2],
    :tri6 => [1, 3, 2, 6, 5, 4]
)

const _surface_element = Dict(
    :edge2 => Edge{Lagrange, 1}(),
    :edge3 => Edge{Lagrange, 2}(),
    :quad4 => Quad{Lagrange, 1}(),
    :quad9 => Quad{Lagrange, 2}(),
    :tri3 => Tri{Lagrange, 1}(),
    :tri6 => Tri{Lagrange, 2}()
)

# Straight line of edges at height y from x0 to x1. With outward = +1 the
# facet normals point in +y.
function line_surface(type, x0, x1, n, y; outward = 1)
    p = type == :edge2 ? 1 : 2
    xs = range(x0, x1, length = p * n + 1)
    coords = vcat(collect(xs)', fill(y, 1, length(xs)))
    facets = zeros(Int, p + 1, n)
    for e in 1:n
        i = p * (e - 1) + 1
        # left to right has an outward normal in -y
        facets[:, e] = p == 1 ? [i, i + 1] : [i, i + 2, i + 1]
    end
    if outward > 0
        facets = facets[_flip[type], :]
    end
    return coords, facets
end

# Flat grid of faces at height z over [x0, x1] x [y0, y1]. With outward = +1
# the facet normals point in +z.
function plane_surface(type, x0, x1, nx, y0, y1, ny, z; outward = 1)
    p = type in (:quad4, :tri3) ? 1 : 2
    xs = range(x0, x1, length = p * nx + 1)
    ys = range(y0, y1, length = p * ny + 1)
    id(i, j) = j * length(xs) + i + 1
    coords = zeros(3, length(xs) * length(ys))
    for j in 0:length(ys) - 1, i in 0:length(xs) - 1
        coords[:, id(i, j)] = [xs[i + 1], ys[j + 1], z]
    end
    facets = Vector{Int}[]
    for ey in 0:ny - 1, ex in 0:nx - 1
        i, j = p * ex, p * ey
        c1, c2, c3, c4 = id(i, j), id(i + p, j), id(i + p, j + p), id(i, j + p)
        if type == :quad4
            push!(facets, [c1, c2, c3, c4])
        elseif type == :quad9
            push!(facets, [c1, c2, c3, c4, id(i + 1, j), id(i + 2, j + 1), id(i + 1, j + 2), id(i, j + 1), id(i + 1, j + 1)])
        elseif type == :tri3
            push!(facets, [c1, c2, c3])
            push!(facets, [c1, c3, c4])
        else
            push!(facets, [c1, c2, c3, id(i + 1, j), id(i + 2, j + 1), id(i + 1, j + 1)])
            push!(facets, [c1, c3, c4, id(i + 1, j + 1), id(i + 1, j + 2), id(i, j + 1)])
        end
    end
    facets = hcat(facets...)
    if outward < 0
        facets = facets[_flip[type], :]
    end
    return coords, facets
end

# Primary surface on top of a lower body (normals +y / +z) and a secondary
# surface on the bottom of an upper body (normals -y / -z), penetrating by δ
# (negative δ separates them). The secondary surface is smaller than the
# primary one and uses a different discretization.
function two_surface_problem(
    type_a, type_b, δ; dim = 2, n_a = 4, n_b = 3, q_degree = nothing,
    discretization = CM.GaussPointToSurface(), kwargs...
)
    if dim == 2
        X_a, f_a = line_surface(type_a, 0., 2., n_a, 0.; outward = 1)
        X_b, f_b = line_surface(type_b, 0.3, 1.7, n_b, -δ; outward = -1)
        area = 1.4
    else
        X_a, f_a = plane_surface(type_a, 0., 2., n_a, 0., 1.5, n_a, 0.; outward = 1)
        X_b, f_b = plane_surface(type_b, 0.3, 1.7, n_b, 0.2, 1.3, n_b, -δ; outward = -1)
        area = 1.4 * 1.1
    end
    X = hcat(X_a, X_b)
    f_b = f_b .+ size(X_a, 2)
    el_a, el_b = _surface_element[type_a], _surface_element[type_b]
    q_a = q_degree === nothing ? CM.default_q_degree(discretization, el_a) : q_degree
    q_b = q_degree === nothing ? CM.default_q_degree(discretization, el_b) : q_degree
    side_a = CM.ContactSurface(el_a, f_a; q_degree = q_a)
    side_b = CM.ContactSurface(el_b, f_b; q_degree = q_b)
    cache = CM.ContactPairCache(side_a, side_b; discretization = discretization, kwargs...)
    return H1Field(X), cache, area
end

# the search and the smoothed gap of OptimiSM
nearest_smoothed_cache(c; kwargs...) = CM.ContactPairCache(
    c.side_a, c.side_b; search_tolerance = Inf, projection_tolerance = Inf,
    gap_smoothing = 0.3, max_neighbors = 3, kwargs...
)

function fd_gradient(f, U; h = 1.e-6)
    g = zeros(length(U))
    for i in eachindex(U)
        Up = copy(U); Up[i] += h
        Um = copy(U); Um[i] -= h
        g[i] = (f(Up) - f(Um)) / (2h)
    end
    return g
end

function fd_jacobian(f, U; h = 1.e-6)
    cols = map(eachindex(U)) do i
        Up = copy(U); Up[i] += h
        Um = copy(U); Um[i] -= h
        (f(Up) - f(Um)) / (2h)
    end
    return hcat(cols...)
end

###############################################################################
# Tests
###############################################################################
# averaged gaps and their derivatives with the secondary surface hanging over
# the edge of the primary one, so that some points and multipliers are inactive
function test_mortar_gaps(type_a, type_b, dim; gap_smoothing = 0.)
    Random.seed!(4)
    X, c, _ = two_surface_problem(
        type_a, type_b, 0.02; dim = dim, n_a = 3, n_b = 3, discretization = CM.Mortar(),
        gap_smoothing = gap_smoothing, projection_tolerance = 5.e-2
    )
    side_b = c.side_b
    X[1, unique(side_b.facets)] .+= 0.93
    U = H1Field(5.e-3 * randn(size(X)))
    CM.update_interactions!(c, X, U)
    n = CM.num_gaps(c)
    @test n == (dim == 2 ? 4 : 16)
    gaps(u, inactive = 1.) = copy(CM.signed_gaps!(zeros(n), c, X, u, inactive))
    g = gaps(U)
    inactive = isinf.(gaps(U, Inf))
    @test any(inactive) && !all(inactive)
    @test all(==(1.), g[inactive])
    active = [p.active for p in c.contact_points]
    @test any(any(col) && !all(col) for col in eachcol(active))
    # partition of unity: the areas add up to the covered part of the surface
    @test sum(c.multiplier_areas) ≈ sum(p.JxW for p in c.contact_points if p.active)

    w, V = randn(n), H1Field(randn(size(X)))
    w[inactive] .= 0.
    λ = CM._mortar_distribution!(zeros(size(c.contact_points)), c, w)
    @test sum(λ) ≈ sum(w)
    force(u) = (gaps(u); vec(CM.gap_vjp!(H1Field(zeros(size(X))), c, X, u, w)))
    h = 1.e-7
    dir(s) = H1Field(U + s * V)
    @test force(U) ≈ fd_gradient(u -> dot(w, gaps(u)), U; h = h) rtol = 1.e-6
    gaps(U)
    Jv = CM.gap_jvp!(zeros(n), c, X, U, V)
    Hv = vec(CM.gap_hvp!(H1Field(zeros(size(X))), c, X, U, w, V))
    J = CM.sparse(CM.gap_jacobian_coo(c, X, U)..., n, length(X))
    H = CM.sparse(CM.gap_hessian_coo(c, X, U, w)..., length(X), length(X))
    @test J * vec(V) ≈ Jv
    @test H * vec(V) ≈ Hv
    @test Jv ≈ (gaps(dir(h)) - gaps(dir(-h))) / 2h rtol = 1.e-5
    @test Hv ≈ (force(dir(h)) - force(dir(-h))) / 2h rtol = 1.e-5
end

# reused projections give the results of a fresh cache, whatever was evaluated before
function test_projection_reuse(; kwargs...)
    Random.seed!(8)
    X, c, _ = two_surface_problem(:edge2, :edge2, 0.02; n_a = 4, n_b = 3, gap_smoothing = 0.1, kwargs...)
    form = CM.PenaltyContact(1.e2)
    friction = CM.FrictionCache(CM.CoulombFriction(0.3, 1.e-3), c)
    U = H1Field(5.e-3 * randn(size(X)))
    U2 = H1Field(5.e-3 * randn(size(X)))
    gaps(c, X, U) = CM.signed_gaps!(zeros(CM.gap_dims(c)), c, X, U, 1.)
    function fresh(f, X, U)
        d = CM.ContactPairCache(c.side_a, c.side_b; discretization = c.discretization, gap_smoothing = 0.1)
        CM.update_interactions!(d, X, U)
        return f(d, X, U)
    end
    energy(c, X, U) = CM.contact_energy(form, c, X, U)
    CM.update_interactions!(c, X, U)
    CM.update_interactions!(c, X, U)
    g = gaps(c, X, U)
    @test c.projection_state.kind == CM.SIGNED_GAP

    # the records are not computed again in the same configuration
    record = c.contact_points[1]
    c.contact_points[1] = typeof(record)(record.active, record.primary_facet, record.gap + 1., record.JxW, record.ξ)
    @test gaps(c, X, U) != g
    CM.update_interactions!(c, X, U)
    @test gaps(c, X, U) == g

    @test energy(c, X, U) == fresh(energy, X, U)
    @test gaps(c, X, U) == g
    CM.update_friction_points!(friction, c, X, U)
    @test gaps(c, X, U) == g
    @test gaps(c, X, U2) == fresh(gaps, X, U2)
    @test energy(c, X, U2) == fresh(energy, X, U2)
    # fields changed in place
    U2[2, 1] += 1.e-3
    @test gaps(c, X, U2) == fresh(gaps, X, U2)
    X[2, 1] += 1.e-3
    @test gaps(c, X, U2) == fresh(gaps, X, U2)
end

function test_mortar_constructor()
    # one multiplier per vertex whatever the quadrature, also for quadratic facets
    for (type, dim, n) in ((:edge2, 2, 4), (:edge3, 2, 4), (:quad4, 3, 16), (:quad9, 3, 16), (:tri3, 3, 16), (:tri6, 3, 16))
        for q in (1, 2)
            _, c, _ = two_surface_problem(type, type, 0.; dim = dim, q_degree = q, discretization = CM.Mortar())
            @test CM.num_gaps(c) == n
            vertices = c.side_b.facets[axes(c.multipliers, 1), :]
            @test length(unique(vertices)) == n
            @test length(unique(zip(vertices, c.multipliers))) == n
        end
    end
    # hat functions are nodal at the facet vertices
    for el in (Edge{Lagrange, 1}(), Edge{Lagrange, 2}(), boundary_element(Tri{Lagrange, 1}(), 1), Quad{Lagrange, 2}(), Tri{Lagrange, 2}())
        domain = CM.SurfaceBasis(el).domain
        nv = CM._num_vertices(domain)
        @test reduce(hcat, CM._vertex_hats.(Ref(domain), CM.exodus_node_coordinates(el)[1:nv])) ≈ I(nv)
    end
    @test_throws ArgumentError two_surface_problem(:tri3, :tri3, 0.; dim = 3, q_degree = 3, discretization = CM.Mortar())
end

function test_contact_pair_constructor()
    pair = ContactPair("cs1", "cs2")
    @test pair.side_a == "cs1"
    @test pair.side_b == "cs2"
end

function test_surface_basis(el)
    basis = CM.SurfaceBasis(el)
    dom = basis.domain
    nodes = CM.exodus_node_coordinates(el)
    rfe_values(ξ) = ReferenceFiniteElements.shape_function_value(el, CM._rfe_point(dom, ξ))
    # nodal at the Exodus node locations
    for (j, ξ) in enumerate(nodes)
        @test CM.shape_function_values(basis, ξ) ≈ [i == j ? 1. : 0. for i in 1:length(nodes)] atol = 1.e-12
    end
    # and spans the same space as the element's own shape functions
    A = hcat([rfe_values(ξ) for ξ in nodes]...)
    for ξ in CM._sample_points(dom, 7)
        N = CM.shape_function_values(basis, ξ)
        @test A * N ≈ rfe_values(ξ) atol = 1.e-12
        @test sum(N) ≈ 1.
        # gradients against finite differences of the values
        ∇N = CM.shape_function_gradients(basis, ξ)
        for d in 1:length(ξ)
            e = SVector(ntuple(i -> i == d ? 1.e-6 : 0., length(ξ)))
            ∇N_fd = (CM.shape_function_values(basis, ξ + e) - CM.shape_function_values(basis, ξ - e)) / 2.e-6
            @test ∇N[:, d] ≈ ∇N_fd atol = 1.e-8
        end
    end
end

# compare the closest point projection with a dense sampling of the facet
function test_closest_point_projection(el, X::SMatrix{ND}) where ND
    basis = CM.SurfaceBasis(el)
    dom = basis.domain
    samples = CM._sample_points(dom, 40_000)
    for (k, dom_pt) in enumerate(CM._sample_points(dom, 20))
        # points around the facet, many of them project onto its boundary
        x_on = X * CM.shape_function_values(basis, 1.6 * (dom_pt - CM.centroid(dom)) + CM.centroid(dom))
        x = x_on + 0.3 * SVector{ND}(ntuple(i -> sin(3k + i), ND))
        ξ, B = CM.closest_point_projection(basis, X, x)
        @test CM.project_to_domain(dom, ξ) ≈ ξ
        d_cpp = norm(X * CM.shape_function_values(basis, ξ) - x)
        d_min = minimum(s -> norm(X * CM.shape_function_values(basis, s) - x), samples)
        @test d_cpp <= d_min + 1.e-12
        @test d_cpp >= d_min - 2.e-2
    end
end

function test_closest_point_projection()
    # straight, curved and warped facets
    test_closest_point_projection(Edge{Lagrange, 1}(), SMatrix{2, 2}(0., 0., 1., 0.2))
    test_closest_point_projection(Edge{Lagrange, 2}(), SMatrix{2, 3}(0., 0., 1., 0., 0.5, 0.2))
    test_closest_point_projection(
        boundary_element(Tri{Lagrange, 2}(), 1), SMatrix{2, 3}(0., 0., 1., 0., 0.5, 0.15)
    )
    test_closest_point_projection(Quad{Lagrange, 1}(), SMatrix{3, 4}(0., 0., 0., 1., 0., 0.1, 1.1, 1., 0.3, 0., 0.9, 0.))
    test_closest_point_projection(Tri{Lagrange, 1}(), SMatrix{3, 3}(0., 0., 0., 1., 0., 0.1, 0.2, 1., 0.3))
    X9 = SMatrix{3, 9}(
        0., 0., 0., 1., 0., 0., 1., 1., 0., 0., 1., 0.,
        0.5, 0., 0.1, 1., 0.5, 0.1, 0.5, 1., 0.1, 0., 0.5, 0.1, 0.5, 0.5, 0.2
    )
    test_closest_point_projection(Quad{Lagrange, 2}(), X9)
end

# analytic gap derivatives against finite differences of the true gap
# (re-projecting for every perturbation) for points that project inside a
# curved facet, onto one of its edges and onto one of its vertices
function test_gap_linearization(el, X::SMatrix{ND, NN}, ξ_targets, offset) where {ND, NN}
    basis = CM.SurfaceBasis(el)
    M = ND * (NN + 1)
    split(y) = (SVector{ND}(y[1:ND]), SMatrix{ND, NN}(y[ND + 1:end]))
    function gap(y)
        xq, xa = split(y)
        ξ, _ = CM.closest_point_projection(basis, xa, xq)
        return -norm(xq - xa * CM.shape_function_values(basis, ξ))
    end
    function linearization(y)
        xq, xa = split(y)
        ξ, B = CM.closest_point_projection(basis, xa, xq)
        return CM.GapLinearization(basis, xa, xq, ξ, B)
    end
    for ξt in ξ_targets
        # a point behind the surface near x(ξt)
        x_on, J = CM.surface_position_and_tangents(basis, X, SVector{length(ξt)}(ξt))
        n, _ = CM.normal_and_measure(J)
        xq = x_on - 0.05 * n + offset
        y = SVector{M}(vcat(xq, vec(X)))
        lin = linearization(y)
        ∇g = CM.gap_gradient(lin)
        @test ∇g ≈ fd_gradient(gap, Vector(y)) rtol = 1.e-6
        H = hcat([CM.gap_hessian_action(lin, setindex(zero(y), 1., j)) for j in 1:M]...)
        @test H ≈ H' atol = 1.e-10
        H_fd = fd_jacobian(z -> Vector(CM.gap_gradient(linearization(SVector{M}(z)))), Vector(y))
        @test H ≈ H_fd rtol = 1.e-5 atol = 1.e-7
    end
end

function test_gap_linearization()
    # curved edge: interior, beyond an end
    X3 = SMatrix{2, 3}(0., 0., 1., 0.1, 0.5, 0.15)
    test_gap_linearization(Edge{Lagrange, 2}(), X3, ([0.3], [-0.2]), SVector(0., 0.))
    test_gap_linearization(Edge{Lagrange, 2}(), X3, ([1.0],), SVector(0.15, 0.))
    # warped quad9: interior, beyond an edge, beyond a corner
    X9 = SMatrix{3, 9}(
        0., 0., 0., 1., 0., 0.1, 1., 1., 0., 0., 1., 0.1,
        0.5, 0., 0.1, 1., 0.5, 0.1, 0.5, 1., 0.1, 0., 0.5, 0.1, 0.5, 0.5, 0.2
    )
    test_gap_linearization(Quad{Lagrange, 2}(), X9, ([0.2, -0.3],), SVector(0., 0., 0.))
    test_gap_linearization(Quad{Lagrange, 2}(), X9, ([1.0, 0.1],), SVector(0.1, 0., 0.))
    test_gap_linearization(Quad{Lagrange, 2}(), X9, ([1.0, 1.0],), SVector(0.1, 0.1, 0.))
    # curved tri6: interior, beyond the hypotenuse
    X6 = SMatrix{3, 6}(0., 0., 0., 1., 0., 0.1, 0., 1., 0., 0.5, 0., 0.1, 0.5, 0.5, 0.15, 0., 0.5, 0.05)
    test_gap_linearization(Tri{Lagrange, 2}(), X6, ([0.25, 0.3],), SVector(0., 0., 0.))
    test_gap_linearization(Tri{Lagrange, 2}(), X6, ([0.5, 0.5],), SVector(0.1, 0.1, 0.))
end

# signed normal gap used as a constraint: derivatives against finite
# differences on both sides of the surface, exactly on it and past its edge
function test_signed_gap_linearization(el, X::SMatrix{ND, NN}, ξ_targets) where {ND, NN}
    basis = CM.SurfaceBasis(el)
    M = ND * (NN + 1)
    function linearization(y)
        xq, xa = SVector{ND}(y[1:ND]), SMatrix{ND, NN}(y[ND + 1:end])
        ξ, _ = CM.closest_point_projection(basis, xa, xq)
        return CM.SignedGapLinearization(basis, xa, xq, CM.extended_projection(basis, xa, xq, ξ))
    end
    for ξt in ξ_targets, g in (-0.05, 0., 0.05)
        x_on, J = CM.surface_position_and_tangents(basis, X, SVector{length(ξt)}(ξt))
        n, _ = CM.normal_and_measure(J)
        y = SVector{M}(vcat(x_on + g * n, vec(X)))
        lin = linearization(y)
        @test lin.g ≈ g atol = 1.e-12
        @test CM.gap_gradient(lin) ≈ fd_gradient(z -> linearization(z).g, Vector(y)) rtol = 1.e-6
        H = hcat([CM.gap_hessian_action(lin, setindex(zero(y), 1., j)) for j in 1:M]...)
        @test H ≈ H' atol = 1.e-10
        @test H ≈ fd_jacobian(z -> Vector(CM.gap_gradient(linearization(SVector{M}(z)))), Vector(y)) rtol = 1.e-5 atol = 1.e-7
    end
end

function test_signed_gap_linearization()
    test_signed_gap_linearization(
        Edge{Lagrange, 1}(), SMatrix{2, 2}(0., 0., 1., 0.2), ([0.3], [1.2])
    )
    test_signed_gap_linearization(
        Edge{Lagrange, 2}(), SMatrix{2, 3}(0., 0., 1., 0.1, 0.5, 0.15), ([0.3], [1.1])
    )
    test_signed_gap_linearization(
        Quad{Lagrange, 1}(), SMatrix{3, 4}(0., 0., 0., 1., 0., 0.1, 1.1, 1., 0.3, 0., 0.9, 0.),
        ([0.2, -0.3], [1.1, 0.2])
    )
    X6 = SMatrix{3, 6}(0., 0., 0., 1., 0., 0.1, 0., 1., 0., 0.5, 0., 0.1, 0.5, 0.5, 0.15, 0., 0.5, 0.05)
    test_signed_gap_linearization(Tri{Lagrange, 2}(), X6, ([0.25, 0.3],))
end

# OptimiSM's smooth_distance for two edges, with the derivatives by ForwardDiff
function smooth_distance(y, τ)
    xq, e = y[1:2], (reshape(y[3:6], 2, 2), reshape(y[7:10], 2, 2))
    cross(a, b) = a[1] * b[2] - a[2] * b[1]
    n = map(x -> (t = x[:, 2] - x[:, 1]; [t[2], -t[1]] / sqrt(t' * t)), e)
    area(a, b, c) = cross(b - a, c - a) / 2
    s = area(e[1][:, 1], e[1][:, 2], e[2][:, 1]) + area(e[2][:, 1], e[2][:, 2], e[1][:, 1]) > 0 ? -1. : 1.
    a, b = s * dot(n[1], xq - e[1][:, 1]), s * dot(n[2], xq - e[2][:, 1])
    ε = abs(cross(n[1], n[2])) * τ
    return s * (abs(a - b) < ε ? (a * b - (a + b - ε)^2 / 4) / ε : min(a, b))
end

function test_smoothed_gap_linearization()
    basis = CM.SurfaceBasis(Edge{Lagrange, 1}())
    τ = 0.3
    n_blended = 0
    for tip in (0.2, -0.2), x in (0.2, 0.9, 1., 1.05, 1.7), dy in (-0.03, 0.04)
        edges = [1., tip, 0., 0., 2., 0.1, 1., tip]
        y = SVector{10}(vcat([x, tip + dy], edges))
        x0, x1 = SMatrix{2, 2}(y[3:6]), SMatrix{2, 2}(y[7:10])
        xq = SVector{2}(y[1:2])
        ξ0, ξ1 = (CM.extended_projection(basis, xa, xq, SVector(0.5)) for xa in (x0, x1))
        lin = CM.SmoothedGapLinearization(basis, x0, x1, xq, ξ0, ξ1, τ)
        n_blended += lin.dg[3] != 0.
        f(z) = smooth_distance(z, τ)
        H = hcat([CM.gap_hessian_action(lin, setindex(zero(y), 1., j)) for j in 1:10]...)
        @test lin.g ≈ f(Vector(y)) atol = 1.e-14
        @test CM.gap_gradient(lin) ≈ ForwardDiff.gradient(f, Vector(y)) rtol = 1.e-10
        @test H ≈ ForwardDiff.hessian(f, Vector(y)) rtol = 1.e-9
    end
    @test 0 < n_blended < 20
end

# assembled derivatives of the smoothed gaps against finite differences
function test_smoothed_gap_assembly()
    Random.seed!(2)
    X, c, _ = two_surface_problem(:edge2, :edge2, 0.02; n_a = 5, n_b = 4)
    c = nearest_smoothed_cache(c)
    U = H1Field(5.e-2 * randn(size(X)))
    CM.update_interactions!(c, X, U)
    gaps(u) = vec(copy(CM.signed_gaps!(zeros(size(c.contact_points)), c, X, u, 1.)))
    g = gaps(U)
    @test g != vec(CM.signed_gaps!(
        zeros(size(c.contact_points)), (d = nearest_smoothed_cache(c; gap_smoothing = 0.); CM.update_interactions!(d, X, U); d),
        X, U, 1.
    ))
    w, V = randn(size(c.contact_points)), H1Field(randn(size(X)))
    function force(u)
        gaps(u)
        return vec(CM.gap_vjp!(H1Field(zeros(size(X))), c, X, u, w))
    end
    h = 1.e-6
    dir(s) = H1Field(U + s * V)
    @test force(U) ≈ fd_gradient(u -> dot(vec(w), gaps(u)), U) rtol = 1.e-6
    gaps(U)
    @test vec(CM.gap_jvp!(zeros(size(w)), c, X, U, V)) ≈ (gaps(dir(h)) - gaps(dir(-h))) / 2h rtol = 1.e-6
    gaps(U)
    @test vec(CM.gap_hvp!(H1Field(zeros(size(X))), c, X, U, w, V)) ≈ (force(dir(h)) - force(dir(-h))) / 2h rtol = 1.e-5

    # nearest facets by node distance, in order
    x = X + U
    dist(a, b) = minimum(norm(x[:, i] - x[:, j]) for i in c.side_a.facets[:, a], j in c.side_b.facets[:, b])
    for b in axes(c.side_b.facets, 2)
        @test c.interactions[:, b] == sortperm([dist(a, b) for a in axes(c.side_a.facets, 2)])[1:3]
    end

    X, c, _ = two_surface_problem(:edge3, :edge2, 0.02)
    @test_throws ArgumentError nearest_smoothed_cache(c)
end

# assembled derivatives of the gaps blended in 3D against finite differences
function test_patch_gap_assembly(type_a, type_b)
    Random.seed!(4)
    X, c, _ = two_surface_problem(type_a, type_b, 0.02; dim = 3, n_a = 3, n_b = 3, q_degree = 2)
    smoothed(τ) = CM.ContactPairCache(c.side_a, c.side_b; gap_smoothing = τ)
    c, sharp = smoothed(0.1), smoothed(0.)
    gaps(u, cache = c) = vec(copy(CM.signed_gaps!(zeros(size(c.contact_points)), cache, X, u, 1.)))

    # a flat surface stays as it is
    U = H1Field(zeros(size(X)))
    CM.update_interactions!(c, X, U)
    @test gaps(U) ≈ fill(-0.02, length(c.contact_points)) rtol = 1.e-12

    U = H1Field(1.e-2 * randn(size(X)))
    CM.update_interactions!(c, X, U)
    CM.update_interactions!(sharp, X, U)
    g = gaps(U)
    K = size(c.smoothing_facets, 1) ÷ size(c.contact_points, 1)
    num_blended = count(>(0), reshape(c.smoothing_facets, K, :), dims = 1)
    @test maximum(num_blended) > 2
    @test g[vec(num_blended .== 1)] ≈ gaps(U, sharp)[vec(num_blended .== 1)] rtol = 1.e-12
    @test !(g ≈ gaps(U, sharp))

    w, V = randn(size(c.contact_points)), H1Field(randn(size(X)))
    function force(u)
        gaps(u)
        return vec(CM.gap_vjp!(H1Field(zeros(size(X))), c, X, u, w))
    end
    h = 1.e-7
    dir(s) = H1Field(U + s * V)
    dg = (gaps(dir(h)) - gaps(dir(-h))) / 2h
    df = (force(dir(h)) - force(dir(-h))) / 2h
    f = force(U)
    Jv = CM.gap_jvp!(zeros(size(w)), c, X, U, V)
    Hv = vec(CM.gap_hvp!(H1Field(zeros(size(X))), c, X, U, w, V))
    @test vec(Jv) ≈ dg rtol = 1.e-6
    @test dot(f, vec(V)) ≈ dot(w, Jv) rtol = 1.e-10
    @test Hv ≈ df rtol = 1.e-5
    n = length(U)
    function dense((Is, Js, Vs), m)
        A = zeros(m, n)
        foreach((i, j, v) -> A[i, j] += v, Is, Js, Vs)
        return A
    end
    @test dense(CM.gap_jacobian_coo(c, X, U), length(w)) * vec(V) ≈ vec(Jv) rtol = 1.e-10
    H = dense(CM.gap_hessian_coo(c, X, U, w), n)
    @test H ≈ H' rtol = 1.e-10
    @test H * vec(V) ≈ Hv rtol = 1.e-10

    # only the facets that a point uses have entries, one block per group
    used = [n for (n, p) in zip(num_blended, c.contact_points) if p.active]
    @test length(unique(used)) > 1
    L(n) = CM._num_local_dofs(c.side_a.basis, c.side_b.basis, ntuple(_ -> 0, n))
    @test length(CM.gap_hessian_coo(c, X, U, w)[3]) == sum(n -> L(n)^2, used)
    @test isempty(CM.gap_hessian_coo(c, X, U, zero(w))[3])
end

# slide a point over a bump, across edges, vertices and along the rim: the
# gap and its gradient have no jumps, unlike without smoothing
function test_patch_gap_continuity(type)
    X, facets = plane_surface(type, 0., 2., 4, 0., 2., 4, 0.)
    X[3, :] .= 0.1 .* cos.(1.3 .* X[1, :]) .* cos.(1.7 .* X[2, :])
    n_a = size(X, 2)
    X = H1Field(hcat(X, [0. 0. 1.e-3; 0. 1.e-3 0.; 0. 0. 0.]))
    side_a = CM.ContactSurface(_surface_element[type], facets)
    side_b = CM.ContactSurface(Tri{Lagrange, 1}(), reshape(n_a .+ [1, 2, 3], 3, 1); q_degree = 1)
    # largest jump of the gap and its gradient between points 1e-6 apart
    function jump(x0, x1, τ)
        cache = CM.ContactPairCache(side_a, side_b; gap_smoothing = τ)
        function evaluate(s)
            U = H1Field(zeros(size(X)))
            U[:, n_a + 1:end] .= x0 + s * (x1 - x0)
            CM.update_interactions!(cache, X, U)
            g = CM.signed_gaps!(zeros(1, 1), cache, X, U, NaN)
            return vcat(vec(g), vec(CM.gap_vjp!(H1Field(zeros(size(X))), cache, X, U, ones(1, 1))))
        end
        # bisect the interval with the largest change
        worst = 0.
        for s in range(0., 1., length = 101)[1:end - 1]
            lo, hi = s, s + 0.01
            v_lo, v_hi = evaluate(lo), evaluate(hi)
            while hi - lo > 1.e-6
                mid = (lo + hi) / 2
                v = evaluate(mid)
                if norm(v - v_lo) > norm(v_hi - v)
                    hi, v_hi = mid, v
                else
                    lo, v_lo = mid, v
                end
            end
            worst = max(worst, norm(v_hi - v_lo))
        end
        return worst
    end
    z = 0.1 * cos(1.3) * cos(1.7)
    paths = (
        ([0.4, 0.3, 0.05], [1.6, 1.7, z]),    # near the vertex at (1, 1)
        ([0.45, 0.52, 0.06], [1.6, 0.48, 0.]), # along an edge
        ([0.3, -0.02, 0.1], [1.7, -0.02, -0.06]) # past the rim
    )
    for (x0, x1) in paths
        @test jump(x0, x1, 0.1) < 1.e-4
        @test jump(x0, x1, 0.) > 1.e-3
    end
end

# the BVH search finds a superset of the facets whose grown bounding boxes
# overlap and every pair it finds does overlap
function test_search_against_brute_force(dim)
    Random.seed!(1234)
    if dim == 2
        X, cache, _ = two_surface_problem(:edge2, :edge2, 0.01; n_a = 17, n_b = 11)
    else
        X, cache, _ = two_surface_problem(:quad4, :tri3, 0.01; dim = 3, n_a = 9, n_b = 7)
    end
    U = H1Field(0.02 * randn(size(X)))
    CM.update_interactions!(cache, X, U)
    boxes_a, boxes_b = cache.boxes_a, cache.boxes_b
    overlap(p, q) = all(p.lo .<= q.up) && all(q.lo .<= p.up)
    for b in axes(cache.interactions, 2)
        brute = sort([a for a in eachindex(boxes_a) if overlap(boxes_a[a], boxes_b[b])])
        found = sort(filter(>(0), cache.interactions[:, b]))
        @test cache.num_interactions[b] == length(brute)
        @test found == brute
    end
end

function test_flat_penetration(type_a, type_b, dim; kwargs...)
    δ = 1.e-2
    κ = 1.e3
    form = CM.PenaltyContact(κ)
    X, cache, area = two_surface_problem(type_a, type_b, δ; dim = dim, kwargs...)
    U = H1Field(zeros(size(X)))
    CM.update_interactions!(cache, X, U)
    gaps = CM.contact_gaps(cache, X, U)
    @test all(isfinite, gaps)
    @test all(g -> isapprox(g, -δ; atol = 1.e-12), gaps)
    @test CM.contact_energy(form, cache, X, U) ≈ 0.5 * κ * δ^2 * area rtol = 1.e-10

    # force balance: equal and opposite resultants of magnitude κ δ A
    R = H1Field(zeros(size(X)))
    CM.assemble_contact_vector!(R, form, cache, X, U)
    n_a = size(X, 2) - length(unique(cache.side_b.facets))
    R_a = vec(sum(R[:, 1:n_a], dims = 2))
    R_b = vec(sum(R[:, n_a + 1:end], dims = 2))
    @test R_a + R_b ≈ zeros(dim) atol = 1.e-10
    @test R_b[dim] ≈ -κ * δ * area rtol = 1.e-8

    # separated surfaces: positive gaps and no energy or force
    X, cache, _ = two_surface_problem(type_a, type_b, -δ; dim = dim, kwargs...)
    CM.update_interactions!(cache, X, U)
    gaps = CM.contact_gaps(cache, X, U)
    @test all(g -> isapprox(g, δ; atol = 1.e-12), gaps)
    @test CM.contact_energy(form, cache, X, U) == 0.
    R = H1Field(zeros(size(X)))
    CM.assemble_contact_vector!(R, form, cache, X, U)
    @test norm(R) == 0.
    @test iszero(CM.contact_stiffness(form, cache, X, U))
end

function test_derivatives(type_a, type_b, dim; form = CM.PenaltyContact(1.e2), kwargs...)
    Random.seed!(42)
    X, cache, _ = two_surface_problem(type_a, type_b, 0.02; dim = dim, n_a = 3, n_b = 2, kwargs...)
    U = H1Field(2.e-3 * randn(size(X)))
    CM.update_interactions!(cache, X, U)
    energy(u) = CM.contact_energy(form, cache, X, u)
    function residual(u)
        R = H1Field(zeros(size(X)))
        CM.assemble_contact_vector!(R, form, cache, X, u)
        return vec(R)
    end
    R = residual(U)
    @test norm(R) > 0.
    @test R ≈ fd_gradient(energy, U) rtol = 1.e-6

    K = CM.contact_stiffness(form, cache, X, U)
    @test Matrix(K) ≈ Matrix(K)' rtol = 1.e-10
    @test Matrix(K) ≈ fd_jacobian(residual, U) rtol = 1.e-6

    V = H1Field(randn(size(X)))
    Hv = H1Field(zeros(size(X)))
    CM.assemble_contact_matrix_action!(Hv, form, cache, X, U, V)
    @test vec(Hv) ≈ K * vec(V) rtol = 1.e-10
end

# OptimiSM's barrier: κ (1/ĝ + ĝ - 2) with ĝ = 1 + g/δ in overlap, infinite
# once the overlap reaches δ and a penalty of 2κ/δ² for small overlaps.
function test_barrier_density()
    κ, δ = 2.5, 0.1
    form = CM.BarrierContact(κ, δ)
    @test form isa CM.BarrierContact{Float64}
    @test_throws ArgumentError CM.BarrierContact(1., 0.)
    for g in (-0.09, -0.05, -0.01, -1.e-4)
        ĝ = 1. + g / δ
        @test CM.energy_density(form, g) ≈ κ * (1. / ĝ + ĝ - 2.)
        de, d2e = CM.energy_density_derivatives(form, g)
        @test de ≈ ForwardDiff.derivative(x -> CM.energy_density(form, x), g)
        @test d2e ≈ ForwardDiff.derivative(x -> CM.energy_density_derivatives(form, x)[1], g)
        @test CM.contact_pressure(form, g) ≈ -de
        @test CM.contact_pressure(form, g) > 0.
    end
    for g in (0., 1.e-3, Inf)
        @test CM.energy_density(form, g) == 0.
        @test CM.energy_density_derivatives(form, g) == (0., 0.)
    end
    @test CM.energy_density(form, -δ) == Inf
    @test CM.energy_density(form, -2δ) == Inf
    g = -1.e-5
    @test CM.energy_density(form, g) ≈ CM.energy_density(CM.PenaltyContact(2κ / δ^2), g) rtol = 1.e-3
end

# flat overlap below and beyond the barrier
function test_barrier_flat_penetration()
    κ, δ = 1., 0.05
    form = CM.BarrierContact(κ, δ)
    for pen in (0.01, 0.04)
        X, cache, area = two_surface_problem(:edge2, :edge3, pen)
        U = H1Field(zeros(size(X)))
        CM.update_interactions!(cache, X, U)
        ĝ = 1. - pen / δ
        @test CM.contact_energy(form, cache, X, U) ≈ κ * (1. / ĝ + ĝ - 2.) * area rtol = 1.e-10
        R = CM.assemble_contact_vector!(H1Field(zeros(size(X))), form, cache, X, U)
        @test vec(sum(R, dims = 2)) ≈ zeros(2) atol = 1.e-10 * norm(R)
    end
    X, cache, _ = two_surface_problem(:edge2, :edge2, 1.5 * δ)
    U = H1Field(zeros(size(X)))
    CM.update_interactions!(cache, X, U)
    @test CM.contact_energy(form, cache, X, U) == Inf
end

# Boundary of the strip [0, L] x [0, t] as one closed surface of edges with
# outward normals (counterclockwise), n edges on each long side.
function strip_surface(L, t, n)
    xs = range(0., L, length = n + 1)
    coords = hcat([[x, 0.] for x in xs]..., [[x, t] for x in reverse(xs)]...)
    nn = size(coords, 2)
    facets = hcat([[i, mod1(i + 1, nn)] for i in 1:nn]...)
    return coords, facets
end

# A strip thinner than its edges paired with itself: the search sees the
# opposite face of the strip, but nothing is in contact through the thickness
# and a facet is never a candidate of itself or its neighbors.
function test_self_contact_thin_wall()
    form = CM.PenaltyContact(1.e2)
    coords, facets = strip_surface(2., 0.1, 8)
    surf = CM.ContactSurface(Edge{Lagrange, 1}(), facets)
    cache = CM.ContactPairCache(surf, surf)
    X = H1Field(coords)
    U = H1Field(zero(coords))
    @test CM.update_interactions!(cache, X, U) == 0
    @test sum(cache.num_interactions) > 0
    for b in axes(cache.interactions, 2), a in cache.interactions[:, b]
        a == 0 && continue
        @test isempty(intersect(facets[:, a], facets[:, b]))
    end
    @test all(>(0.), CM.contact_gaps(cache, X, U))
    @test CM.contact_energy(form, cache, X, U) == 0.

    # squeezing the strip thinner still gives no contact through it
    U = H1Field(vcat(zeros(1, size(X, 2)), -0.5 * coords[2:2, :]))
    CM.update_interactions!(cache, X, U)
    @test CM.contact_energy(form, cache, X, U) == 0.
end

# Two penetrating surfaces joined into one surface paired with itself: each
# side is projected onto the other (two passes), so the energy is that of the
# pair plus the pair with its sides swapped.
function test_self_contact_two_pass()
    Random.seed!(7)
    δ, κ = 1.e-2, 1.e3
    form = CM.PenaltyContact(κ)
    X, pair, _ = two_surface_problem(:edge2, :edge2, δ; n_a = 4, n_b = 3)
    facets = hcat(pair.side_a.facets, pair.side_b.facets)
    surf = CM.ContactSurface(Edge{Lagrange, 1}(), facets)
    cache = CM.ContactPairCache(surf, surf)
    swapped = CM.ContactPairCache(pair.side_b, pair.side_a)
    U = H1Field(zeros(size(X)))
    CM.update_interactions!(cache, X, U)
    CM.update_interactions!(pair, X, U)
    CM.update_interactions!(swapped, X, U)
    E_pair, E_swapped = CM.contact_energy(form, pair, X, U), CM.contact_energy(form, swapped, X, U)
    @test E_pair > 0. && E_swapped > 0.
    @test CM.contact_energy(form, cache, X, U) ≈ E_pair + E_swapped rtol = 1.e-10

    U = H1Field(2.e-3 * randn(size(X)))
    CM.update_interactions!(cache, X, U)
    energy(u) = CM.contact_energy(form, cache, X, u)
    residual(u) = vec(CM.assemble_contact_vector!(H1Field(zeros(size(X))), form, cache, X, u))
    R = residual(U)
    @test norm(R) > 0.
    @test vec(sum(reshape(R, 2, :), dims = 2)) ≈ zeros(2) atol = 1.e-10 * norm(R)
    @test R ≈ fd_gradient(energy, U) rtol = 1.e-6
    K = CM.contact_stiffness(form, cache, X, U)
    @test Matrix(K) ≈ fd_jacobian(residual, U) rtol = 1.e-6
end

function test_friction_potential()
    μ, s = 0.3, 1.e-2
    model = CM.CoulombFriction(μ, s)
    @test_throws ArgumentError CM.CoulombFriction(-0.1, 1.e-3)
    @test_throws ArgumentError CM.CoulombFriction(0.3, 0.)
    ψ(r) = CM.friction_potential(model, r)
    @test ψ(0.) == 0.
    @test ψ(s) ≈ μ * s / 2
    @test ψ(3s) ≈ μ * 2.5 * s
    @test CM.friction_potential_derivatives(model, 0.) == (μ / s, 0.)
    for r in (0.2s, 0.9s, 1.1s, 5s)
        α, β = CM.friction_potential_derivatives(model, r)
        @test α * r ≈ ForwardDiff.derivative(ψ, r)
        @test α * r <= μ * (1. + eps())
        @test β * r ≈ ForwardDiff.derivative(x -> CM.friction_potential_derivatives(model, x)[1], r) atol = 1.e-12
    end
end

# friction cache with slip measured from and normal forces taken at X + U
function friction_cache(model, form, cache, X, U)
    friction = CM.FrictionCache(model, cache)
    CM.update_interactions!(cache, X, U)
    CM.update_friction_points!(friction, cache, X, U)
    @test !CM.update_normal_forces!(friction, form, cache, X, U)
    @test CM.update_normal_forces!(friction, form, cache, X, U)
    return friction
end

# rigid motions of the secondary body from a flat penetration
function test_friction_rigid_motion(type_a, type_b, dim; kwargs...)
    δ, κ, μ, s_reg = 1.e-2, 1.e3, 0.3, 1.e-4
    form = CM.PenaltyContact(κ)
    X, cache, area = two_surface_problem(type_a, type_b, δ; dim = dim, kwargs...)
    U = H1Field(zeros(size(X)))
    friction = friction_cache(CM.CoulombFriction(μ, s_reg), form, cache, X, U)
    nodes_b = unique(cache.side_b.facets)
    nodes_a = setdiff(axes(X, 2), nodes_b)
    N = κ * δ * area
    @test sum(friction.normal_forces) ≈ N rtol = 1.e-10
    residual(U) = CM.assemble_contact_vector!(H1Field(zeros(size(X))), friction, cache, X, U)

    # nothing without motion, or for motion along the normal
    @test CM.contact_energy(friction, cache, X, U) ≈ 0. atol = 1.e-14
    @test norm(residual(U)) < 1.e-10
    U[dim, nodes_b] .= 0.02
    @test CM.contact_energy(friction, cache, X, U) ≈ 0. atol = 1.e-14

    # sticking and slipping, with opposite forces on the two bodies
    slip_direction = dim == 2 ? [1.] : [0.6, -0.8]
    for d in (0.5 * s_reg, 0.1)
        U = H1Field(zeros(size(X)))
        U[1:dim - 1, nodes_b] .= d * slip_direction
        ψ, f = d < s_reg ? (d^2 / (2 * s_reg), d / s_reg) : (d - s_reg / 2, 1.)
        @test CM.contact_energy(friction, cache, X, U) ≈ μ * N * ψ rtol = 1.e-8
        R = residual(U)
        R_b = vec(sum(R[:, nodes_b], dims = 2))
        @test R_b[1:dim - 1] ≈ μ * N * f * slip_direction rtol = 1.e-8
        @test vec(sum(R[:, nodes_a], dims = 2)) ≈ -R_b rtol = 1.e-8
    end

    # moving and rotating both bodies together is not slip
    Q = Matrix(1. * I, dim, dim)
    Q[[1, dim], [1, dim]] = [cos(0.4) -sin(0.4); sin(0.4) cos(0.4)]
    U = H1Field(Q * Matrix(X) .+ 0.3 .- Matrix(X))
    @test CM.contact_energy(friction, cache, X, U) ≈ 0. atol = 1.e-14
end

# consistent derivatives for a noisy slip that sticks or slides
function test_friction_derivatives(type_a, type_b, dim, s_reg; kwargs...)
    Random.seed!(11)
    form = CM.PenaltyContact(1.e2)
    X, cache, _ = two_surface_problem(type_a, type_b, 0.02; dim = dim, n_a = 3, n_b = 2, kwargs...)
    U = H1Field(2.e-3 * randn(size(X)))
    friction = friction_cache(CM.CoulombFriction(0.4, s_reg), form, cache, X, U)
    # no slip at the start of the step even though the two normals differ
    @test CM.contact_energy(friction, cache, X, U) ≈ 0. atol = 1.e-14

    U = H1Field(U + 5.e-3 * randn(size(X)))
    U[1:dim - 1, unique(cache.side_b.facets)] .+= 0.03
    energy(u) = CM.contact_energy(friction, cache, X, u)
    residual(u) = vec(CM.assemble_contact_vector!(H1Field(zeros(size(X))), friction, cache, X, u))
    R = residual(U)
    @test norm(R) > 0.
    @test R ≈ fd_gradient(energy, U) rtol = 1.e-6
    K = CM.contact_stiffness(friction, cache, X, U)
    @test Matrix(K) ≈ Matrix(K)' rtol = 1.e-10
    @test Matrix(K) ≈ fd_jacobian(residual, U) rtol = 1.e-5
    V = H1Field(randn(size(X)))
    Hv = CM.assemble_contact_matrix_action!(H1Field(zeros(size(X))), friction, cache, X, U, V)
    @test vec(Hv) ≈ K * vec(V) rtol = 1.e-10
end

# facet normals of mesh sidesets point out of the (convex) domain
function test_mesh_surface_normals(mesh_file)
    mesh = UnstructuredMesh(mesh_file)
    X = H1Field(mesh.nodal_coords)
    U = H1Field(zero(X))
    center = vec(sum(X, dims = 2)) / size(X, 2)
    for sset in keys(mesh.sideset_sides)
        surf = CM.ContactSurface(mesh, sset)
        @test CM.num_facets(surf) == length(mesh.sideset_sides[sset])
        ξc = CM.centroid(surf.basis.domain)
        for f in 1:CM.num_facets(surf)
            x = CM.facet_coordinates(surf, X, U, f)
            x_c, J = CM.surface_position_and_tangents(surf.basis, x, ξc)
            n, _ = CM.normal_and_measure(J)
            @test dot(n, x_c - center) > 0.
        end
    end
end

# push the top block of the two block mesh down onto the bottom block
function test_two_block_mesh()
    mesh = UnstructuredMesh(Base.source_dir() * "/two_block_tri3_mesh.exo")
    X = mesh.nodal_coords
    form = CM.PenaltyContact(1.e3)
    caches = CM.create_contact_pair_caches(mesh, [ContactPair("interface_bottom", "interface_top")])
    @test caches isa Vector
    @test isconcretetype(eltype(caches))
    cache = only(caches)
    @test CM.spatial_dimension(cache) == 2

    U = H1Field(zeros(size(X)))
    CM.update_interactions!(caches, X, U)
    gaps = CM.contact_gaps(cache, X, U)
    @test all(isfinite, gaps)
    g0 = minimum(gaps)
    @test g0 > -1.e-8

    # rigidly move the block holding the secondary surface down by δ past touching
    δ = 1.e-3
    top_nodes = unique(cache.side_b.facets)
    block_nodes = [unique(vec(c)) for c in values(mesh.element_conns)]
    top_block = only(filter(nodes -> !isempty(intersect(nodes, top_nodes)), block_nodes))
    U[2, top_block] .= -(δ + g0)
    CM.update_interactions!(caches, X, U)
    gaps = CM.contact_gaps(cache, X, U)
    @test all(isfinite, gaps)

    # the energy matches the gap field integrated over the secondary surface
    side_b = cache.side_b
    expected = 0.
    for b in 1:CM.num_facets(side_b)
        x = CM.facet_coordinates(side_b, X, U, b)
        for q in 1:CM.num_quadrature_points(side_b)
            _, J = CM.surface_position_and_tangents(side_b.basis, x, CM.quadrature_point(side_b, q))
            _, dA = CM.normal_and_measure(J)
            expected += CM.energy_density(form, gaps[q, b]) * dA * CM.quadrature_weight(side_b, q)
        end
    end
    E = CM.contact_energy(form, caches, X, U)
    @test E ≈ expected
    @test E > 0.

    R = H1Field(zeros(size(X)))
    CM.assemble_contact_vector!(R, form, caches, X, U)
    @test vec(sum(R, dims = 2)) ≈ zeros(2) atol = 1.e-10 * norm(R)
    # the bottom block is pushed down and the top block up
    @test sum(R[2, top_block]) < 0.
end

# Pairs of different element types padded into one concretely typed vector
# give the same results as each pair on its own.
function test_mixed_pair_caches()
    Random.seed!(3)
    form = CM.PenaltyContact(1.e2)
    X1, c1, _ = two_surface_problem(:quad4, :quad4, 0.02; dim = 3, n_a = 3, n_b = 2)
    X2, c2, _ = two_surface_problem(:tri6, :quad9, 0.02; dim = 3, n_a = 2, n_b = 2, q_degree = 3)
    @test typeof(c1) != typeof(c2)

    n1 = size(X1, 2)
    shift(s) = CM.ContactSurface(s.basis, s.quadrature_points, s.quadrature_weights, s.facets .+ n1)
    surfs = CM.pad_surfaces([c1.side_a, c1.side_b, shift(c2.side_a), shift(c2.side_b)])
    caches = [CM.ContactPairCache(surfs[1], surfs[2]), CM.ContactPairCache(surfs[3], surfs[4])]
    @test isconcretetype(eltype(caches))
    @test CM.num_nodes_per_facet(caches[1].side_a) == 4
    @test CM.num_nodes_per_facet(caches[2].side_b) == 9

    U1 = H1Field(2.e-3 * randn(size(X1)))
    U2 = H1Field(2.e-3 * randn(size(X2)))
    X = H1Field(hcat(X1, X2))
    U = H1Field(hcat(U1, U2))
    CM.update_interactions!(c1, X1, U1)
    CM.update_interactions!(c2, X2, U2)
    @test (@inferred CM.update_interactions!(caches, X, U)) == 0

    E1, E2 = CM.contact_energy(form, c1, X1, U1), CM.contact_energy(form, c2, X2, U2)
    @test E1 > 0. && E2 > 0.
    @test (@inferred CM.contact_energy(form, caches, X, U)) ≈ E1 + E2 rtol = 1.e-12

    residual(c, X, U) = vec(CM.assemble_contact_vector!(H1Field(zeros(size(X))), form, c, X, U))
    R = @inferred CM.assemble_contact_vector!(H1Field(zeros(size(X))), form, caches, X, U)
    @test vec(R) ≈ vcat(residual(c1, X1, U1), residual(c2, X2, U2)) rtol = 1.e-12

    K = CM.contact_stiffness(form, caches, X, U)
    K1, K2 = CM.contact_stiffness(form, c1, X1, U1), CM.contact_stiffness(form, c2, X2, U2)
    @test Matrix(K) ≈ cat(Matrix(K1), Matrix(K2); dims = (1, 2)) rtol = 1.e-12

    V = H1Field(randn(size(X)))
    Hv = @inferred CM.assemble_contact_matrix_action!(H1Field(zeros(size(X))), form, caches, X, U, V)
    @test vec(Hv) ≈ K * vec(V) rtol = 1.e-10
end

@testset "ContactPair" begin
    test_contact_pair_constructor()
end

@testset "Surface bases" begin
    for el in (
        Edge{Lagrange, 1}(), Edge{Lagrange, 2}(),
        boundary_element(Tri{Lagrange, 1}(), 1), boundary_element(Tri{Lagrange, 2}(), 1),
        Quad{Lagrange, 1}(), Quad{Lagrange, 2}(),
        Tri{Lagrange, 1}(), Tri{Lagrange, 2}()
    )
        test_surface_basis(el)
    end
end

@testset "Closest point projection" begin
    test_closest_point_projection()
end

@testset "Gap linearization" begin
    test_gap_linearization()
    test_signed_gap_linearization()
    test_smoothed_gap_linearization()
    test_smoothed_gap_assembly()
    for (a, b) in ((:quad4, :quad4), (:tri3, :quad4), (:tri6, :tri3), (:quad9, :quad4))
        test_patch_gap_assembly(a, b)
    end
    test_patch_gap_continuity(:quad4)
    test_patch_gap_continuity(:tri3)
end

@testset "Contact search" begin
    test_search_against_brute_force(2)
    test_search_against_brute_force(3)
end

@testset "Flat penetration" begin
    for (a, b) in ((:edge2, :edge2), (:edge2, :edge3), (:edge3, :edge2), (:edge3, :edge3))
        test_flat_penetration(a, b, 2)
    end
    for (a, b) in ((:quad4, :quad4), (:quad4, :tri3), (:tri3, :quad9), (:quad9, :tri6), (:tri6, :quad4))
        test_flat_penetration(a, b, 3)
    end
end

@testset "Derivatives" begin
    for (a, b) in ((:edge2, :edge2), (:edge3, :edge2), (:edge2, :edge3))
        test_derivatives(a, b, 2)
    end
    for (a, b) in ((:quad4, :quad4), (:tri3, :quad4), (:quad9, :tri3), (:tri6, :quad4))
        test_derivatives(a, b, 3)
    end
end

@testset "Barrier contact" begin
    test_barrier_density()
    test_barrier_flat_penetration()
    form = CM.BarrierContact(1., 0.05)
    test_derivatives(:edge2, :edge2, 2; form = form)
    test_derivatives(:edge3, :edge2, 2; form = form)
    test_derivatives(:quad4, :tri3, 3; form = form)
end

@testset "Friction" begin
    test_friction_potential()
    for (a, b) in ((:edge2, :edge2), (:edge2, :edge3), (:edge3, :edge2))
        test_friction_rigid_motion(a, b, 2)
    end
    for (a, b) in ((:quad4, :tri3), (:tri6, :quad9))
        test_friction_rigid_motion(a, b, 3)
    end
    for s_reg in (1., 1.e-3)
        test_friction_derivatives(:edge2, :edge2, 2, s_reg)
        test_friction_derivatives(:edge2, :edge3, 2, s_reg)
        test_friction_derivatives(:quad4, :tri3, 3, s_reg)
        test_friction_derivatives(:tri6, :quad4, 3, s_reg)
    end
end

@testset "Self contact" begin
    test_self_contact_thin_wall()
    test_self_contact_two_pass()
end

@testset "Mixed contact pair caches" begin
    test_mixed_pair_caches()
end

@testset "Mesh contact surfaces" begin
    test_mesh_surface_normals(Base.source_dir() * "/mesh/patch_test_mesh_quad4.g")
    test_mesh_surface_normals(Base.source_dir() * "/mesh/patch_test_mesh_quad9.g")
    test_mesh_surface_normals(Base.source_dir() * "/../examples/mechanics/cube/cube.g")
    test_two_block_mesh()
end

@testset "Projection reuse" begin
    test_projection_reuse()
    test_projection_reuse(; discretization = CM.Mortar())
end

@testset "Mortar" begin
    mortar = (; discretization = CM.Mortar())
    test_mortar_constructor()
    for (a, b) in ((:edge2, :edge2), (:edge2, :edge3), (:edge3, :edge2))
        test_mortar_gaps(a, b, 2)
        test_flat_penetration(a, b, 2; mortar...)
        test_derivatives(a, b, 2; mortar...)
        test_friction_rigid_motion(a, b, 2; mortar...)
        test_friction_derivatives(a, b, 2, 1.e-3; mortar...)
    end
    test_mortar_gaps(:edge2, :edge2, 2; gap_smoothing = 0.1)
    test_derivatives(:edge2, :edge2, 2; form = CM.BarrierContact(1., 0.05), mortar...)
    for (a, b) in ((:quad4, :quad4), (:quad4, :tri3), (:tri3, :quad9), (:tri6, :tri6))
        test_mortar_gaps(a, b, 3)
        test_flat_penetration(a, b, 3; mortar...)
        test_derivatives(a, b, 3; mortar...)
        test_friction_rigid_motion(a, b, 3; mortar...)
        test_friction_derivatives(a, b, 3, 1.e-3; mortar...)
    end
    test_mortar_gaps(:quad4, :quad4, 3; gap_smoothing = 0.1)
end
