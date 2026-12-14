# Smoothed gap for faces in 3D.
#
# Any number of facets meet at a vertex, so the signed gaps g_a to all facets
# around a point are blended with a partition of unity,
#
#   g = Σ_a w_a g_a / Σ_a w_a,   w_a = Π_i φ(s_i / τ),   φ(s) = (1 - s²)² on [0, 1]
#
# where s_i is the distance of the extended projection ξ_a past edge i of facet
# a, φ = 1 for s ≤ 0 and φ = 0 for s ≥ 1. A facet has full weight inside and
# none further than τ outside, so the gap is C¹ across edges and vertices and
# that of a single facet further than τ from all edges. Distances are measured
# with the reference configuration metric at the facet center, so s_i depends
# on ξ_a only. Edges on the rim of the surface do not limit the weight.
#
# With f_a = (w_a n_a + (g_a - g) J_a p_a) / W, p_a = A_a⁻¹ ∇_ξ w_a, the
# notation of GapConstraint.jl and W = Σ_a w_a
#
#   ∇g : δ ↦ Σ_a f_a ⋅ L_a δ + (g_a - g) g_a / W p_a ⋅ E_a δ
#
# The Hessian action is the derivative of this expression along (δ, δξ_a),
# taken with a dual number.

const _PatchData{K} = Tuple{Any, Any, Any, Val{K}} # (smoothing_facets, rim_edges, τ)

@inline _facet_slots(::_PatchData{K}) where K = ntuple(_ -> 0, Val(K))

function _max_node_valence(surf::ContactSurface)
    counts = Dict{Int, Int}()
    for n in view(surf.facets, 1:num_nodes_per_facet(surf), :)
        counts[n] = get(counts, n, 0) + 1
    end
    return maximum(values(counts), init = 1)
end

# bit i - 1 is set where edge i, in the order of _constraints, has no neighbor
function _rim_edges(surf::ContactSurface)
    dom = domain(surf.basis)
    c = centroid(dom)
    edge_nodes = Vector{Int}[]
    for (a, b) in _constraints(dom)
        isfinite(b) || continue
        # an arbitrary point of the edge, where only its own nodes are nonzero
        t = SVector{2, Float64}(-a[2], a[1])
        ξ = c + (b - dot(a, c)) / dot(a, a) * a + 0.1 * t
        push!(edge_nodes, findall(x -> abs(x) > 1.e-10, shape_function_values(surf.basis, ξ)))
    end
    edge(f, i) = sort(surf.facets[edge_nodes[i], f])
    counts = Dict{Vector{Int}, Int}()
    for f in 1:num_facets(surf), i in eachindex(edge_nodes)
        counts[edge(f, i)] = get(counts, edge(f, i), 0) + 1
    end
    return [
        sum(i -> counts[edge(f, i)] == 1 ? 1 << (i - 1) : 0, eachindex(edge_nodes))
        for f in 1:num_facets(surf)
    ]
end

# 1 / τ in units of each constraint a ⋅ ξ - b of the domain, 0 on the rim
@inline function _edge_scales(basis::SurfaceBasis{2}, Xa, rim, τ)
    dom = domain(basis)
    _, J = surface_position_and_tangents(basis, Xa, centroid(dom))
    Ginv = inv(J' * J)
    cons = _constraints(dom)
    return SVector{4, Float64}(ntuple(Val(4)) do i
        a, b = cons[i]
        limited = isfinite(b) && (rim >> (i - 1)) & 1 == 0
        limited ? 1. / (τ * sqrt(dot(a, Ginv * a))) : 0.
    end)
end

# weight of a facet and its derivative with respect to ξ
@inline function _patch_weight(dom::ParametricDomain{2}, scales, ξ::SVector{2, T}) where T
    w, dw = one(T), zero(SVector{2, T})
    cons = _constraints(dom)
    for i in 1:4
        a, b = cons[i]
        r = dot(a, ξ) - b
        if r > 0 && scales[i] > 0
            s = min(r * scales[i], one(T))
            φ = (1 - s * s)^2
            dφ = -4 * s * (1 - s * s) * scales[i]
            dw = φ * dw + w * dφ * a
            w = w * φ
        end
    end
    return w, dw
end

# blended gap and its gradient with respect to y = [x_q; x_a1; x_a2; ...]
@inline function _patch_gap(
    basis::SurfaceBasis{2, NNa}, xq::SVector{3, T}, xa::NTuple{K, SMatrix{3, NNa, T, M}},
    ξ::NTuple{K, SVector{2, T}}, scales, used
) where {NNa, T, K, M}
    lins = map((x, z) -> SignedGapLinearization(basis, x, xq, z), xa, ξ)
    raw = map(ξ, scales, used) do z, s, u
        u ? _patch_weight(domain(basis), s, z) : (zero(T), zero(SVector{2, T}))
    end
    total = sum(map(first, raw))
    # further than τ from all facets the closest one counts
    isolated = !(total > 0)
    W = isolated ? one(T) : total
    weights = isolated ? Base.setindex(raw, (one(T), zero(SVector{2, T})), 1) : raw
    g = sum(map((lin, w) -> w[1] * lin.g, lins, weights)) / W
    p = map((lin, w) -> lin.Ainv * w[2], lins, weights)
    f = map(lins, weights, p) do lin, w, pa
        (w[1] * lin.n + (lin.g - g) * (lin.J * pa)) / W
    end
    blocks = map(lins, p, f) do lin, pa, fa
        (lin.g - g) * lin.g / W * lin.n * (lin.∇N * pa)' - fa * lin.N'
    end
    return g, _flatten_y(reduce(+, f), blocks)
end

struct PatchGapLinearization{B, K, T, NNa, M, NY}
    g::T
    gradient::SVector{NY, T}
    basis::B
    xq::SVector{3, T}
    xa::NTuple{K, SMatrix{3, NNa, T, M}}
    ξ::NTuple{K, SVector{2, T}}
    scales::NTuple{K, SVector{4, Float64}}
    used::NTuple{K, Bool}
end

@inline function PatchGapLinearization(basis::SurfaceBasis{2}, xq, xa, ξ, scales, used)
    g, ∇g = _patch_gap(basis, xq, xa, ξ, scales, used)
    return PatchGapLinearization(g, ∇g, basis, xq, xa, ξ, scales, used)
end

@inline gap_gradient(lin::PatchGapLinearization) = lin.gradient

struct _PatchGapTag end

@inline _dual(x::T, δ) where T = ForwardDiff.Dual{_PatchGapTag}(x, T(δ))
@inline function _dual(x::StaticArray{S, T}, δ::StaticArray{S, T}) where {S, T}
    return map(_dual, x, δ)
end

@inline function gap_hessian_action(
    lin::PatchGapLinearization{B, K, T, NNa, M, NY}, v::SVector{NY, T}
) where {B, K, T, NNa, M, NY}
    vq = SVector{3, T}(v[1], v[2], v[3])
    va = ntuple(k -> SMatrix{3, NNa, T, M}(ntuple(i -> v[3 + (k - 1) * M + i], Val(M))), Val(K))
    δξ = map(lin.xa, lin.ξ, va) do x, ξ, Va
        l = SignedGapLinearization(lin.basis, x, lin.xq, ξ)
        l.Ainv * (l.J' * (vq - Va * l.N) + l.g * (l.∇N' * (Va' * l.n)))
    end
    _, ∇g = _patch_gap(
        lin.basis, _dual(lin.xq, vq), map(_dual, lin.xa, va), map(_dual, lin.ξ, δξ), lin.scales, lin.used
    )
    return map(x -> ForwardDiff.partials(x, 1), ∇g)
end

# facets adjacent to the closest facet a0 that have a weight at the point,
# after a0 itself; 0 marks an empty slot
@inline function _select_smoothing_facets!(
    second::_PatchData{K}, basis_a::SurfaceBasis{2, NNa}, basis_b::SurfaceBasis{2, NNb},
    qpoints_b, facets_a, facets_b, interactions, X, U, q, b, projection_tolerance, a0
) where {K, NNa, NNb}
    facets, rim_edges, τ, _ = second
    xb = facet_coordinates(facets_b, X, U, b, Val(3), Val(NNb))
    xq, Jb = surface_position_and_tangents(basis_b, xb, _quadrature_point(qpoints_b, q, Val(2)))
    nb, _ = normal_and_measure(Jb)
    offset = (q - 1) * K
    facets[offset + 1, b] = a0
    for k in 2:K
        facets[offset + k, b] = 0
    end
    n = 1
    for m in axes(interactions, 1)
        a = interactions[m, b]
        if a > 0 && a != a0 && n < K && _shares_node(facets_a, a, facets_a, a0, Val(NNa), Val(NNa))
            xa = facet_coordinates(facets_a, X, U, a, Val(3), Val(NNa))
            Xa = facet_coordinates(facets_a, X, _Zeros(), a, Val(3), Val(NNa))
            ξ = extended_projection(basis_a, xa, xq, centroid(domain(basis_a)))
            _, Ja = surface_position_and_tangents(basis_a, xa, ξ)
            na, _ = normal_and_measure(Ja)
            w, _ = _patch_weight(domain(basis_a), _edge_scales(basis_a, Xa, rim_edges[a], τ), ξ)
            # false if the projection did not converge
            if w > 0 && dot(na, nb) < 0
                n += 1
                facets[offset + n, b] = a
            end
        end
    end
    return nothing
end

@inline function _signed_gap_linearization(
    basis_a::SurfaceBasis{2, NNa}, basis_b::SurfaceBasis{2, NNb},
    qpoints_b, facets_a, facets_b, second::_PatchData{K}, p::ContactPoint, q, b, X, U
) where {NNa, NNb, K}
    slots = ntuple(k -> Int(second[1][(q - 1) * K + k, b]), Val(K))
    return _patch_linearization(basis_a, basis_b, qpoints_b, facets_a, facets_b, second, slots, p, q, b, X, U)
end

# a single facet has the gap of that facet
@inline function _patch_linearization(
    basis_a, basis_b, qpoints_b, facets_a, facets_b, second, a::Tuple{Int}, p::ContactPoint, q, b, X, U
)
    _, lin, Nq = _signed_gap_linearization(
        basis_a, basis_b, qpoints_b, facets_a, facets_b, nothing, p, q, b, X, U
    )
    return a, lin, Nq
end

@inline function _patch_linearization(
    basis_a::SurfaceBasis{2, NNa}, basis_b::SurfaceBasis{2, NNb}, qpoints_b, facets_a, facets_b,
    second, slots::Tuple{Int, Int, Vararg{Int}}, p::ContactPoint, q, b, X, U
) where {NNa, NNb}
    _, rim_edges, τ, _ = second
    a0 = Int(p.primary_facet)
    used = map(>(0), slots)
    a = map(s -> ifelse(s > 0, s, a0), slots)
    Nq = shape_function_values(basis_b, _quadrature_point(qpoints_b, q, Val(2)))
    xq = facet_coordinates(facets_b, X, U, b, Val(3), Val(NNb)) * Nq
    xa = map(s -> facet_coordinates(facets_a, X, U, s, Val(3), Val(NNa)), a)
    ξ = map(a, xa) do s, x
        s == a0 ? p.ξ : extended_projection(basis_a, x, xq, centroid(domain(basis_a)))
    end
    scales = map(a) do s
        _edge_scales(basis_a, facet_coordinates(facets_a, X, _Zeros(), s, Val(3), Val(NNa)), rim_edges[s], τ)
    end
    return a, PatchGapLinearization(basis_a, xq, xa, ξ, scales, used), Nq
end

# Hessian entries of the points in `selected` (linear indices), which use N of
# their K slots, after `start`
@kernel function _patch_gap_hessian_coo_kernel!(
    Is, Js, Vs, w, selected, start, ::Val{N}, points, basis_a, basis_b, qpoints_b, facets_a, facets_b,
    second::_PatchData{K}, X, U
) where {N, K}
    n = @index(Global, Linear)
    b, q = divrem(selected[n] - 1, size(points, 1)) .+ 1
    slots = ntuple(k -> Int(second[1][(q - 1) * K + k, b]), Val(N))
    a, lin, Nq = _patch_linearization(
        basis_a, basis_b, qpoints_b, facets_a, facets_b, second, slots, points[q, b], q, b, X, U
    )
    offset = start + (n - 1) * _num_local_dofs(basis_a, basis_b, a)^2
    _gap_hessian_coo!(Is, Js, Vs, offset, w[q, b], lin, basis_a, basis_b, facets_a, facets_b, a, b, Nq)
end

# Most points are away from the facet edges and use few of the K slots, and the
# size of a block grows with the square of that number. Points are therefore
# grouped by it, with one kernel launch per group.
function _point_gap_hessian_coo(second::_PatchData{K}, cache::ContactPairCache, X, U, w) where K
    backend = KA.get_backend(U)
    points = cache.contact_points
    num_used = reshape(sum(>(0), reshape(second[1], K, :); dims = 1), size(points))
    num_used = vec(map((p, wq, n) -> p.active && wq != 0 ? n : 0, points, w, num_used))
    groups = map(N -> findall(==(N), num_used), 1:K)
    sizes = map(N -> _num_local_dofs(cache.side_a.basis, cache.side_b.basis, ntuple(_ -> 0, N))^2, 1:K)
    stops = cumsum(map(length, groups) .* sizes)
    Is, Js = KA.allocate(backend, Int, stops[end]), KA.allocate(backend, Int, stops[end])
    Vs = KA.allocate(backend, eltype(U), stops[end])
    for N in 1:K
        n = length(groups[N])
        n == 0 && continue
        _patch_gap_hessian_coo_kernel!(backend)(
            Is, Js, Vs, w, groups[N], stops[N] - n * sizes[N], Val(N), points, _light_kernel_args(cache)..., second, X, U;
            ndrange = n, workgroupsize = _workgroupsize(cache)
        )
    end
    return Is, Js, Vs
end
