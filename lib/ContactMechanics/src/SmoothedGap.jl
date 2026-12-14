# OptimiSM's smoothed gap (`smooth_distance` in `optimism/contact/EdgeCpp.py`)
# for straight edges in 2D.
#
# The normal gaps g₀ and g₁ to the two closest primary facets are blended with
# a quadratic smooth minimum over the width ε = τ |t₀ × t₁|, where t₀ and t₁
# are the unit tangents of the facets and τ is a length. With σ = ±1 for a
# convex or concave corner and D = σ (g₀ - g₁)
#
#   g = (g₀ + g₁)/2 - σ [D²/(4 ε) + ε/4]    |D| < ε
#   g = σ min(σ g₀, σ g₁)                   otherwise
#
# so that the gap is C¹ when a point moves across the corner. The width
# vanishes where the surface is flat.

struct SmoothedGapLinearization{L, ND, T}
    g::T
    first::L
    second::L
    dg::SVector{3, T}
    d2g::SMatrix{3, 3, T, 9}
    t0::SVector{ND, T}
    t1::SVector{ND, T}
    l0::T
    l1::T
    c::T
    τ::T
end

_cross2(a, b) = a[1] * b[2] - a[2] * b[1]

# σ, positive where the two edges form a convex corner
@inline function _corner_sign(x0, x1)
    area(a, b, c) = _cross2(b - a, c - a) / 2
    s = -sign(area(x0[:, 1], x0[:, 2], x1[:, 1]) + area(x1[:, 1], x1[:, 2], x0[:, 1]))
    return ifelse(s == 0, one(s), s)
end

@inline function SmoothedGapLinearization(
    basis::SurfaceBasis{1, NNa}, x0::SMatrix{2, NNa, T}, x1::SMatrix{2, NNa, T},
    xq::SVector{2, T}, ξ0, ξ1, τ
) where {NNa, T}
    lin0 = SignedGapLinearization(basis, x0, xq, ξ0)
    lin1 = SignedGapLinearization(basis, x1, xq, ξ1)
    v0, v1 = x0[:, 2] - x0[:, 1], x1[:, 2] - x1[:, 1]
    l0, l1 = norm(v0), norm(v1)
    t0, t1 = v0 / l0, v1 / l1
    c = _cross2(t0, t1)
    σ = _corner_sign(x0, x1)
    safe = T(1.e-14)
    ε = ifelse(abs(c) > safe, abs(c) * T(τ), zero(T))
    D = σ * (lin0.g - lin1.g)
    if abs(D) < ε
        e = max(ε, safe)
        g = (lin0.g + lin1.g) / 2 - σ * (D * D / (4 * e) + e / 4)
        r = D / (2 * e)
        h = σ / (2 * e)
        dg = SVector{3, T}(T(0.5) - r, T(0.5) + r, σ * (r * r - T(0.25)))
        k = r / e
        d2g = SMatrix{3, 3, T, 9}(-h, h, k, h, -h, -k, k, -k, -4 * h * r * r)
    else
        w = ifelse(D < 0, one(T), zero(T))
        g = w * lin0.g + (one(T) - w) * lin1.g
        dg = SVector{3, T}(w, one(T) - w, zero(T))
        d2g = zero(SMatrix{3, 3, T, 9})
    end
    return SmoothedGapLinearization{typeof(lin0), 2, T}(g, lin0, lin1, dg, d2g, t0, t1, l0, l1, c, T(τ))
end

# derivatives of c = t₀ × t₁ with respect to the edge vectors
@inline function _cross_gradients(lin::SmoothedGapLinearization)
    r0 = SVector{2, eltype(lin.t1)}(lin.t1[2], -lin.t1[1])
    r1 = SVector{2, eltype(lin.t0)}(-lin.t0[2], lin.t0[1])
    return (r0 - lin.c * lin.t0) / lin.l0, (r1 - lin.c * lin.t1) / lin.l1
end

@inline function _cross_gradient_variations(lin::SmoothedGapLinearization, δv0, δv1)
    G0, G1 = _cross_gradients(lin)
    δt0 = (δv0 - dot(lin.t0, δv0) * lin.t0) / lin.l0
    δt1 = (δv1 - dot(lin.t1, δv1) * lin.t1) / lin.l1
    δc = dot(G0, δv0) + dot(G1, δv1)
    δr0 = SVector{2, eltype(δt1)}(δt1[2], -δt1[1])
    δr1 = SVector{2, eltype(δt0)}(-δt0[2], δt0[1])
    δG0 = (δr0 - δc * lin.t0 - lin.c * δt0 - dot(lin.t0, δv0) * G0) / lin.l0
    δG1 = (δr1 - δc * lin.t1 - lin.c * δt1 - dot(lin.t1, δv1) * G1) / lin.l1
    return δc, δG0, δG1
end

# y = [x_q; x_a0; x_a1] to and from the vectors [x_q; x_a] of the two facets
@inline _num_primary(::SmoothedGapLinearization{SignedGapLinearization{ND, PD, NNa, T, A, B, C}}) where {ND, PD, NNa, T, A, B, C} =
    Val(ND * NNa)

@inline function _split_y(lin::SmoothedGapLinearization, v::SVector)
    return _split_y(_num_primary(lin), v)
end
@inline function _split_y(::Val{M}, v::SVector) where M
    vq = SVector{2, eltype(v)}(v[1], v[2])
    v0 = SVector{M, eltype(v)}(ntuple(i -> v[2 + i], Val(M)))
    v1 = SVector{M, eltype(v)}(ntuple(i -> v[2 + M + i], Val(M)))
    return vq, v0, v1
end

@inline function _join_y(::Val{M}, f0, f1, e0, e1) where M
    q = SVector(f0[1] + f1[1], f0[2] + f1[2])
    edge(f, e) = SVector{M, eltype(f)}(ntuple(i -> f[2 + i] + (i <= 2 ? -e[i] : i <= 4 ? e[i - 2] : zero(e[1])), Val(M)))
    return vcat(q, edge(f0, e0), edge(f1, e1))
end

@inline function gap_gradient(lin::SmoothedGapLinearization)
    G0, G1 = _cross_gradients(lin)
    w = lin.dg[3] * lin.τ * sign(lin.c)
    return _join_y(
        _num_primary(lin), lin.dg[1] * gap_gradient(lin.first), lin.dg[2] * gap_gradient(lin.second),
        w * G0, w * G1
    )
end

@inline function gap_hessian_action(lin::SmoothedGapLinearization, v::SVector)
    vq, v0, v1 = _split_y(lin, v)
    y0, y1 = vcat(vq, v0), vcat(vq, v1)
    ∇0, ∇1 = gap_gradient(lin.first), gap_gradient(lin.second)
    G0, G1 = _cross_gradients(lin)
    δc, δG0, δG1 = _cross_gradient_variations(
        lin, SVector(v0[3] - v0[1], v0[4] - v0[2]), SVector(v1[3] - v1[1], v1[4] - v1[2])
    )
    s = lin.τ * sign(lin.c)
    δ = lin.d2g * SVector{3, eltype(y0)}(dot(∇0, y0), dot(∇1, y1), s * δc)
    return _join_y(
        _num_primary(lin),
        δ[1] * ∇0 + lin.dg[1] * gap_hessian_action(lin.first, y0),
        δ[2] * ∇1 + lin.dg[2] * gap_hessian_action(lin.second, y1),
        s * (δ[3] * G0 + lin.dg[3] * δG0), s * (δ[3] * G1 + lin.dg[3] * δG1)
    )
end

# The contact kernels take the primary facets of a point as `a`, one index or,
# with smoothing, a tuple of them. These are the methods for a tuple, with
# y = [x_q; x_a1; x_a2; ...].
@inline function _gather_y(
    ::SurfaceBasis{PD, NNa}, ::SurfaceBasis{PD, NNb},
    facets_a, facets_b, a::NTuple{K, Int}, b, Nq, F
) where {PD, NNa, NNb, K}
    ND = PD + 1
    fq = facet_coordinates(facets_b, F, _Zeros(), b, Val(ND), Val(NNb)) * Nq
    fa = map(ak -> facet_coordinates(facets_a, F, _Zeros(), ak, Val(ND), Val(NNa)), a)
    return _flatten_y(fq, fa)
end

@inline function _flatten_y(fq::SVector{ND, T}, fa::NTuple{K, SMatrix{ND, NNa, T, M}}) where {ND, NNa, T, M, K}
    return SVector{ND + K * M, T}(ntuple(Val(ND + K * M)) do i
        i <= ND ? fq[i] : fa[(i - ND - 1) ÷ M + 1][(i - ND - 1) % M + 1]
    end)
end

# padded nodes of the primary facets are included, with zero weight in y
@inline function _local_dof_map(
    basis_b::SurfaceBasis{PD}, facets_a, facets_b, a::NTuple{K, Int}, b, Nq, i
) where {PD, K}
    ND = PD + 1
    NB = ND * num_surface_nodes(basis_b)
    i <= NB && return _local_dof_map(basis_b, facets_a, facets_b, a[1], b, Nq, i)
    j = i - NB
    d = (j - 1) % ND + 1
    node = (j - 1) ÷ ND
    n, k = node % size(facets_a, 1) + 1, node ÷ size(facets_a, 1) + 1
    return ND + j, one(eltype(Nq)), (facets_a[n, a[k]] - 1) * ND + d
end

@inline _num_local_dofs(basis_a::SurfaceBasis{PD}, basis_b, ::Int) where PD = _num_local_dofs(basis_a, basis_b)
@inline _num_local_dofs(basis_a::SurfaceBasis{PD, NNa}, basis_b, ::NTuple{K, Int}) where {PD, NNa, K} =
    (PD + 1) * (num_surface_nodes(basis_b) + K * NNa)
