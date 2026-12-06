# Analytic first and second derivatives of the gap.
#
# For a quadrature point x_q of the secondary surface and a primary facet with
# nodes x_k (k = 1..NNa) collect the variables as y = [x_q; x_1; ...; x_NNa].
# With ξ* the closest point projection and
#
#   x̄ = Σ_k N_k(ξ*) x_k,  d = x_q - x̄,  r = |d|,  n = d / r
#
# the gap of a point in penetration is g = -r. Write
#
#   w(δ) = δx_q - Σ_k N_k δx_k                  (L δ, an ND vector)
#   c(δ) = Jᵀ w(δ) + r Σ_k ∇N_k (n ⋅ δx_k)      (C δ, a PD vector)
#   A    = JᵀJ - Σ_ij d ⋅ ∂²x̄/∂ξ_i∂ξ_j           (Hessian of ½|x̄ - x_q|² in ξ)
#   M    = B (Bᵀ A B)⁻¹ Bᵀ
#
# where J = ∂x̄/∂ξ and B spans the reference directions that are free at ξ*
# (all of them inside the facet, fewer on its edges and none at a vertex).
# Stationarity of the projection, Bᵀ Jᵀ d = 0, gives dξ* = M C δ and
#
#   ∇g  = -Lᵀ n
#   ∇²g = -(1/r) [Lᵀ (I - n nᵀ) L - Cᵀ M C]
#
# Both are applied matrix free below, so no Hessian is ever stored and only
# small static vectors live in a kernel.

struct GapLinearization{ND, PD, NNa, T, NNaPD, NDPD, PDPD}
    r::T
    n::SVector{ND, T}
    N::SVector{NNa, T}
    ∇N::SMatrix{NNa, PD, T, NNaPD}
    J::SMatrix{ND, PD, T, NDPD}
    M::SMatrix{PD, PD, T, PDPD}
end

"""
$(TYPEDSIGNATURES)
Linearization of the gap between the point `xq` and the primary facet with
nodal coordinates `xa` at its converged closest point projection `ξa`, with
`B` the free subspace returned by [`closest_point_projection`](@ref).
"""
@inline function GapLinearization(
    basis_a::SurfaceBasis{PD, NNa}, xa::SMatrix{ND, NNa, T}, xq::SVector{ND, T}, ξa, B
) where {PD, NNa, ND, T}
    _, A, J = _cpp_gradient_and_hessian(basis_a, xa, xq, ξa)
    N = shape_function_values(basis_a, ξa)
    ∇N = shape_function_gradients(basis_a, ξa)
    d = xq - xa * N
    r = norm(d)
    BtB = B' * B
    M = B * ((B' * A * B + (one(BtB) - BtB)) \ B')
    return GapLinearization{ND, PD, NNa, T, NNa * PD, ND * PD, PD * PD}(
        r, d / r, N, ∇N, J, SMatrix{PD, PD, T, PD * PD}(M)
    )
end

@inline _num_y(::GapLinearization{ND, PD, NNa}) where {ND, PD, NNa} = ND * (NNa + 1)

# node k (0 for x_q) and component of entry i of y
@inline _y_node(::GapLinearization{ND}, i) where ND = (i - 1) ÷ ND
@inline _y_comp(::GapLinearization{ND}, i) where ND = (i - 1) % ND + 1

# L v
@inline function _apply_L(lin::GapLinearization{ND, PD, NNa, T}, v::SVector) where {ND, PD, NNa, T}
    w = SVector{ND, T}(ntuple(i -> v[i], Val(ND)))
    for k in 1:NNa
        w = w - lin.N[k] * SVector{ND, T}(ntuple(i -> v[ND * k + i], Val(ND)))
    end
    return w
end

# C v
@inline function _apply_C(lin::GapLinearization{ND, PD, NNa, T}, v::SVector) where {ND, PD, NNa, T}
    c = lin.J' * _apply_L(lin, v)
    for k in 1:NNa
        vk = SVector{ND, T}(ntuple(i -> v[ND * k + i], Val(ND)))
        c = c + (lin.r * dot(lin.n, vk)) * SVector{PD, T}(ntuple(j -> lin.∇N[k, j], Val(PD)))
    end
    return c
end

# Lᵀ w + Cᵀ c, as a vector in y space
@inline function _apply_LT_CT(lin::GapLinearization{ND, PD, NNa, T}, w::SVector{ND}, c::SVector{PD}) where {ND, PD, NNa, T}
    Jc = lin.J * c
    u = w + Jc
    return SVector{ND * (NNa + 1), T}(ntuple(i -> begin
        k = _y_node(lin, i)
        d = _y_comp(lin, i)
        if k == 0
            u[d]
        else
            ∇Nk_c = zero(T)
            for j in 1:PD
                ∇Nk_c += lin.∇N[k, j] * c[j]
            end
            -lin.N[k] * u[d] + lin.r * lin.n[d] * ∇Nk_c
        end
    end, Val(ND * (NNa + 1))))
end

"""
$(TYPEDSIGNATURES)
Gradient of the gap with respect to `y = [x_q; x_a]`.
"""
@inline function gap_gradient(lin::GapLinearization{ND, PD, NNa, T}) where {ND, PD, NNa, T}
    return _apply_LT_CT(lin, -lin.n, zero(SVector{PD, T}))
end

"""
$(TYPEDSIGNATURES)
Action of the Hessian of the gap with respect to `y = [x_q; x_a]` on `v`.
"""
@inline function gap_hessian_action(lin::GapLinearization, v::SVector)
    w = _apply_L(lin, v)
    Pw = w - dot(lin.n, w) * lin.n
    MCv = lin.M * _apply_C(lin, v)
    # -(1/r) [Lᵀ P L v - Cᵀ M C v]
    return _apply_LT_CT(lin, -Pw / lin.r, MCv / lin.r)
end
