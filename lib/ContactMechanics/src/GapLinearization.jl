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
`B` the free subspace returned by [`closest_point_projection`](@ref). Without
`B` the free subspace is recomputed at `ξa`.
"""
@inline function GapLinearization(basis_a::SurfaceBasis, xa::SMatrix, xq::SVector, ξa)
    r, A, J = _cpp_gradient_and_hessian(basis_a, xa, xq, ξa)
    return _build_gap_linearization(basis_a, xa, xq, ξa, A, J, free_subspace(domain(basis_a), ξa, r))
end

@inline function GapLinearization(basis_a::SurfaceBasis, xa::SMatrix, xq::SVector, ξa, B)
    _, A, J = _cpp_gradient_and_hessian(basis_a, xa, xq, ξa)
    return _build_gap_linearization(basis_a, xa, xq, ξa, A, J, B)
end

@inline function _build_gap_linearization(
    basis_a::SurfaceBasis{PD, NNa}, xa::SMatrix{ND, NNa, T}, xq::SVector{ND, T}, ξa, A, J, B
) where {PD, NNa, ND, T}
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

# A vector in y space viewed as [v_q V_a] with V_a the ND x NNa primary nodal block
@inline _y_q(::GapLinearization{ND}, v::SVector) where ND = SVector{ND, eltype(v)}(ntuple(i -> v[i], Val(ND)))
@inline function _y_a(::GapLinearization{ND, PD, NNa}, v::SVector) where {ND, PD, NNa}
    return SMatrix{ND, NNa}(ntuple(i -> v[ND + i], Val(ND * NNa)))
end

# L v = v_q - V_a N
@inline _apply_L(lin::GapLinearization, v::SVector) = _y_q(lin, v) - _y_a(lin, v) * lin.N

# C v = Jᵀ L v + r ∇Nᵀ (V_aᵀ n)
@inline function _apply_C(lin::GapLinearization, v::SVector)
    return lin.J' * _apply_L(lin, v) + lin.r * (lin.∇N' * (_y_a(lin, v)' * lin.n))
end

# Lᵀ w + Cᵀ c = [u; -u Nᵀ + r n (∇N c)ᵀ] with u = w + J c
@inline function _apply_LT_CT(lin::GapLinearization, w::SVector, c::SVector)
    u = w + lin.J * c
    Ya = lin.r * lin.n * (lin.∇N * c)' - u * lin.N'
    return vcat(u, SVector{length(Ya.data), eltype(Ya.data)}(Ya.data))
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

"""
$(TYPEDEF)
Projection of one quadrature point of the secondary surface: whether it is in
contact, the primary facet it projects onto, the gap, the reference measure
times quadrature weight and the reference coordinates `ξ` of the closest
point on the primary facet. The gap linearization is rebuilt from `ξ` where
it is needed, which is cheap next to the projection itself.
$(TYPEDFIELDS)
"""
struct ContactPoint{T, PD}
    active::Bool
    primary_facet::Int32
    gap::T
    JxW::T
    ξ::SVector{PD, T}
end

_value_type(::Type{<:ContactPoint{T}}) where T = T

contact_point_type(::SurfaceBasis{PD}, ::Type{T}) where {PD, T} = ContactPoint{T, PD}
