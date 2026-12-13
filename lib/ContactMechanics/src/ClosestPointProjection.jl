# Closest point projection of a point x onto a facet with nodal coordinates X,
#
#   ξ* = argmin_{ξ ∈ domain} ½ |x(ξ) - x|²
#
# Gradient   r = Jᵀ d,                      d = x(ξ) - x
# Hessian    H = JᵀJ + Σ_k d ⋅ ∂²x/∂ξ_i∂ξ_j
#
# Facet boundaries are handled with a projected Newton method: constraints of
# the reference domain that are active (on the boundary with the descent
# direction pointing out) are removed from the step through the orthonormal
# basis B of the free subspace.

# XC = X * coeffs maps monomials to positions and is fixed for a facet
@inline function _cpp_gradient_and_hessian(basis::SurfaceBasis, X, x, ξ)
    return _cpp_gradient_and_hessian_xc(basis, X * basis.coeffs, x, ξ)
end

@inline function _cpp_gradient_and_hessian_xc(
    basis::SurfaceBasis{PD}, XC, x, ξ
) where PD
    m, dm, ddm = _monomials(basis, ξ)
    J = XC * dm
    K = XC * ddm
    d = XC * m - x
    r = J' * d
    Kd = K' * d # PD^2 vector of d ⋅ ∂²x/∂ξ_i∂ξ_j
    H = J' * J + SMatrix{PD, PD, eltype(Kd), PD * PD}(Kd.data)
    return r, H, J
end

@inline _is_spd(H::SMatrix{1, 1}) = H[1, 1] > 0
@inline _is_spd(H::SMatrix{2, 2}) = H[1, 1] > 0 && H[1, 1] * H[2, 2] - H[1, 2] * H[2, 1] > 0

# Newton step restricted to the free subspace spanned by the columns of B
@inline function _reduced_step(H::SMatrix{PD, PD}, r::SVector{PD, T}, B::SMatrix{PD, PD, T, PD2}) where {PD, T, PD2}
    BtB = B' * B
    Hr = B' * H * B + (one(BtB) - BtB)
    return B * (Hr \ (B' * r))
end

"""
$(TYPEDSIGNATURES)
Closest point projection of the point `x` onto the facet with nodal
coordinates `X` (`ND x NN`). Returns the reference coordinates `ξ` of the
closest point and the basis `B` of the free reference directions there (the
identity in the interior of the facet, smaller on its boundary).
"""
@inline function closest_point_projection(
    basis::SurfaceBasis{PD}, X::SMatrix, x::SVector;
    max_iters::Int = 25, tol::Float64 = 1.e-13
) where PD
    dom = domain(basis)
    ξ = centroid(dom)
    XC = X * basis.coeffs
    for _ in 1:max_iters
        r, H, J = _cpp_gradient_and_hessian_xc(basis, XC, x, ξ)
        B = free_subspace(dom, ξ, r)
        H_red = B' * H * B + (one(H) - B' * B)
        # fall back to Gauss-Newton far from the solution where the full
        # Hessian of the distance may be indefinite
        H = ifelse(_is_spd(H_red), H, J' * J)
        δ = _reduced_step(H, r, B)
        ξ_new = project_to_domain(dom, ξ - δ)
        step = norm(ξ_new - ξ)
        ξ = ξ_new
        if step < tol
            break
        end
    end
    r, _, _ = _cpp_gradient_and_hessian_xc(basis, XC, x, ξ)
    B = free_subspace(dom, ξ, r)
    return ξ, B
end
