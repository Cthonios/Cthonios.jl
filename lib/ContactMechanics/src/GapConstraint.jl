# Signed gap of every secondary quadrature point as an inequality constraint
# g ≥ 0, for augmented Lagrangian contact as in OptimiSM.
#
# The primary facet a is the one the closest point projection finds. The gap
# is then measured along its normal,
#
#   g = n ⋅ (x_q - x̄(ξ)),
#
# with ξ the projection onto the facet extended past its boundary, so that
# x_q - x̄ = g n always holds. Unlike the distance to the facet this is smooth
# at g = 0, where the multiplier iteration converges to. With
#
#   L δ = δx_q - Σ_k N_k δx_k,   E δ = Σ_k ∇N_k (n ⋅ δx_k),   a = Jᵀ L δ,
#   G = JᵀJ,   κ_ij = n ⋅ ∂²x̄/∂ξ_i∂ξ_j,   A = G - g κ
#
# the projection moves by δξ = A⁻¹ (a + g E δ) and
#
#   ∇g  = Lᵀ n
#   ∇²g = -[Lᵀ J (G⁻¹ κ A⁻¹ Jᵀ L + A⁻¹ E) + Eᵀ A⁻¹ (Jᵀ L + g E)]

struct SignedGapLinearization{ND, PD, NNa, T, NNaPD, NDPD, PDPD}
    g::T
    n::SVector{ND, T}
    N::SVector{NNa, T}
    ∇N::SMatrix{NNa, PD, T, NNaPD}
    J::SMatrix{ND, PD, T, NDPD}
    Ainv::SMatrix{PD, PD, T, PDPD}
    S::SMatrix{PD, PD, T, PDPD} # ``G^{-1} \\kappa A^{-1}``
end

"""
$(TYPEDSIGNATURES)
Linearization of the signed normal gap between the point `xq` and the primary
facet with nodal coordinates `xa` at the projection `ξ` from
[`extended_projection`](@ref).
"""
@inline function SignedGapLinearization(
    basis::SurfaceBasis{PD, NNa}, xa::SMatrix{ND, NNa, T}, xq::SVector{ND, T}, ξ
) where {PD, NNa, ND, T}
    x̄, J, K = surface_geometry(basis, xa, ξ)
    n, _ = normal_and_measure(J)
    g = dot(n, xq - x̄)
    κ = SMatrix{PD, PD, T, PD * PD}((K' * n).data)
    G = J' * J
    Ainv = inv(G - g * κ)
    return SignedGapLinearization{ND, PD, NNa, T, NNa * PD, ND * PD, PD * PD}(
        g, n, shape_function_values(basis, ξ), shape_function_gradients(basis, ξ),
        J, Ainv, inv(G) * κ * Ainv
    )
end

@inline function gap_gradient(lin::SignedGapLinearization)
    data = (-lin.n * lin.N').data
    return vcat(lin.n, SVector{length(data), eltype(data)}(data))
end

@inline function gap_hessian_action(lin::SignedGapLinearization{ND, PD, NNa}, v::SVector) where {ND, PD, NNa}
    vq = SVector{ND, eltype(v)}(ntuple(i -> v[i], Val(ND)))
    Va = SMatrix{ND, NNa, eltype(v), ND * NNa}(ntuple(i -> v[ND + i], Val(ND * NNa)))
    a = lin.J' * (vq - Va * lin.N)
    e = lin.∇N' * (Va' * lin.n)
    w = lin.J * (lin.S * a + lin.Ainv * e)
    c = lin.Ainv * (a + lin.g * e)
    data = (w * lin.N' - lin.n * (lin.∇N * c)').data
    return vcat(-w, SVector{length(data), eltype(data)}(data))
end

"""
$(TYPEDSIGNATURES)
Projection of `x` onto the facet with nodal coordinates `X` extended past its
boundary, by Newton's method from the closest point `ξ` on the facet.
"""
@inline function extended_projection(
    basis::SurfaceBasis, X::SMatrix, x::SVector, ξ;
    max_iters::Int = 25, tol::Float64 = 1.e-13
)
    XC = X * basis.coeffs
    for _ in 1:max_iters
        r, H, J = _cpp_gradient_and_hessian_xc(basis, XC, x, ξ)
        δ = ifelse(_is_spd(H), H, J' * J) \ r
        ξ = ξ - δ
        norm(δ) < tol && break
    end
    return ξ
end

# The primary facet of quadrature point q of facet b (a tuple of them with
# smoothing), the gap linearization there and the secondary shape functions.
# `second` is nothing without smoothing, else (smoothing_facets, τ) in 2D and
# the data in PatchGap.jl in 3D.
@inline function _signed_gap_linearization(
    basis_a::SurfaceBasis{PD, NNa}, basis_b::SurfaceBasis{PD, NNb},
    qpoints_b, facets_a, facets_b, second::Nothing, p::ContactPoint, q, b, X, U
) where {PD, NNa, NNb}
    ND = PD + 1
    a = Int(p.primary_facet)
    Nq = shape_function_values(basis_b, _quadrature_point(qpoints_b, q, Val(PD)))
    xq = facet_coordinates(facets_b, X, U, b, Val(ND), Val(NNb)) * Nq
    xa = facet_coordinates(facets_a, X, U, a, Val(ND), Val(NNa))
    return a, SignedGapLinearization(basis_a, xa, xq, p.ξ), Nq
end

@inline function _signed_gap_linearization(
    basis_a::SurfaceBasis{PD, NNa}, basis_b::SurfaceBasis{PD, NNb},
    qpoints_b, facets_a, facets_b, second::Tuple, p::ContactPoint, q, b, X, U
) where {PD, NNa, NNb}
    ND = PD + 1
    a = (Int(p.primary_facet), Int(second[1][q, b]))
    Nq = shape_function_values(basis_b, _quadrature_point(qpoints_b, q, Val(PD)))
    xq = facet_coordinates(facets_b, X, U, b, Val(ND), Val(NNb)) * Nq
    x0 = facet_coordinates(facets_a, X, U, a[1], Val(ND), Val(NNa))
    x1 = facet_coordinates(facets_a, X, U, a[2], Val(ND), Val(NNa))
    ξ1 = extended_projection(basis_a, x1, xq, centroid(domain(basis_a)))
    return a, SmoothedGapLinearization(basis_a, x0, x1, xq, p.ξ, ξ1, second[2]), Nq
end

# the valid candidate facet closest to quadrature point q apart from facet a0,
# or a0 if there is none
@inline function _second_facet(
    basis_a::SurfaceBasis{PD, NNa}, basis_b::SurfaceBasis{PD, NNb},
    qpoints_b, facets_a, facets_b, interactions, X, U, q, b, projection_tolerance, a0
) where {PD, NNa, NNb}
    ND = PD + 1
    xb = facet_coordinates(facets_b, X, U, b, Val(ND), Val(NNb))
    xq, Jb = surface_position_and_tangents(basis_b, xb, _quadrature_point(qpoints_b, q, Val(PD)))
    nb, _ = normal_and_measure(Jb)
    Nq = shape_function_values(basis_b, _quadrature_point(qpoints_b, q, Val(PD)))
    Xq = facet_coordinates(facets_b, X, _Zeros(), b, Val(ND), Val(NNb)) * Nq
    best_a, best_dist = a0, typemax(eltype(xb))
    for m in axes(interactions, 1)
        a = interactions[m, b]
        if a > 0 && a != a0
            xa = facet_coordinates(facets_a, X, U, a, Val(ND), Val(NNa))
            Xa = facet_coordinates(facets_a, X, _Zeros(), a, Val(ND), Val(NNa))
            ξ, _ = closest_point_projection(basis_a, xa, xq)
            valid, dist, _ = _check_projection(basis_a, xa, Xa, xq, Xq, nb, ξ, projection_tolerance)
            if valid && dist < best_dist
                best_a, best_dist = a, dist
            end
        end
    end
    return best_a
end

###############################################################################
# Kernels. `active` of a ContactPoint marks a valid projection here, whatever
# the sign of the gap.
###############################################################################
@kernel function _gap_point_kernel!(
    points, basis_a::SurfaceBasis{PD, NNa}, basis_b::SurfaceBasis{PD, NNb}, qpoints_b,
    weights_b, facets_a, facets_b, interactions, X, U, projection_tolerance
) where {PD, NNa, NNb}
    q, b = @index(Global, NTuple)
    P = eltype(points)
    _, a, ξ, _, gap = _quadrature_point_projection(
        basis_a, basis_b, qpoints_b, facets_a, facets_b, interactions,
        X, U, q, b, projection_tolerance
    )
    if a > 0
        ND = PD + 1
        xq = facet_coordinates(facets_b, X, U, b, Val(ND), Val(NNb)) *
            shape_function_values(basis_b, _quadrature_point(qpoints_b, q, Val(PD)))
        xa = facet_coordinates(facets_a, X, U, a, Val(ND), Val(NNa))
        ξ = extended_projection(basis_a, xa, xq, ξ)
        x̄, J = surface_position_and_tangents(basis_a, xa, ξ)
        n, _ = normal_and_measure(J)
        gap = dot(n, xq - x̄)
    end
    JxW = _reference_JxW(basis_b, qpoints_b, weights_b, facets_b, X, b, q)
    points[q, b] = P(a > 0, a, gap, JxW, ξ)
end

@kernel function _gap_jvp_kernel!(Jv, points, basis_a, basis_b, qpoints_b, facets_a, facets_b, second, X, U, V)
    q, b = @index(Global, NTuple)
    p = points[q, b]
    if p.active
        a, lin, Nq = _signed_gap_linearization(basis_a, basis_b, qpoints_b, facets_a, facets_b, second, p, q, b, X, U)
        Jv[q, b] = dot(gap_gradient(lin), _gather_y(basis_a, basis_b, facets_a, facets_b, a, b, Nq, V))
    else
        Jv[q, b] = zero(eltype(Jv))
    end
end

@kernel function _gap_vjp_kernel!(F, w, points, basis_a, basis_b, qpoints_b, facets_a, facets_b, second, X, U)
    q, b = @index(Global, NTuple)
    p = points[q, b]
    if p.active && w[q, b] != 0
        a, lin, Nq = _signed_gap_linearization(basis_a, basis_b, qpoints_b, facets_a, facets_b, second, p, q, b, X, U)
        _scatter_y!(F, w[q, b] * gap_gradient(lin), basis_a, basis_b, facets_a, facets_b, a, b, Nq)
    end
end

@kernel function _gap_hvp_kernel!(F, w, points, basis_a, basis_b, qpoints_b, facets_a, facets_b, second, X, U, V)
    q, b = @index(Global, NTuple)
    p = points[q, b]
    if p.active && w[q, b] != 0
        a, lin, Nq = _signed_gap_linearization(basis_a, basis_b, qpoints_b, facets_a, facets_b, second, p, q, b, X, U)
        v = _gather_y(basis_a, basis_b, facets_a, facets_b, a, b, Nq, V)
        _scatter_y!(F, w[q, b] * gap_hessian_action(lin, v), basis_a, basis_b, facets_a, facets_b, a, b, Nq)
    end
end

@kernel function _gap_jacobian_coo_kernel!(
    Is, Js, Vs, points, basis_a, basis_b, qpoints_b, facets_a, facets_b, second, X, U
)
    q, b = @index(Global, NTuple)
    L = _num_local_dofs(basis_a, basis_b, _facet_slots(second))
    row = (b - 1) * size(points, 1) + q
    p = points[q, b]
    if p.active
        a, lin, Nq = _signed_gap_linearization(basis_a, basis_b, qpoints_b, facets_a, facets_b, second, p, q, b, X, U)
        ∇g = gap_gradient(lin)
        for i in 1:L
            yi, wi, k = _local_dof_map(basis_b, facets_a, facets_b, a, b, Nq, i)
            Is[(row - 1) * L + i] = row
            Js[(row - 1) * L + i] = k
            Vs[(row - 1) * L + i] = wi * ∇g[yi]
        end
    else
        for i in 1:L
            Is[(row - 1) * L + i] = row
            Js[(row - 1) * L + i] = 1
            Vs[(row - 1) * L + i] = zero(eltype(Vs))
        end
    end
end

# entries of w ∇²g for one quadrature point, after `offset`. The columns of all
# secondary nodes are multiples of those of x_q, which are evaluated once
@inline function _gap_hessian_coo!(
    Is, Js, Vs, offset, w, lin, basis_a, basis_b::SurfaceBasis{PD}, facets_a, facets_b, a, b, Nq
) where PD
    ND = PD + 1
    NB = ND * num_surface_nodes(basis_b)
    L = _num_local_dofs(basis_a, basis_b, a)
    e = zero(gap_gradient(lin))
    for y in 1:L - NB + ND
        H_y = gap_hessian_action(lin, setindex(e, one(eltype(e)), y))
        first_j, num_j = y <= ND ? (y, num_surface_nodes(basis_b)) : (NB + y - ND, 1)
        for m in 1:num_j
            j = first_j + (m - 1) * ND
            _, wj, kj = _local_dof_map(basis_b, facets_a, facets_b, a, b, Nq, j)
            for i in 1:L
                yi, wi, ki = _local_dof_map(basis_b, facets_a, facets_b, a, b, Nq, i)
                Is[offset + (j - 1) * L + i] = ki
                Js[offset + (j - 1) * L + i] = kj
                Vs[offset + (j - 1) * L + i] = w * wi * wj * H_y[yi]
            end
        end
    end
end

@kernel function _gap_hessian_coo_kernel!(
    Is, Js, Vs, w, points, basis_a, basis_b, qpoints_b, facets_a, facets_b, second, X, U
)
    q, b = @index(Global, NTuple)
    L = _num_local_dofs(basis_a, basis_b, _facet_slots(second))
    offset = ((b - 1) * size(points, 1) + (q - 1)) * L * L
    p = points[q, b]
    if p.active && w[q, b] != 0
        a, lin, Nq = _signed_gap_linearization(basis_a, basis_b, qpoints_b, facets_a, facets_b, second, p, q, b, X, U)
        _gap_hessian_coo!(Is, Js, Vs, offset, w[q, b], lin, basis_a, basis_b, facets_a, facets_b, a, b, Nq)
    else
        for i in 1:L * L
            Is[offset + i] = 1
            Js[offset + i] = 1
            Vs[offset + i] = zero(eltype(Vs))
        end
    end
end

@inline function _select_smoothing_facets!(
    second::Tuple, basis_a, basis_b, qpoints_b, facets_a, facets_b, interactions,
    X, U, q, b, projection_tolerance, a0
)
    second[1][q, b] = _second_facet(
        basis_a, basis_b, qpoints_b, facets_a, facets_b, interactions,
        X, U, q, b, projection_tolerance, a0
    )
    return nothing
end

# kernel for the blended facets and the smoothed gaps, after the one above
@kernel function _smoothed_gap_kernel!(
    points, second, basis_a, basis_b, qpoints_b, facets_a, facets_b, interactions,
    X, U, projection_tolerance
)
    q, b = @index(Global, NTuple)
    p = points[q, b]
    if p.active
        _select_smoothing_facets!(
            second, basis_a, basis_b, qpoints_b, facets_a, facets_b, interactions,
            X, U, q, b, projection_tolerance, Int(p.primary_facet)
        )
        _, lin, _ = _signed_gap_linearization(basis_a, basis_b, qpoints_b, facets_a, facets_b, second, p, q, b, X, U)
        points[q, b] = eltype(points)(true, p.primary_facet, lin.g, p.JxW, p.ξ)
    end
end

# placeholders with the type of the primary facets of a point
@inline _facet_slots(::Nothing) = 0
@inline _facet_slots(::Tuple) = (0, 0)

###############################################################################
# Host side API
###############################################################################
function _second_facets(cache::ContactPairCache)
    cache.gap_smoothing > 0 || return nothing
    spatial_dimension(cache) == 2 && return (cache.smoothing_facets, cache.gap_smoothing)
    K = size(cache.smoothing_facets, 1) ÷ size(cache.contact_points, 1)
    return (cache.smoothing_facets, cache.rim_edges, cache.gap_smoothing, Val(K))
end

# refill the records of the cache with the projections that define the gaps
function _update_gap_points!(cache::ContactPairCache, X, U)
    _invalidate!(cache.projection_state)
    _gap_point_kernel!(KA.get_backend(U))(
        cache.contact_points, _kernel_args(cache)...,
        X, U, cache.projection_tolerance; ndrange = _ndrange(cache), workgroupsize = _workgroupsize(cache)
    )
    return cache.contact_points
end

# the same with the gaps smoothed if the cache asks for it, reusing the
# records if the configuration did not change
function _update_signed_gap_points!(cache::ContactPairCache, X, U)
    _is_current(cache.projection_state, SIGNED_GAP, X, U) && return cache.contact_points
    points = _update_gap_points!(cache, X, U)
    if cache.gap_smoothing > 0
        _smoothed_gap_kernel!(KA.get_backend(U))(
            points, _second_facets(cache), _light_kernel_args(cache)..., cache.interactions,
            X, U, cache.projection_tolerance; ndrange = _ndrange(cache), workgroupsize = _workgroupsize(cache)
        )
    end
    _set_current!(cache.projection_state, SIGNED_GAP, X, U)
    return points
end

"""
$(TYPEDSIGNATURES)
Shape of the array of gap constraints of a contact pair: one per secondary
quadrature point (`num_quadrature_points x num_facets`) or, for
[`Mortar`](@ref), a vector with one per vertex of the secondary surface.
"""
gap_dims(cache::GaussPointPairCache) = _ndrange(cache)

"""
$(TYPEDSIGNATURES)
Number of gap constraints of a contact pair.
"""
num_gaps(cache::ContactPairCache) = prod(gap_dims(cache))

"""
$(TYPEDSIGNATURES)
Signed normal gaps in the configuration `X + U`, written to the array `g` of
size [`gap_dims`](@ref). Those without a valid projection get `inactive_gap`.

The projections are kept in `cache` and reused by [`gap_jvp!`](@ref),
[`gap_vjp!`](@ref), [`gap_hvp!`](@ref), [`gap_jacobian_coo`](@ref) and
[`gap_hessian_coo`](@ref), which therefore have to follow a call to this
function in the same configuration.
"""
function signed_gaps!(g, cache::GaussPointPairCache, X, U, inactive_gap)
    _check_fields(cache, X, U)
    num_facets(cache.side_b) == 0 && return g
    points = _update_signed_gap_points!(cache, X, U)
    map!(p -> ifelse(p.active, p.gap, inactive_gap), g, points)
    return g
end

"""
$(TYPEDSIGNATURES)
Derivative of the gaps in the direction of the nodal field `V`.
"""
gap_jvp!(Jv, cache::GaussPointPairCache, X, U, V) = _point_gap_jvp!(Jv, cache, X, U, V)

function _point_gap_jvp!(Jv, cache::ContactPairCache, X, U, V)
    num_facets(cache.side_b) == 0 && return Jv
    _gap_jvp_kernel!(KA.get_backend(U))(
        Jv, cache.contact_points, _light_kernel_args(cache)..., _second_facets(cache), X, U, V.data; ndrange = _ndrange(cache), workgroupsize = _workgroupsize(cache)
    )
    return Jv
end

"""
$(TYPEDSIGNATURES)
Add ``\\sum_q w_q \\nabla g_q`` to the nodal field `F`.
"""
gap_vjp!(F, cache::GaussPointPairCache, X, U, w) = _point_gap_vjp!(F, cache, X, U, w)

function _point_gap_vjp!(F, cache::ContactPairCache, X, U, w)
    num_facets(cache.side_b) == 0 && return F
    _gap_vjp_kernel!(KA.get_backend(U))(
        F.data, w, cache.contact_points, _light_kernel_args(cache)..., _second_facets(cache), X, U; ndrange = _ndrange(cache), workgroupsize = _workgroupsize(cache)
    )
    return F
end

"""
$(TYPEDSIGNATURES)
Add ``\\sum_q w_q \\nabla^2 g_q V`` to the nodal field `F`.
"""
gap_hvp!(F, cache::GaussPointPairCache, X, U, w, V) = _point_gap_hvp!(F, cache, X, U, w, V)

function _point_gap_hvp!(F, cache::ContactPairCache, X, U, w, V)
    num_facets(cache.side_b) == 0 && return F
    _gap_hvp_kernel!(KA.get_backend(U))(
        F.data, w, cache.contact_points, _light_kernel_args(cache)..., _second_facets(cache), X, U, V.data; ndrange = _ndrange(cache), workgroupsize = _workgroupsize(cache)
    )
    return F
end

"""
$(TYPEDSIGNATURES)
Jacobian of the gaps in coordinate format, with rows in the order of the
array of [`signed_gaps!`](@ref).
"""
gap_jacobian_coo(cache::GaussPointPairCache, X, U) = _point_gap_jacobian_coo(cache, X, U)

function _point_gap_jacobian_coo(cache::ContactPairCache, X, U)
    backend = KA.get_backend(U)
    slots = _facet_slots(_second_facets(cache))
    n = prod(_ndrange(cache)) * _num_local_dofs(cache.side_a.basis, cache.side_b.basis, slots)
    Is, Js = KA.allocate(backend, Int, n), KA.allocate(backend, Int, n)
    Vs = KA.allocate(backend, eltype(U), n)
    n == 0 && return Is, Js, Vs
    _gap_jacobian_coo_kernel!(backend)(
        Is, Js, Vs, cache.contact_points, _light_kernel_args(cache)..., _second_facets(cache), X, U; ndrange = _ndrange(cache), workgroupsize = _workgroupsize(cache)
    )
    return Is, Js, Vs
end

"""
$(TYPEDSIGNATURES)
``\\sum_q w_q \\nabla^2 g_q`` in coordinate format.
"""
gap_hessian_coo(cache::GaussPointPairCache, X, U, w) = _point_gap_hessian_coo(cache, X, U, w)

_point_gap_hessian_coo(cache::ContactPairCache, X, U, w) =
    _point_gap_hessian_coo(_second_facets(cache), cache, X, U, w)

function _point_gap_hessian_coo(second, cache::ContactPairCache, X, U, w)
    slots = _facet_slots(second)
    Is, Js, Vs = _allocate_stiffness_coo(cache, U, _num_local_dofs(cache.side_a.basis, cache.side_b.basis, slots))
    num_facets(cache.side_b) == 0 && return Is, Js, Vs
    _gap_hessian_coo_kernel!(KA.get_backend(U))(
        Is, Js, Vs, w, cache.contact_points, _light_kernel_args(cache)..., second, X, U; ndrange = _ndrange(cache), workgroupsize = _workgroupsize(cache)
    )
    return Is, Js, Vs
end
