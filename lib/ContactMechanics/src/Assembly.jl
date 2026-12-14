# Quadrature-point-to-surface contact.
#
# The secondary surface (side b) is integrated with its quadrature rule over
# its reference configuration. Every quadrature point x_q is projected onto
# each candidate primary facet from the search. A projection x̄ is valid when
#   * it lies on the primary surface (tangential offset below
#     `projection_tolerance` times the facet size),
#   * the two surfaces face each other (n_a ⋅ n_b < 0) and
#   * in the reference configuration X_q is not behind the facet by more than
#     the same tolerance, which rules out pairing the two faces of a thin wall
#     through its thickness in self contact,
# and the closest valid projection is kept. The point is in contact when it is
# behind the primary surface, (x_q - x̄) ⋅ n_a < 0. The gap is then
# g = -|x_q - x̄|, which equals (x_q - x̄) ⋅ n_a whenever the projection is
# inside the facet and stays continuous across facet edges.
#
# Self contact is a pair of a sideset with itself. Every point is then both
# secondary and primary, which is the symmetric two-pass treatment.
#
# Derivatives. The gap depends on the secondary facet only through
# x_q = Σ_i N_i(ξ_q) x_b,i, which is linear in its nodal coordinates, so it is
# differentiated analytically (see GapLinearization.jl) with respect to the
# short vector y = [x_q; x_a] and mapped back to the facet dofs with the shape
# function values N_i(ξ_q). Every kernel below works on CPUs and GPUs alike.

@inline function _facet_size(x::SMatrix{ND, NN, T}) where {ND, NN, T}
    h = zero(T)
    for i in 2:NN
        h = max(h, norm(x[:, i] - x[:, 1]))
    end
    return h
end

# whether the projection ξ of x_q onto a facet is valid (see above), the
# distance to it and the normal component of that distance
@inline function _check_projection(basis_a, xa, Xa, xq, Xq, nb, ξ, projection_tolerance)
    anywhere = isinf(projection_tolerance)
    x̄, Ja = surface_position_and_tangents(basis_a, xa, ξ)
    na, _ = normal_and_measure(Ja)
    d = xq - x̄
    gn = dot(na, d)
    on_facet = norm(d - gn * na) <= projection_tolerance * _facet_size(xa)
    facing = dot(na, nb) < 0
    # the reference configuration is free of contact, so a point that
    # starts behind the facet pairs with it through the material
    X̄, JA = surface_position_and_tangents(basis_a, Xa, ξ)
    NA, _ = normal_and_measure(JA)
    in_front = dot(NA, Xq - X̄) >= -projection_tolerance * _facet_size(Xa)
    return anywhere || (on_facet && facing && in_front), norm(d), gn
end

# Float valued projection of quadrature point q of secondary facet b onto the
# closest valid candidate. Returns (active, a, ξ_a, B, gap) where gap is Inf
# without a valid projection.
@inline function _quadrature_point_projection(
    basis_a::SurfaceBasis{PD, NNa}, basis_b::SurfaceBasis{PD, NNb},
    points_b, facets_a, facets_b, interactions,
    X, U, q, b, projection_tolerance
) where {PD, NNa, NNb}
    ND = PD + 1
    ξq = _quadrature_point(points_b, q, Val(PD))
    xb = facet_coordinates(facets_b, X, U, b, Val(ND), Val(NNb))
    T = eltype(xb)
    xq, Jb = surface_position_and_tangents(basis_b, xb, ξq)
    nb, _ = normal_and_measure(Jb)
    Xq = facet_coordinates(facets_b, X, _Zeros(), b, Val(ND), Val(NNb)) * shape_function_values(basis_b, ξq)

    best_a = 0
    best_dist = typemax(T)
    best_gn = zero(T)
    best_ξ = centroid(domain(basis_a))
    best_B = zero(SMatrix{PD, PD, Float64, PD * PD})
    for m in axes(interactions, 1)
        a = interactions[m, b]
        if a > 0
            xa = facet_coordinates(facets_a, X, U, a, Val(ND), Val(NNa))
            ξ, B = closest_point_projection(basis_a, xa, xq)
            Xa = facet_coordinates(facets_a, X, _Zeros(), a, Val(ND), Val(NNa))
            valid, dist, gn = _check_projection(basis_a, xa, Xa, xq, Xq, nb, ξ, projection_tolerance)
            if valid && dist < best_dist
                best_a = a
                best_dist = dist
                best_gn = gn
                best_ξ = ξ
                best_B = B
            end
        end
    end

    g = ifelse(best_gn < zero(T), -best_dist, best_dist)
    active = best_a > 0 && g < zero(T)
    return active, best_a, best_ξ, best_B, g
end


# y = [Σ_i N_i F_b,i; F_a] for a nodal field F, with Nq the secondary shape
# function values at the quadrature point
@inline function _gather_y(
    ::SurfaceBasis{PD, NNa}, ::SurfaceBasis{PD, NNb}, facets_a, facets_b, a, b, Nq, F
) where {PD, NNa, NNb}
    ND = PD + 1
    fq = facet_coordinates(facets_b, F, _Zeros(), b, Val(ND), Val(NNb)) * Nq
    fa = facet_coordinates(facets_a, F, _Zeros(), a, Val(ND), Val(NNa))
    return vcat(fq, SVector{ND * NNa, eltype(fa)}(fa.data))
end

# reference measure (length or area) times the quadrature weight
@inline function _reference_JxW(
    basis_b::SurfaceBasis{PD, NNb}, points_b, weights_b, facets_b, X, b, q
) where {PD, NNb}
    ND = PD + 1
    Xb = facet_coordinates(facets_b, X, _Zeros(), b, Val(ND), Val(NNb))
    _, J = surface_position_and_tangents(basis_b, Xb, _quadrature_point(points_b, q, Val(PD)))
    _, dA = normal_and_measure(J)
    return dA * weights_b[q]
end

# stand in for a zero nodal field
struct _Zeros end
@inline Base.getindex(::_Zeros, i) = false


# local entry i of the facet dof vector z = [x_b (flattened); x_a (flattened)]
# maps to y entry `yi` with weight `w`, and to the global (flat) dof `k`
@inline function _local_dof_map(
    basis_b::SurfaceBasis{PD}, facets_a, facets_b, a, b, Nq, i
) where PD
    ND = PD + 1
    NB = ND * num_surface_nodes(basis_b)
    if i <= NB
        n = (i - 1) ÷ ND + 1
        d = (i - 1) % ND + 1
        return d, Nq[n], (facets_b[n, b] - 1) * ND + d
    else
        j = i - NB
        n = (j - 1) ÷ ND + 1
        d = (j - 1) % ND + 1
        return ND + j, one(eltype(Nq)), (facets_a[n, a] - 1) * ND + d
    end
end

# padded nodes have no dofs
@inline _num_local_dofs(basis_a::SurfaceBasis{PD}, basis_b::SurfaceBasis{PD}) where PD =
    (PD + 1) * (num_surface_nodes(basis_a) + num_surface_nodes(basis_b))

# add the y-space vector r_y to the global vector R
@inline function _scatter_y!(R, r_y, basis_a, basis_b, facets_a, facets_b, a, b, Nq)
    for i in 1:_num_local_dofs(basis_a, basis_b, a)
        yi, w, k = _local_dof_map(basis_b, facets_a, facets_b, a, b, Nq, i)
        Atomix.@atomic R[k] += w * r_y[yi]
    end
end

# gap linearization of quadrature point q of secondary facet b at its stored
# projection p, together with the secondary shape function values there
@inline function _gap_linearization(
    basis_a::SurfaceBasis{PD, NNa}, basis_b::SurfaceBasis{PD, NNb},
    qpoints_b, facets_a, facets_b, p::ContactPoint, q, b, X, U
) where {PD, NNa, NNb}
    ND = PD + 1
    ξq = _quadrature_point(qpoints_b, q, Val(PD))
    Nq = shape_function_values(basis_b, ξq)
    xq = facet_coordinates(facets_b, X, U, b, Val(ND), Val(NNb)) * Nq
    xa = facet_coordinates(facets_a, X, U, Int(p.primary_facet), Val(ND), Val(NNa))
    return GapLinearization(basis_a, xa, xq, p.ξ), Nq
end

# action of the quadrature point energy Hessian (in y space) on v,
#   K_y v = JxW (e''(g) (∇g ⋅ v) ∇g + e'(g) ∇²g v)
@inline function _quadrature_point_hessian_action(form, lin, v, gap, JxW)
    ∇g = gap_gradient(lin)
    de, d2e = energy_density_derivatives(form, gap)
    return JxW * (d2e * dot(∇g, v) * ∇g + de * gap_hessian_action(lin, v))
end

###############################################################################
# Kernels
#
# The search candidates and the closest point projection live in one kernel
# that fills a compact ContactPoint per secondary quadrature point. The energy
# and its derivatives are light kernels on top of those records which rebuild
# the gap linearization at the stored projection. Keeping the projection loop
# and the linearization in separate kernels matters: together they compile
# several times slower on GPUs than apart.
###############################################################################
@kernel function _contact_point_kernel!(
    points, basis_a, basis_b, qpoints_b, weights_b, facets_a, facets_b, interactions,
    X, U, projection_tolerance
)
    q, b = @index(Global, NTuple)
    active, a, ξa, _, gap = _quadrature_point_projection(
        basis_a, basis_b, qpoints_b, facets_a, facets_b, interactions,
        X, U, q, b, projection_tolerance
    )
    JxW = _reference_JxW(basis_b, qpoints_b, weights_b, facets_b, X, b, q)
    points[q, b] = eltype(points)(active, a, gap, JxW, ξa)
end

@kernel function _gap_kernel!(gaps, points)
    q, b = @index(Global, NTuple)
    gaps[q, b] = points[q, b].gap
end

@kernel function _energy_kernel!(E, form, points)
    q, b = @index(Global, NTuple)
    p = points[q, b]
    E[q, b] = ifelse(p.active, energy_density(form, p.gap) * p.JxW, zero(eltype(E)))
end

@kernel function _residual_kernel!(
    R, form, points, basis_a, basis_b, qpoints_b, facets_a, facets_b, X, U
)
    q, b = @index(Global, NTuple)
    p = points[q, b]
    if p.active
        lin, Nq = _gap_linearization(basis_a, basis_b, qpoints_b, facets_a, facets_b, p, q, b, X, U)
        de, _ = energy_density_derivatives(form, p.gap)
        r_y = (de * p.JxW) * gap_gradient(lin)
        _scatter_y!(R, r_y, basis_a, basis_b, facets_a, facets_b, Int(p.primary_facet), b, Nq)
    end
end

@kernel function _matrix_action_kernel!(
    Hv, form, points, basis_a, basis_b, qpoints_b, facets_a, facets_b, X, U, V
)
    q, b = @index(Global, NTuple)
    p = points[q, b]
    if p.active
        a = Int(p.primary_facet)
        lin, Nq = _gap_linearization(basis_a, basis_b, qpoints_b, facets_a, facets_b, p, q, b, X, U)
        v_y = _gather_y(basis_a, basis_b, facets_a, facets_b, a, b, Nq, V)
        Kv_y = _quadrature_point_hessian_action(form, lin, v_y, p.gap, p.JxW)
        _scatter_y!(Hv, Kv_y, basis_a, basis_b, facets_a, facets_b, a, b, Nq)
    end
end

@kernel function _stiffness_coo_kernel!(
    Is, Js, Vs, form, points, basis_a, basis_b, qpoints_b, facets_a, facets_b, X, U
)
    q, b = @index(Global, NTuple)
    L = _num_local_dofs(basis_a, basis_b)
    NQ = size(points, 1)
    offset = ((b - 1) * NQ + (q - 1)) * L * L
    p = points[q, b]
    if p.active
        a = Int(p.primary_facet)
        lin, Nq = _gap_linearization(basis_a, basis_b, qpoints_b, facets_a, facets_b, p, q, b, X, U)
        for j in 1:L
            yj, wj, kj = _local_dof_map(basis_b, facets_a, facets_b, a, b, Nq, j)
            # column yj of the y space Hessian
            e_j = setindex(zero(gap_gradient(lin)), one(p.gap), yj)
            K_j = _quadrature_point_hessian_action(form, lin, e_j, p.gap, p.JxW)
            for i in 1:L
                yi, wi, ki = _local_dof_map(basis_b, facets_a, facets_b, a, b, Nq, i)
                Is[offset + (j - 1) * L + i] = ki
                Js[offset + (j - 1) * L + i] = kj
                Vs[offset + (j - 1) * L + i] = wi * wj * K_j[yi]
            end
        end
    else
        for i in 1:L * L
            Is[offset + i] = 1
            Js[offset + i] = 1
            Vs[offset + i] = zero(eltype(Vs))
        end
    end
end

###############################################################################
# Host side API
###############################################################################
_kernel_args(cache::ContactPairCache) = (
    cache.side_a.basis, cache.side_b.basis,
    cache.side_b.quadrature_points, cache.side_b.quadrature_weights,
    cache.side_a.facets, cache.side_b.facets, cache.interactions
)

_ndrange(cache::ContactPairCache) = (num_quadrature_points(cache.side_b), num_facets(cache.side_b))

# contact surfaces have too few points for the default size on CPUs, which would
# leave most threads idle
_workgroupsize(cache::ContactPairCache) = _workgroupsize(KA.get_backend(cache.contact_points))
_workgroupsize(::KA.CPU) = 16
_workgroupsize(::KA.Backend) = nothing

_light_kernel_args(cache::ContactPairCache) = (
    cache.side_a.basis, cache.side_b.basis, cache.side_b.quadrature_points,
    cache.side_a.facets, cache.side_b.facets
)

# Project every secondary quadrature point in the configuration X + U. The
# records live in the cache unless U has a different element type (e.g. dual
# numbers), in which case a temporary array is used. They are reused if the
# configuration did not change.
function _update_contact_points!(cache::ContactPairCache, X, U)
    backend = KA.get_backend(U)
    T = promote_type(eltype(X), eltype(U))
    points = cache.contact_points
    state = cache.projection_state
    in_cache = T === _value_type(eltype(points))
    if in_cache
        _is_current(state, CLOSEST_POINT, X, U) && return points
        _invalidate!(state)
    else
        P = contact_point_type(cache.side_a.basis, T)
        points = KA.allocate(backend, P, size(points))
    end
    _contact_point_kernel!(backend)(
        points, _kernel_args(cache)..., X, U, cache.projection_tolerance;
        ndrange = _ndrange(cache), workgroupsize = _workgroupsize(cache)
    )
    in_cache && _set_current!(state, CLOSEST_POINT, X, U)
    return points
end

function _check_fields(cache::ContactPairCache, X::H1Field, U::H1Field)
    if size(X) != size(U)
        throw(DimensionMismatch("X and U have different sizes"))
    end
    if length(X) % spatial_dimension(cache) != 0
        throw(DimensionMismatch("Field length is not a multiple of the spatial dimension"))
    end
end

"""
$(TYPEDSIGNATURES)
Signed gap at every quadrature point of the secondary surface,
`num_quadrature_points x num_facets(side_b)`: negative in penetration and
`Inf` where the point has no valid projection onto the primary surface. With
[`Mortar`](@ref) a vector with the averaged gap of every multiplier instead.
Uses the candidates of the last [`update_interactions!`](@ref).
"""
function contact_gaps(cache::GaussPointPairCache, X, U)
    _check_fields(cache, X, U)
    backend = KA.get_backend(U)
    gaps = KA.allocate(backend, eltype(U), _ndrange(cache))
    num_facets(cache.side_b) == 0 && return gaps
    points = _update_contact_points!(cache, X, U)
    _gap_kernel!(backend)(gaps, points; ndrange = _ndrange(cache), workgroupsize = _workgroupsize(cache))
    return gaps
end

"""
$(TYPEDSIGNATURES)
Contact energy of a contact pair (or a vector of them) in the
configuration `X + U`. Uses the candidates of the last
[`update_interactions!`](@ref).
"""
function contact_energy(form::AbstractContactFormulation, cache::ContactPairCache, X, U)
    _check_fields(cache, X, U)
    num_facets(cache.side_b) == 0 && return zero(eltype(U))
    backend = KA.get_backend(U)
    E = KA.zeros(backend, eltype(U), _ndrange(cache)...)
    points = _update_contact_points!(cache, X, U)
    _energy_kernel!(backend)(E, form, points; ndrange = _ndrange(cache), workgroupsize = _workgroupsize(cache))
    return sum(E)
end

function contact_energy(form::AbstractContactFormulation, caches::AbstractVector{<:ContactPairCache}, X, U)
    E = zero(eltype(U))
    for cache in caches
        E += contact_energy(form, cache, X, U)
    end
    return E
end

"""
$(TYPEDSIGNATURES)
Add the gradient of the contact energy with respect to `U` (the contact
residual / internal force) to `R`, which has the layout of `U`.
"""
function assemble_contact_vector!(R, form::AbstractContactFormulation, cache::ContactPairCache, X, U)
    _check_fields(cache, X, U)
    size(R) == size(U) || throw(DimensionMismatch("R and U have different sizes"))
    num_facets(cache.side_b) == 0 && return R
    backend = KA.get_backend(U)
    points = _update_contact_points!(cache, X, U)
    _residual_kernel!(backend)(
        R.data, form, points, _light_kernel_args(cache)..., X, U;
        ndrange = _ndrange(cache), workgroupsize = _workgroupsize(cache)
    )
    return R
end

function assemble_contact_vector!(R, form::AbstractContactFormulation, caches::AbstractVector{<:ContactPairCache}, X, U)
    for cache in caches
        assemble_contact_vector!(R, form, cache, X, U)
    end
    return R
end

"""
$(TYPEDSIGNATURES)
Add the action of the contact stiffness (Hessian of the contact energy) on
`V` to `Hv`; all fields have the layout of `U`.
"""
function assemble_contact_matrix_action!(
    Hv, form::AbstractContactFormulation, cache::ContactPairCache, X, U, V
)
    _check_fields(cache, X, U)
    size(V) == size(U) || throw(DimensionMismatch("V and U have different sizes"))
    size(Hv) == size(U) || throw(DimensionMismatch("Hv and U have different sizes"))
    num_facets(cache.side_b) == 0 && return Hv
    backend = KA.get_backend(U)
    points = _update_contact_points!(cache, X, U)
    _matrix_action_kernel!(backend)(
        Hv.data, form, points, _light_kernel_args(cache)..., X, U, V.data;
        ndrange = _ndrange(cache), workgroupsize = _workgroupsize(cache)
    )
    return Hv
end

function assemble_contact_matrix_action!(
    Hv, form::AbstractContactFormulation, caches::AbstractVector{<:ContactPairCache}, X, U, V
)
    for cache in caches
        assemble_contact_matrix_action!(Hv, form, cache, X, U, V)
    end
    return Hv
end

"""
$(TYPEDSIGNATURES)
Contact stiffness in coordinate format: `(I, J, V)` arrays on the backend of
`U` with one dense block per secondary quadrature point (inactive points hold
zeros at `(1, 1)`). Dof `k` of node `n` has index `(n - 1) * ND + k`.
"""
function contact_stiffness_coo(form::AbstractContactFormulation, cache::ContactPairCache, X, U)
    _check_fields(cache, X, U)
    Is, Js, Vs = _allocate_stiffness_coo(cache, U)
    num_facets(cache.side_b) == 0 && return Is, Js, Vs
    points = _update_contact_points!(cache, X, U)
    _stiffness_coo_kernel!(KA.get_backend(U))(
        Is, Js, Vs, form, points, _light_kernel_args(cache)..., X, U;
        ndrange = _ndrange(cache), workgroupsize = _workgroupsize(cache)
    )
    return Is, Js, Vs
end

function _allocate_stiffness_coo(
    cache::ContactPairCache, U, L = _num_local_dofs(cache.side_a.basis, cache.side_b.basis)
)
    backend = KA.get_backend(U)
    n = prod(_ndrange(cache)) * L * L
    return KA.allocate(backend, Int, n), KA.allocate(backend, Int, n), KA.allocate(backend, eltype(U), n)
end

"""
$(TYPEDSIGNATURES)
Contact stiffness (Hessian of the contact energy with respect to `U`) as a
`SparseMatrixCSC` over all dofs of `U`, with dof `k` of node `n` at index
`(n - 1) * ND + k`. The blocks are computed on the backend of `U` and
assembled on the host.
"""
function contact_stiffness(form::AbstractContactFormulation, cache::ContactPairCache, X, U)
    return contact_stiffness(form, [cache], X, U)
end

function contact_stiffness(form::AbstractContactFormulation, caches::AbstractVector{<:ContactPairCache}, X, U)
    return _sparse_stiffness([contact_stiffness_coo(form, c, X, U) for c in caches], U)
end

function _sparse_stiffness(blocks, U)
    n_dofs = length(U)
    Is, Js, Vs = Int[], Int[], eltype(U)[]
    for (I_c, J_c, V_c) in blocks
        append!(Is, Array(I_c))
        append!(Js, Array(J_c))
        append!(Vs, Array(V_c))
    end
    K = sparse(Is, Js, Vs, n_dofs, n_dofs)
    return dropzeros!(K)
end
