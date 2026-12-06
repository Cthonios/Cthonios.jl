# Quadrature-point-to-surface contact.
#
# The secondary surface (side b) is integrated with its quadrature rule over
# its reference configuration. Every quadrature point x_q is projected onto
# each candidate primary facet from the search and the closest projection x̄
# is kept. The point is in contact when
#   * the projection lies on the primary surface (tangential offset below
#     `projection_tolerance` times the facet size),
#   * the two surfaces face each other (n_a ⋅ n_b < 0) and
#   * x_q is behind the primary surface, (x_q - x̄) ⋅ n_a < 0.
# The gap is then g = -|x_q - x̄|, which equals (x_q - x̄) ⋅ n_a whenever the
# projection is inside the facet and stays continuous across facet edges.
#
# Derivatives. The gap depends on the secondary facet only through
# x_q = Σ_i N_i(ξ_q) x_b,i, which is linear in its nodal coordinates, so it is
# differentiated analytically (see GapLinearization.jl) with respect to the
# short vector y = [x_q; x_a] and mapped back to the facet dofs with the shape
# function values N_i(ξ_q). Every kernel below works on CPUs and GPUs alike.

_flat(A::FiniteElementContainers.AbstractField) = A.data
_flat(A::AbstractVector) = A
_flat(A::AbstractArray) = vec(A)

@inline function _shares_node(facets_a, a, facets_b, b, ::Val{NNa}, ::Val{NNb}) where {NNa, NNb}
    shared = false
    for i in 1:NNa
        n = facets_a[i, a]
        for j in 1:NNb
            shared = shared || n == facets_b[j, b]
        end
    end
    return shared
end

@inline function _facet_size(x::SMatrix{ND, NN, T}) where {ND, NN, T}
    h = zero(T)
    for i in 2:NN
        h = max(h, norm(x[:, i] - x[:, 1]))
    end
    return h
end

# Float valued projection of quadrature point q of secondary facet b.
# Returns (active, a, ξ_a, B, gap) where gap is Inf without a valid projection.
@inline function _quadrature_point_projection(
    basis_a::SurfaceBasis{PD, NNa}, basis_b::SurfaceBasis{PD, NNb},
    quad_b, facets_a, facets_b, interactions,
    X, U, q, b, projection_tolerance
) where {PD, NNa, NNb}
    ND = PD + 1
    xb = facet_coordinates(facets_b, X, U, b, Val(ND), Val(NNb))
    T = eltype(xb)
    xq, Jb = surface_position_and_tangents(basis_b, xb, quad_b.points[q])
    nb, _ = normal_and_measure(Jb)

    best_a = 0
    best_dist = typemax(T)
    best_ξ = centroid(domain(basis_a))
    best_B = zero(SMatrix{PD, PD, Float64, PD * PD})
    for m in axes(interactions, 1)
        a = interactions[m, b]
        if a > 0 && !_shares_node(facets_a, a, facets_b, b, Val(NNa), Val(NNb))
            xa = facet_coordinates(facets_a, X, U, a, Val(ND), Val(NNa))
            ξ, B = closest_point_projection(basis_a, xa, xq)
            x̄ = xa * shape_function_values(basis_a, ξ)
            dist = norm(xq - x̄)
            if dist < best_dist
                best_a = a
                best_dist = dist
                best_ξ = ξ
                best_B = B
            end
        end
    end

    if best_a == 0
        return false, 0, best_ξ, best_B, typemax(T)
    end

    xa = facet_coordinates(facets_a, X, U, best_a, Val(ND), Val(NNa))
    x̄, Ja = surface_position_and_tangents(basis_a, xa, best_ξ)
    na, _ = normal_and_measure(Ja)
    d = xq - x̄
    gn = dot(na, d)
    lateral = norm(d - gn * na)
    valid = lateral <= projection_tolerance * _facet_size(xa) && dot(na, nb) < zero(T)
    g = ifelse(gn < zero(T), -best_dist, best_dist)
    gap = ifelse(valid, g, typemax(T))
    active = valid && g < zero(T)
    return active, best_a, best_ξ, best_B, gap
end


# y = [Σ_i N_i F_b,i; F_a] for a nodal field F (or F + G)
@inline function _gather_y(
    basis_a::SurfaceBasis{PD, NNa}, basis_b::SurfaceBasis{PD, NNb},
    facets_a, facets_b, a, b, ξq, F, G
) where {PD, NNa, NNb}
    ND = PD + 1
    fq = facet_coordinates(facets_b, F, G, b, Val(ND), Val(NNb)) * shape_function_values(basis_b, ξq)
    fa = facet_coordinates(facets_a, F, G, a, Val(ND), Val(NNa))
    return vcat(fq, SVector{ND * NNa, eltype(fa)}(fa.data))
end

# reference measure (length or area) times the quadrature weight
@inline function _reference_JxW(basis_b::SurfaceBasis{PD, NNb}, quad_b, facets_b, X, b, q) where {PD, NNb}
    ND = PD + 1
    Xb = facet_coordinates(facets_b, X, _Zeros(), b, Val(ND), Val(NNb))
    _, J = surface_position_and_tangents(basis_b, Xb, quad_b.points[q])
    _, dA = normal_and_measure(J)
    return dA * quad_b.weights[q]
end

# stand in for a zero nodal field
struct _Zeros end
@inline Base.getindex(::_Zeros, i) = false


# local entry i of the facet dof vector z = [x_b (flattened); x_a (flattened)]
# maps to y entry `yi` with weight `w`, and to the global (flat) dof `k`
@inline function _local_dof_map(
    basis_b::SurfaceBasis{PD, NNb}, facets_a, facets_b, a, b, Nq, i
) where {PD, NNb}
    ND = PD + 1
    NB = ND * NNb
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

@inline _num_local_dofs(::SurfaceBasis{PD, NNa}, ::SurfaceBasis{PD, NNb}) where {PD, NNa, NNb} =
    (PD + 1) * (NNa + NNb)

# add the y-space vector r_y to the global vector R
@inline function _scatter_y!(R, r_y, basis_a, basis_b, facets_a, facets_b, a, b, Nq)
    for i in 1:_num_local_dofs(basis_a, basis_b)
        yi, w, k = _local_dof_map(basis_b, facets_a, facets_b, a, b, Nq, i)
        Atomix.@atomic R[k] += w * r_y[yi]
    end
end

# gap linearization at quadrature point q of secondary facet b and primary
# facet a, with (ξa, B) from the projection
@inline function _gap_linearization(
    basis_a::SurfaceBasis{PD, NNa}, basis_b::SurfaceBasis{PD, NNb},
    facets_a, facets_b, a, b, ξq, X, U, ξa, B
) where {PD, NNa, NNb}
    ND = PD + 1
    xq = facet_coordinates(facets_b, X, U, b, Val(ND), Val(NNb)) * shape_function_values(basis_b, ξq)
    xa = facet_coordinates(facets_a, X, U, a, Val(ND), Val(NNa))
    return GapLinearization(basis_a, xa, xq, ξa, B)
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
###############################################################################
@kernel function _gap_kernel!(
    gaps, basis_a, basis_b, quad_b, facets_a, facets_b, interactions,
    X, U, projection_tolerance
)
    q, b = @index(Global, NTuple)
    _, _, _, _, g = _quadrature_point_projection(
        basis_a, basis_b, quad_b, facets_a, facets_b, interactions,
        X, U, q, b, projection_tolerance
    )
    gaps[q, b] = g
end

@kernel function _energy_kernel!(
    E, form, basis_a, basis_b, quad_b, facets_a, facets_b, interactions,
    X, U, projection_tolerance
)
    q, b = @index(Global, NTuple)
    active, _, _, _, gap = _quadrature_point_projection(
        basis_a, basis_b, quad_b, facets_a, facets_b, interactions,
        X, U, q, b, projection_tolerance
    )
    e = zero(eltype(E))
    if active
        e = energy_density(form, gap) * _reference_JxW(basis_b, quad_b, facets_b, X, b, q)
    end
    E[q, b] = e
end

@kernel function _residual_kernel!(
    R, form, basis_a, basis_b, quad_b, facets_a, facets_b, interactions,
    X, U, projection_tolerance
)
    q, b = @index(Global, NTuple)
    active, a, ξa, B, gap = _quadrature_point_projection(
        basis_a, basis_b, quad_b, facets_a, facets_b, interactions,
        X, U, q, b, projection_tolerance
    )
    if active
        ξq = quad_b.points[q]
        JxW = _reference_JxW(basis_b, quad_b, facets_b, X, b, q)
        lin = _gap_linearization(basis_a, basis_b, facets_a, facets_b, a, b, ξq, X, U, ξa, B)
        de, _ = energy_density_derivatives(form, gap)
        r_y = (de * JxW) * gap_gradient(lin)
        Nq = shape_function_values(basis_b, ξq)
        _scatter_y!(R, r_y, basis_a, basis_b, facets_a, facets_b, a, b, Nq)
    end
end

@kernel function _matrix_action_kernel!(
    Hv, form, basis_a, basis_b, quad_b, facets_a, facets_b, interactions,
    X, U, V, projection_tolerance
)
    q, b = @index(Global, NTuple)
    active, a, ξa, B, gap = _quadrature_point_projection(
        basis_a, basis_b, quad_b, facets_a, facets_b, interactions,
        X, U, q, b, projection_tolerance
    )
    if active
        ξq = quad_b.points[q]
        JxW = _reference_JxW(basis_b, quad_b, facets_b, X, b, q)
        lin = _gap_linearization(basis_a, basis_b, facets_a, facets_b, a, b, ξq, X, U, ξa, B)
        v_y = _gather_y(basis_a, basis_b, facets_a, facets_b, a, b, ξq, V, _Zeros())
        Kv_y = _quadrature_point_hessian_action(form, lin, v_y, gap, JxW)
        Nq = shape_function_values(basis_b, ξq)
        _scatter_y!(Hv, Kv_y, basis_a, basis_b, facets_a, facets_b, a, b, Nq)
    end
end

@kernel function _stiffness_coo_kernel!(
    Is, Js, Vs, form, basis_a, basis_b, quad_b, facets_a, facets_b, interactions,
    X, U, projection_tolerance
)
    q, b = @index(Global, NTuple)
    L = _num_local_dofs(basis_a, basis_b)
    NQ = length(quad_b.weights)
    offset = ((b - 1) * NQ + (q - 1)) * L * L
    active, a, ξa, B, gap = _quadrature_point_projection(
        basis_a, basis_b, quad_b, facets_a, facets_b, interactions,
        X, U, q, b, projection_tolerance
    )
    if active
        ξq = quad_b.points[q]
        JxW = _reference_JxW(basis_b, quad_b, facets_b, X, b, q)
        lin = _gap_linearization(basis_a, basis_b, facets_a, facets_b, a, b, ξq, X, U, ξa, B)
        Nq = shape_function_values(basis_b, ξq)
        for j in 1:L
            yj, wj, kj = _local_dof_map(basis_b, facets_a, facets_b, a, b, Nq, j)
            # column yj of the y space Hessian
            e_j = setindex(zero(gap_gradient(lin)), one(gap), yj)
            K_j = _quadrature_point_hessian_action(form, lin, e_j, gap, JxW)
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
    cache.side_a.basis, cache.side_b.basis, cache.side_b.quadrature,
    cache.side_a.facets, cache.side_b.facets, cache.interactions
)

_ndrange(cache::ContactPairCache) = (num_quadrature_points(cache.side_b), num_facets(cache.side_b))

function _check_fields(cache::ContactPairCache, Xf, Uf)
    if length(Xf) != length(Uf)
        throw(DimensionMismatch("X and U have different sizes"))
    end
    if length(Xf) % spatial_dimension(cache) != 0
        throw(DimensionMismatch("Field length is not a multiple of the spatial dimension"))
    end
end

"""
$(TYPEDSIGNATURES)
Signed gap at every quadrature point of the secondary surface,
`num_quadrature_points x num_facets(side_b)`: negative in penetration and
`Inf` where the point has no valid projection onto the primary surface.
Uses the candidates of the last [`update_interactions!`](@ref).
"""
function contact_gaps(cache::ContactPairCache, X, U)
    Xf, Uf = _flat(X), _flat(U)
    _check_fields(cache, Xf, Uf)
    backend = KA.get_backend(Uf)
    gaps = KA.allocate(backend, eltype(Uf), _ndrange(cache)...)
    num_facets(cache.side_b) == 0 && return gaps
    _gap_kernel!(backend)(
        gaps, _kernel_args(cache)..., Xf, Uf, cache.projection_tolerance;
        ndrange = _ndrange(cache)
    )
    KA.synchronize(backend)
    return gaps
end

"""
$(TYPEDSIGNATURES)
Contact energy of a contact pair (or a `NamedTuple` of them) in the
configuration `X + U`. Uses the candidates of the last
[`update_interactions!`](@ref).
"""
function contact_energy(form::AbstractContactFormulation, cache::ContactPairCache, X, U)
    Xf, Uf = _flat(X), _flat(U)
    _check_fields(cache, Xf, Uf)
    num_facets(cache.side_b) == 0 && return zero(eltype(Uf))
    backend = KA.get_backend(Uf)
    E = KA.zeros(backend, eltype(Uf), _ndrange(cache)...)
    _energy_kernel!(backend)(
        E, form, _kernel_args(cache)..., Xf, Uf, cache.projection_tolerance;
        ndrange = _ndrange(cache)
    )
    KA.synchronize(backend)
    return sum(E)
end

function contact_energy(form::AbstractContactFormulation, caches::NamedTuple, X, U)
    return sum(cache -> contact_energy(form, cache, X, U), values(caches); init = zero(eltype(_flat(U))))
end

"""
$(TYPEDSIGNATURES)
Add the gradient of the contact energy with respect to `U` (the contact
residual / internal force) to `R`, which has the layout of `U`.
"""
function assemble_contact_vector!(R, form::AbstractContactFormulation, cache::ContactPairCache, X, U)
    Xf, Uf, Rf = _flat(X), _flat(U), _flat(R)
    _check_fields(cache, Xf, Uf)
    length(Rf) == length(Uf) || throw(DimensionMismatch("R and U have different sizes"))
    num_facets(cache.side_b) == 0 && return R
    backend = KA.get_backend(Uf)
    _residual_kernel!(backend)(
        Rf, form, _kernel_args(cache)..., Xf, Uf, cache.projection_tolerance;
        ndrange = _ndrange(cache)
    )
    KA.synchronize(backend)
    return R
end

function assemble_contact_vector!(R, form::AbstractContactFormulation, caches::NamedTuple, X, U)
    for cache in values(caches)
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
    Xf, Uf, Vf, Hvf = _flat(X), _flat(U), _flat(V), _flat(Hv)
    _check_fields(cache, Xf, Uf)
    length(Vf) == length(Uf) || throw(DimensionMismatch("V and U have different sizes"))
    length(Hvf) == length(Uf) || throw(DimensionMismatch("Hv and U have different sizes"))
    num_facets(cache.side_b) == 0 && return Hv
    backend = KA.get_backend(Uf)
    _matrix_action_kernel!(backend)(
        Hvf, form, _kernel_args(cache)..., Xf, Uf, Vf, cache.projection_tolerance;
        ndrange = _ndrange(cache)
    )
    KA.synchronize(backend)
    return Hv
end

function assemble_contact_matrix_action!(
    Hv, form::AbstractContactFormulation, caches::NamedTuple, X, U, V
)
    for cache in values(caches)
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
    Xf, Uf = _flat(X), _flat(U)
    _check_fields(cache, Xf, Uf)
    backend = KA.get_backend(Uf)
    ND = spatial_dimension(cache)
    L = ND * (num_nodes_per_facet(cache.side_a) + num_nodes_per_facet(cache.side_b))
    NQ, NF = _ndrange(cache)
    n = NQ * NF * L * L
    Is = KA.allocate(backend, Int, n)
    Js = KA.allocate(backend, Int, n)
    Vs = KA.allocate(backend, eltype(Uf), n)
    NF == 0 && return Is, Js, Vs
    _stiffness_coo_kernel!(backend)(
        Is, Js, Vs, form, _kernel_args(cache)..., Xf, Uf, cache.projection_tolerance;
        ndrange = (NQ, NF)
    )
    KA.synchronize(backend)
    return Is, Js, Vs
end

"""
$(TYPEDSIGNATURES)
Contact stiffness (Hessian of the contact energy with respect to `U`) as a
`SparseMatrixCSC` over all dofs of `U`, with dof `k` of node `n` at index
`(n - 1) * ND + k`. The blocks are computed on the backend of `U` and
assembled on the host.
"""
function contact_stiffness(form::AbstractContactFormulation, cache::ContactPairCache, X, U)
    return contact_stiffness(form, (cache,), X, U)
end

function contact_stiffness(
    form::AbstractContactFormulation,
    caches::Union{NamedTuple, Tuple}, X, U
)
    n_dofs = length(_flat(U))
    T = eltype(_flat(U))
    Is, Js, Vs = Int[], Int[], T[]
    for cache in values(caches)
        I_c, J_c, V_c = contact_stiffness_coo(form, cache, X, U)
        append!(Is, Array(I_c))
        append!(Js, Array(J_c))
        append!(Vs, Array(V_c))
    end
    K = sparse(Is, Js, Vs, n_dofs, n_dofs)
    return dropzeros!(K)
end
