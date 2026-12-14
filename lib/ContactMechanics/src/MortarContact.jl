# Mortar contact.
#
# With Φ_A a hat function on the vertices of the secondary surface the gap is
# averaged over the part of it that has a projection onto the primary surface,
#
#   g_A = ∫ Φ_A g dA₀ / a_A,   a_A = ∫ Φ_A dA₀,
#
# and contact acts on g_A instead of the pointwise gap g. With quadrature
#
#   g_A = Σ_q P_Aq g_q,   P_Aq = Φ_A(ξ_q) w_q / a_A,   Σ_q P_Aq = 1
#
# where g_q are the signed gaps of GapConstraint.jl. P is constant while the
# points with a projection stay the same, so with J_q = ∂g_q/∂u
#
#   ∇g_A = Σ_q P_Aq J_q,   Σ_A λ_A ∇²g_A = Σ_q (Pᵀλ)_q ∇²g_q.
#
# Every derivative is thus one of the pointwise gaps with P applied to its
# result or Pᵀ to its argument. Pᵀλ are the forces at the quadrature points
# that belong to the nodal forces λ, which scale friction. A formulation with
# energy density e has the energy Σ_A a_A e(g_A).
#
# The secondary surface is not split at the edges of primary facets, so
# integrals over facets that such an edge crosses are approximate.

# more points than GaussPointToSurface since they do not add constraints. The
# rule of degree 3 on triangles has a negative weight
function default_q_degree(::Mortar, el)
    el isa ReferenceFiniteElements.AbstractTri && return 2
    return polynomial_degree(el) + 2
end

default_gap_smoothing(::GaussPointToSurface, side_a, X) = 0.

# The force at a quadrature point jumps where it crosses from one primary facet
# to the next unless the gap is smoothed. GaussPointToSurface can balance that
# with the multiplier of the point, but here it is tied to those of the others.
function default_gap_smoothing(::Mortar, side_a, X)
    (num_facets(side_a) == 0 || (spatial_dimension(side_a) == 2 && num_nodes_per_facet(side_a) != 2)) && return 0.
    nv = _num_vertices(side_a.basis.domain)
    return 0.2 * minimum(eachcol(side_a.facets)) do nodes
        minimum(v -> norm(X[:, nodes[v]] - X[:, nodes[mod1(v + 1, nv)]]), 1:nv)
    end
end

_num_vertices(d::ParametricDomain) = d.shape == INTERVAL ? 2 : d.shape == TRIANGLE ? 3 : 4

# values at ξ of the hat functions of the facet vertices, in Exodus side order
function _vertex_hats(d::ParametricDomain{1}, ξ)
    s = (ξ[1] - d.lo) / (d.hi - d.lo)
    return [1. - s, s]
end

function _vertex_hats(d::ParametricDomain{2}, ξ)
    d.shape == TRIANGLE && return [1. - ξ[1] - ξ[2], ξ[1], ξ[2]]
    return [(1. + a * ξ[1]) * (1. + b * ξ[2]) / 4. for (a, b) in ((-1., -1.), (1., -1.), (1., 1.), (-1., 1.))]
end

# multiplier of every facet vertex, the hat functions at the quadrature points
# and the number of multipliers
_multiplier_layout(::GaussPointToSurface, side_b) = zeros(Int, 0, 0), zeros(0, 0), 0

function _multiplier_layout(::Mortar, side_b)
    if any(<=(0), side_b.quadrature_weights)
        throw(ArgumentError("Mortar contact needs a quadrature rule with positive weights, change q_degree"))
    end
    vertices = side_b.facets[1:_num_vertices(side_b.basis.domain), :]
    nodes = unique(vec(vertices))
    multipliers = reshape(indexin(vec(vertices), nodes), size(vertices))
    hats = [
        _vertex_hats(side_b.basis.domain, quadrature_point(side_b, q))[v]
        for v in axes(vertices, 1), q in 1:num_quadrature_points(side_b)
    ]
    return convert(Matrix{Int}, multipliers), hats, length(nodes)
end

###############################################################################
# Kernels
###############################################################################
# The kernels that sum over points keep the default workgroup size: they are
# cheap, and the order of the sum would vary between evaluations with more threads

# a_A and a_A g_A
@kernel function _mortar_integral_kernel!(integrals, areas, points, multipliers, hats)
    q, b = @index(Global, NTuple)
    p = points[q, b]
    if p.active
        for v in axes(multipliers, 1)
            A = multipliers[v, b]
            w = hats[v, q] * p.JxW
            Atomix.@atomic areas[A] += w
            Atomix.@atomic integrals[A] += w * p.gap
        end
    end
end

@kernel function _mortar_average_kernel!(averages, values, points, multipliers, hats, areas)
    q, b = @index(Global, NTuple)
    p = points[q, b]
    if p.active
        for v in axes(multipliers, 1)
            A = multipliers[v, b]
            Atomix.@atomic averages[A] += hats[v, q] * p.JxW / areas[A] * values[q, b]
        end
    end
end

@kernel function _mortar_distribution_kernel!(values, λ, points, multipliers, hats, areas)
    q, b = @index(Global, NTuple)
    p = points[q, b]
    value = zero(eltype(values))
    if p.active
        for v in axes(multipliers, 1)
            A = multipliers[v, b]
            value += hats[v, q] * p.JxW / areas[A] * λ[A]
        end
    end
    values[q, b] = value
end

# rows of the pointwise Jacobian, with L entries each, weighted by P
@kernel function _mortar_jacobian_coo_kernel!(Is, Js, Vs, Jq, Vq, points, multipliers, hats, areas, L)
    q, b = @index(Global, NTuple)
    NV = size(multipliers, 1)
    p = points[q, b]
    offset = ((b - 1) * size(points, 1) + q - 1) * L
    for v in 1:NV
        A = multipliers[v, b]
        w = p.active ? hats[v, q] * p.JxW / areas[A] : zero(eltype(Vs))
        for i in 1:L
            entry = (offset + i - 1) * NV + v
            Is[entry] = A
            Js[entry] = Jq[offset + i]
            Vs[entry] = w * Vq[offset + i]
        end
    end
end

###############################################################################
# Host side API
###############################################################################
gap_dims(cache::MortarPairCache) = size(cache.multiplier_areas)

# Pv
function _mortar_average!(averages, cache, values)
    fill!(averages, zero(eltype(averages)))
    _mortar_average_kernel!(KA.get_backend(values))(
        averages, values, cache.contact_points, cache.multipliers, cache.multiplier_hats, cache.multiplier_areas;
        ndrange = _ndrange(cache)
    )
    return averages
end

# Pᵀλ
function _mortar_distribution!(values, cache, λ)
    _mortar_distribution_kernel!(KA.get_backend(values))(
        values, λ, cache.contact_points, cache.multipliers, cache.multiplier_hats, cache.multiplier_areas;
        ndrange = _ndrange(cache), workgroupsize = _workgroupsize(cache)
    )
    return values
end

function signed_gaps!(g, cache::MortarPairCache, X, U, inactive_gap)
    _check_fields(cache, X, U)
    num_facets(cache.side_b) == 0 && return g
    points = _update_signed_gap_points!(cache, X, U)
    areas = cache.multiplier_areas
    fill!(g, zero(eltype(g)))
    fill!(areas, zero(eltype(areas)))
    _mortar_integral_kernel!(KA.get_backend(U))(
        g, areas, points, cache.multipliers, cache.multiplier_hats; ndrange = _ndrange(cache)
    )
    g .= ifelse.(areas .> 0, g ./ areas, inactive_gap)
    return g
end

function gap_jvp!(Jv, cache::MortarPairCache, X, U, V)
    num_facets(cache.side_b) == 0 && return Jv
    return _mortar_average!(Jv, cache, _point_gap_jvp!(cache.quadrature_scratch, cache, X, U, V))
end

function gap_vjp!(F, cache::MortarPairCache, X, U, w)
    num_facets(cache.side_b) == 0 && return F
    return _point_gap_vjp!(F, cache, X, U, _mortar_distribution!(cache.quadrature_scratch, cache, w))
end

function gap_hvp!(F, cache::MortarPairCache, X, U, w, V)
    num_facets(cache.side_b) == 0 && return F
    return _point_gap_hvp!(F, cache, X, U, _mortar_distribution!(cache.quadrature_scratch, cache, w), V)
end

function gap_jacobian_coo(cache::MortarPairCache, X, U)
    _, Jq, Vq = _point_gap_jacobian_coo(cache, X, U)
    n = length(Vq) * size(cache.multipliers, 1)
    Is, Js, Vs = similar(Jq, n), similar(Jq, n), similar(Vq, n)
    n == 0 && return Is, Js, Vs
    _mortar_jacobian_coo_kernel!(KA.get_backend(U))(
        Is, Js, Vs, Jq, Vq, cache.contact_points, cache.multipliers, cache.multiplier_hats,
        cache.multiplier_areas, length(Vq) ÷ prod(_ndrange(cache)); ndrange = _ndrange(cache), workgroupsize = _workgroupsize(cache)
    )
    return Is, Js, Vs
end

function gap_hessian_coo(cache::MortarPairCache, X, U, w)
    num_facets(cache.side_b) > 0 && _mortar_distribution!(cache.quadrature_scratch, cache, w)
    return _point_gap_hessian_coo(cache, X, U, cache.quadrature_scratch)
end

function set_normal_forces!(friction::FrictionCache, cache::MortarPairCache, λ)
    num_facets(cache.side_b) == 0 && return friction
    _mortar_distribution!(friction.normal_forces, cache, λ)
    return friction
end

###############################################################################
# Contact formulations on the averaged gaps
###############################################################################
contact_gaps(cache::MortarPairCache, X, U) =
    signed_gaps!(similar(cache.multiplier_areas), cache, X, U, Inf)

# (a_A e'(g_A), a_A e''(g_A))
function _mortar_energy_derivatives(form, cache, X, U)
    g, areas = contact_gaps(cache, X, U), cache.multiplier_areas
    de = map((a, g) -> a * first(energy_density_derivatives(form, g)), areas, g)
    d2e = map((a, g) -> a * last(energy_density_derivatives(form, g)), areas, g)
    return de, d2e
end

function contact_energy(form::AbstractContactFormulation, cache::MortarPairCache, X, U)
    _check_fields(cache, X, U)
    num_facets(cache.side_b) == 0 && return zero(eltype(U))
    g = contact_gaps(cache, X, U)
    return mapreduce((a, g) -> a * energy_density(form, g), +, cache.multiplier_areas, g)
end

function assemble_contact_vector!(R, form::AbstractContactFormulation, cache::MortarPairCache, X, U)
    _check_fields(cache, X, U)
    size(R) == size(U) || throw(DimensionMismatch("R and U have different sizes"))
    num_facets(cache.side_b) == 0 && return R
    de, _ = _mortar_energy_derivatives(form, cache, X, U)
    return gap_vjp!(R, cache, X, U, de)
end

function assemble_contact_matrix_action!(
    Hv, form::AbstractContactFormulation, cache::MortarPairCache, X, U, V
)
    _check_fields(cache, X, U)
    size(V) == size(U) || throw(DimensionMismatch("V and U have different sizes"))
    size(Hv) == size(U) || throw(DimensionMismatch("Hv and U have different sizes"))
    num_facets(cache.side_b) == 0 && return Hv
    de, d2e = _mortar_energy_derivatives(form, cache, X, U)
    gap_hvp!(Hv, cache, X, U, de, V)
    d2e .*= gap_jvp!(similar(de), cache, X, U, V)
    return gap_vjp!(Hv, cache, X, U, d2e)
end

# the product Jᵀ diag(a e'') J couples the points that share a multiplier, so
# it is formed on the host
function contact_stiffness_coo(form::AbstractContactFormulation, cache::MortarPairCache, X, U)
    _check_fields(cache, X, U)
    num_facets(cache.side_b) == 0 && return Int[], Int[], eltype(U)[]
    de, d2e = _mortar_energy_derivatives(form, cache, X, U)
    Is, Js, Vs = map(Array, gap_jacobian_coo(cache, X, U))
    J = sparse(Is, Js, Vs, length(de), length(U))
    I_m, J_m, V_m = findnz(J' * Diagonal(Array(d2e)) * J)
    I_g, J_g, V_g = map(Array, gap_hessian_coo(cache, X, U, de))
    return vcat(I_m, I_g), vcat(J_m, J_g), vcat(V_m, V_g)
end

function _normal_forces!(λ, form, cache::MortarPairCache, X, U)
    de, _ = _mortar_energy_derivatives(form, cache, X, U)
    de .*= -1
    return _mortar_distribution!(λ, cache, de)
end
