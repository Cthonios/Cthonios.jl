###############################################################################
# Parametric domains of surface elements
#
# A contact facet is a (D - 1)-dimensional element embedded in D dimensions.
# Its reference domain is one of
#   * an interval            (edges of 2D elements, [-1, 1] or shifted [0, 1])
#   * the square [-1, 1]^2   (faces of hexahedra)
#   * the unit triangle      (faces of tetrahedra)
# Each domain is described by linear inequality constraints a_i ⋅ ξ ≤ b_i,
# which is all the closest point projection needs to handle facet boundaries.
#
# The shape is a runtime tag rather than a type so that surfaces of different
# element types share one concrete type (and one set of compiled kernels).
###############################################################################

@enum DomainShape::UInt8 begin
    INTERVAL
    SQUARE
    TRIANGLE
end

"""
$(TYPEDEF)
Reference domain of a surface element of parametric dimension `PD`: an
interval `[lo, hi]` (`PD = 1`), the square `[-1, 1]^2` or the unit triangle
`ξ ≥ 0, η ≥ 0, ξ + η ≤ 1` (`PD = 2`).
$(TYPEDFIELDS)
"""
struct ParametricDomain{PD}
    shape::DomainShape
    lo::Float64
    hi::Float64
end

IntervalDomain(lo, hi) = ParametricDomain{1}(INTERVAL, Float64(lo), Float64(hi))
SquareDomain() = ParametricDomain{2}(SQUARE, -1., 1.)
TriangleDomain() = ParametricDomain{2}(TRIANGLE, 0., 1.)

shape(d::ParametricDomain) = d.shape

@inline centroid(d::ParametricDomain{1}) = SVector{1, Float64}(0.5 * (d.lo + d.hi))
@inline function centroid(d::ParametricDomain{2})
    c = ifelse(d.shape == TRIANGLE, 1. / 3., 0.)
    return SVector{2, Float64}(c, c)
end

# constraints a ⋅ ξ ≤ b of a 2D domain as a tuple of (a, b); the triangle is
# padded with a constraint that can never be active
@inline function _constraints(d::ParametricDomain{2})
    if d.shape == TRIANGLE
        return (
            (SVector{2, Float64}(-1., 0.), 0.),
            (SVector{2, Float64}(0., -1.), 0.),
            (SVector{2, Float64}(1., 1.), 1.),
            (SVector{2, Float64}(0., 0.), Inf)
        )
    else
        return (
            (SVector{2, Float64}(-1., 0.), 1.),
            (SVector{2, Float64}(1., 0.), 1.),
            (SVector{2, Float64}(0., -1.), 1.),
            (SVector{2, Float64}(0., 1.), 1.)
        )
    end
end

# Euclidean projection of ξ onto the domain (in reference coordinates)
@inline function project_to_domain(d::ParametricDomain{1}, ξ::SVector{1, T}) where T
    return SVector{1, T}(clamp(ξ[1], d.lo, d.hi))
end

@inline function _project_to_segment(p, a, b)
    v = b - a
    t = clamp(dot(p - a, v) / dot(v, v), zero(eltype(p)), one(eltype(p)))
    return a + t * v
end

@inline function _project_to_triangle(ξ::SVector{2, T}) where T
    if ξ[1] >= zero(T) && ξ[2] >= zero(T) && ξ[1] + ξ[2] <= one(T)
        return ξ
    end
    v1 = SVector{2, T}(zero(T), zero(T))
    v2 = SVector{2, T}(one(T), zero(T))
    v3 = SVector{2, T}(zero(T), one(T))
    p1 = _project_to_segment(ξ, v1, v2)
    p2 = _project_to_segment(ξ, v2, v3)
    p3 = _project_to_segment(ξ, v3, v1)
    d1 = dot(ξ - p1, ξ - p1)
    d2 = dot(ξ - p2, ξ - p2)
    d3 = dot(ξ - p3, ξ - p3)
    p = ifelse(d2 < d1, p2, p1)
    dmin = min(d1, d2)
    return ifelse(d3 < dmin, p3, p)
end

@inline function project_to_domain(d::ParametricDomain{2}, ξ::SVector{2, T}) where T
    if d.shape == TRIANGLE
        return _project_to_triangle(ξ)
    else
        return SVector{2, T}(clamp(ξ[1], -one(T), one(T)), clamp(ξ[2], -one(T), one(T)))
    end
end

# Orthonormal basis (padded with zero columns to a fixed PD x PD size) of the
# subspace of reference directions that are free at ξ given the gradient r of
# the objective being minimized. A constraint is active when ξ sits on it and
# the descent direction -r points out of the domain through it.
@inline function free_subspace(d::ParametricDomain{1}, ξ::SVector{1, T}, r::SVector{1}) where T
    tol = 1.e-10
    at_lo = ξ[1] <= d.lo + tol && r[1] > 0
    at_hi = ξ[1] >= d.hi - tol && r[1] < 0
    free = !(at_lo || at_hi)
    return SMatrix{1, 1, Float64, 1}(ifelse(free, 1., 0.))
end

@inline function free_subspace(d::ParametricDomain{2}, ξ::SVector{2}, r::SVector{2})
    tol = 1.e-10
    n_active = 0
    a_active = SVector{2, Float64}(0., 0.)
    for (a, b) in _constraints(d)
        on_boundary = dot(a, ξ) >= b - tol
        pushes_out = dot(a, r) < 0
        if on_boundary && pushes_out
            n_active += 1
            a_active = a
        end
    end
    if n_active == 0
        return SMatrix{2, 2, Float64, 4}(1., 0., 0., 1.)
    elseif n_active == 1
        t = SVector{2, Float64}(-a_active[2], a_active[1])
        t = t / norm(t)
        return SMatrix{2, 2, Float64, 4}(t[1], t[2], 0., 0.)
    else
        return zero(SMatrix{2, 2, Float64, 4})
    end
end

###############################################################################
# Static polynomial surface bases
###############################################################################
"""
$(TYPEDEF)
Shape functions of a surface element stored as a static monomial expansion

``N_i(\\xi) = \\sum_k C_{ik} \\prod_d \\xi_d^{e_{dk}}``

The coefficients ``C`` are fitted once from the shape functions of a
`ReferenceFiniteElements` element, so any element type that package provides
is supported. The result is `isbits`, can be evaluated at arbitrary points
(as closest point projection needs) and can be
used inside GPU kernels.

`PD` is the parametric dimension of the facet, `NN` and `NM` are the node
and monomial capacities. A basis can be padded (see [`pad_basis`](@ref)) to a
larger capacity with zero shape functions for the extra nodes and zero
coefficients for the extra monomials, so that surfaces of different element
types share one concrete type; `num_nodes` is the number of actual nodes.
"""
struct SurfaceBasis{PD, NN, NM, PDNM, NNNM}
    exponents::SMatrix{PD, NM, Int, PDNM}
    coeffs::SMatrix{NN, NM, Float64, NNNM}
    num_nodes::Int
    domain::ParametricDomain{PD}
end

parametric_dimension(::SurfaceBasis{PD}) where PD = PD
num_surface_nodes(b::SurfaceBasis) = b.num_nodes
node_capacity(::SurfaceBasis{PD, NN}) where {PD, NN} = NN
monomial_capacity(::SurfaceBasis{PD, NN, NM}) where {PD, NN, NM} = NM
spatial_dimension(::SurfaceBasis{PD}) where PD = PD + 1
domain(b::SurfaceBasis) = b.domain

function Base.show(io::IO, b::SurfaceBasis{PD, NN, NM}) where {PD, NN, NM}
    print(io, "SurfaceBasis{PD = $PD, NN = $NN, NM = $NM}($(b.num_nodes) nodes, $(shape(b.domain)))")
end

"""
$(TYPEDSIGNATURES)
Copy of `b` with node capacity `NN` and monomial capacity `NM`.
"""
function pad_basis(b::SurfaceBasis{PD, NN0, NM0}, ::Val{NN}, ::Val{NM}) where {PD, NN0, NM0, NN, NM}
    if NN < b.num_nodes || NM < NM0
        throw(ArgumentError("Cannot pad $b to node capacity $NN and monomial capacity $NM"))
    end
    E = zeros(Int, PD, NM)
    E[:, 1:NM0] .= b.exponents
    C = zeros(NN, NM)
    C[1:b.num_nodes, 1:NM0] .= b.coeffs[1:b.num_nodes, :]
    return SurfaceBasis{PD, NN, NM, PD * NM, NN * NM}(
        SMatrix{PD, NM, Int, PD * NM}(E), SMatrix{NN, NM, Float64, NN * NM}(C),
        b.num_nodes, b.domain
    )
end

function _domain(el::ReferenceFiniteElements.AbstractEdge)
    V = ReferenceFiniteElements.vertex_coordinates(el)
    return IntervalDomain(V[1, 1], V[1, 2])
end
_domain(::ReferenceFiniteElements.AbstractQuad) = SquareDomain()
_domain(::ReferenceFiniteElements.AbstractTri) = TriangleDomain()
_domain(el) = throw(ArgumentError("Unsupported contact surface element $el"))

# complete monomial set of degree k for the given domain
function _monomial_exponents(d::ParametricDomain, k)
    if d.shape == INTERVAL
        return reshape(collect(0:k), 1, k + 1)
    elseif d.shape == SQUARE
        return hcat([[i, j] for j in 0:k for i in 0:k]...)
    else
        return hcat([[i, j] for j in 0:k for i in 0:k - j]...)
    end
end

# deterministic, well spread sample points inside the domain
function _sample_points(d::ParametricDomain{1}, n)
    return [SVector{1, Float64}(d.lo + (d.hi - d.lo) * (i - 0.5) / n) for i in 1:n]
end

function _sample_points(d::ParametricDomain{2}, n)
    if d.shape == SQUARE
        m = ceil(Int, sqrt(n))
        return [SVector{2, Float64}(-1. + 2. * (i - 0.5) / m, -1. + 2. * (j - 0.5) / m) for i in 1:m for j in 1:m]
    end
    m = ceil(Int, sqrt(2 * n)) + 1
    pts = SVector{2, Float64}[]
    for i in 1:m, j in 1:m
        ξ = (i - 0.5) / m
        η = (j - 0.5) / m
        if ξ + η < 1.
            push!(pts, SVector{2, Float64}(ξ, η))
        end
    end
    return pts
end

_rfe_point(::ParametricDomain{1}, ξ) = ξ[1]
_rfe_point(::ParametricDomain{2}, ξ) = Vector(ξ)

_eval_monomial(e, ξ) = prod(ξ[d]^e[d] for d in eachindex(ξ))

"""
$(TYPEDSIGNATURES)
Reference coordinates of the nodes of the facet element `el` in Exodus side
order (vertices, then edge nodes, then face nodes), or `nothing` when the
layout is not known.
"""
function exodus_node_coordinates(el::Edge{Lagrange})
    return [SVector{1, Float64}(x) for x in eachcol(ReferenceFiniteElements.dof_coordinates(el))]
end

function exodus_node_coordinates(el::ReferenceFiniteElements.AbstractFace)
    V = [SVector{2, Float64}(v[1], v[2]) for v in eachcol(ReferenceFiniteElements.vertex_coordinates(el))]
    mids = [(V[a] + V[b]) / 2 for (a, b) in eachcol(ReferenceFiniteElements.edge_vertices(el))]
    nn = ReferenceFiniteElements.num_cell_dofs(el)
    nn == length(V) && return V
    nn == length(V) + length(mids) && return vcat(V, mids)
    nn == length(V) + length(mids) + 1 && return vcat(V, mids, [sum(V) / length(V)])
    return nothing
end

exodus_node_coordinates(_) = nothing

"""
$(TYPEDSIGNATURES)
Static [`SurfaceBasis`](@ref) for `el`, a surface element from
`ReferenceFiniteElements` (e.g. `Edge{Lagrange, 2}()`, `Quad{Lagrange, 1}()`
or `boundary_element(Hex{Lagrange, 1}(), 1)`).

The polynomial space is taken from the element's shape functions. When the
Exodus node layout of the facet is known (see [`exodus_node_coordinates`](@ref))
the basis is then made nodal at those points, so it interpolates mesh facets
in Exodus side order whatever ordering or basis (e.g. Bernstein) the element
uses internally.
"""
function SurfaceBasis(el::ReferenceFiniteElements.AbstractElementType)
    dom = _domain(el)
    PD = ReferenceFiniteElements.dimension(el)
    NN = ReferenceFiniteElements.num_cell_dofs(el)
    p = max(polynomial_degree(el), 1)

    # try complete monomial spaces of increasing degree until the element's
    # shape functions are reproduced exactly (enriched elements need p + 1)
    for k in p:p + 2
        exps = _monomial_exponents(dom, k)
        NM = size(exps, 2)
        pts = _sample_points(dom, 4 * max(NM, NN))
        M = [_eval_monomial(view(exps, :, m), ξ) for m in 1:NM, ξ in pts]
        N = hcat([ReferenceFiniteElements.shape_function_value(el, _rfe_point(dom, ξ)) for ξ in pts]...)
        C = N / M
        if norm(C * M - N, Inf) < 1.e-10
            # change to the nodal basis at the Exodus node locations:
            # with A[i, j] = N_i(ξ_j) the nodal basis is A^{-1} N
            nodes = exodus_node_coordinates(el)
            if nodes !== nothing
                A = C * [_eval_monomial(view(exps, :, m), ξ) for m in 1:NM, ξ in nodes]
                if cond(A) > 1.e8
                    throw(ArgumentError(
                        "The shape functions of $el are not unisolvent on the Exodus nodes of the facet"
                    ))
                end
                C = A \ C
            end
            C = map(x -> abs(x) < 1.e-13 ? 0. : x, C)
            return SurfaceBasis{PD, NN, NM, PD * NM, NN * NM}(
                SMatrix{PD, NM, Int, PD * NM}(exps),
                SMatrix{NN, NM, Float64, NN * NM}(C),
                NN, dom
            )
        end
    end
    throw(ArgumentError(
        "Could not represent the shape functions of $el with a complete " *
        "polynomial space; this surface element is not supported for contact."
    ))
end

@inline _ipow(x, e::Int) = e <= 0 ? one(x) : x^e

# monomial values, first and second derivatives at ξ
@inline function _monomials(b::SurfaceBasis{1, NN, NM}, ξ::SVector{1, T}) where {NN, NM, T}
    m = SVector{NM, T}(ntuple(k -> _ipow(ξ[1], b.exponents[1, k]), Val(NM)))
    dm = SMatrix{NM, 1, T, NM}(ntuple(k -> begin
        e = b.exponents[1, k]
        e * _ipow(ξ[1], e - 1)
    end, Val(NM)))
    ddm = SMatrix{NM, 1, T, NM}(ntuple(k -> begin
        e = b.exponents[1, k]
        e * (e - 1) * _ipow(ξ[1], e - 2)
    end, Val(NM)))
    return m, dm, ddm
end

@inline function _monomials(b::SurfaceBasis{2, NN, NM}, ξ::SVector{2, T}) where {NN, NM, T}
    E = b.exponents
    m = SVector{NM, T}(ntuple(k -> _ipow(ξ[1], E[1, k]) * _ipow(ξ[2], E[2, k]), Val(NM)))
    dm = SMatrix{NM, 2, T, 2 * NM}(ntuple(i -> begin
        k = (i - 1) % NM + 1
        d = (i - 1) ÷ NM + 1
        e1, e2 = E[1, k], E[2, k]
        if d == 1
            e1 * _ipow(ξ[1], e1 - 1) * _ipow(ξ[2], e2)
        else
            e2 * _ipow(ξ[1], e1) * _ipow(ξ[2], e2 - 1)
        end
    end, Val(2 * NM)))
    # columns are (11, 21, 12, 22) second derivatives
    ddm = SMatrix{NM, 4, T, 4 * NM}(ntuple(i -> begin
        k = (i - 1) % NM + 1
        c = (i - 1) ÷ NM + 1
        e1, e2 = E[1, k], E[2, k]
        if c == 1
            e1 * (e1 - 1) * _ipow(ξ[1], e1 - 2) * _ipow(ξ[2], e2)
        elseif c == 4
            e2 * (e2 - 1) * _ipow(ξ[1], e1) * _ipow(ξ[2], e2 - 2)
        else
            e1 * e2 * _ipow(ξ[1], e1 - 1) * _ipow(ξ[2], e2 - 1)
        end
    end, Val(4 * NM)))
    return m, dm, ddm
end

"""
$(TYPEDSIGNATURES)
Shape function values at `ξ`.
"""
@inline function shape_function_values(b::SurfaceBasis, ξ::SVector)
    m, _, _ = _monomials(b, ξ)
    return b.coeffs * m
end

"""
$(TYPEDSIGNATURES)
Shape function gradients (`NN x PD`) at `ξ`.
"""
@inline function shape_function_gradients(b::SurfaceBasis, ξ::SVector)
    _, dm, _ = _monomials(b, ξ)
    return b.coeffs * dm
end

"""
$(TYPEDSIGNATURES)
Interpolated position `x(ξ)`, tangents `J = ∂x/∂ξ` (`ND x PD`) and second
derivatives `K` (`ND x PD^2`, column `(j - 1) * PD + i` is `∂²x/∂ξ_i∂ξ_j`)
for a facet with nodal coordinates `X` (`ND x NN`).
"""
@inline function surface_geometry(b::SurfaceBasis, X::SMatrix, ξ::SVector)
    m, dm, ddm = _monomials(b, ξ)
    XC = X * b.coeffs
    return XC * m, XC * dm, XC * ddm
end

@inline function surface_position_and_tangents(b::SurfaceBasis, X::SMatrix, ξ::SVector)
    m, dm, _ = _monomials(b, ξ)
    XC = X * b.coeffs
    return XC * m, XC * dm
end

"""
$(TYPEDSIGNATURES)
Unit normal and surface measure (length in 2D, area in 3D, per unit reference
measure) from the tangents. With Exodus side ordering the normal points out
of the body.
"""
@inline function normal_and_measure(J::SMatrix{2, 1, T, 2}) where T
    n = SVector{2, T}(J[2, 1], -J[1, 1])
    l = norm(n)
    return n / l, l
end

@inline function normal_and_measure(J::SMatrix{3, 2, T, 6}) where T
    t1 = SVector{3, T}(J[1, 1], J[2, 1], J[3, 1])
    t2 = SVector{3, T}(J[1, 2], J[2, 2], J[3, 2])
    n = cross(t1, t2)
    a = norm(n)
    return n / a, a
end

###############################################################################
# Quadrature on surfaces
###############################################################################
"""
$(TYPEDSIGNATURES)
Gauss-Legendre rule of degree `q_degree` on the surface element `el` as a
`PD x NQ` matrix of points and a vector of weights. Plain arrays keep the
number of points out of the type of a [`ContactSurface`](@ref).
"""
function surface_quadrature(el::ReferenceFiniteElements.AbstractElementType, q_degree::Int)
    ξs, ws = ReferenceFiniteElements.cell_quadrature_points_and_weights(el, GaussLegendre(q_degree))
    return Matrix{Float64}(ξs), Vector{Float64}(ws)
end

@inline function _quadrature_point(points, q, ::Val{PD}) where PD
    return SVector{PD, eltype(points)}(ntuple(i -> points[i, q], Val(PD)))
end
