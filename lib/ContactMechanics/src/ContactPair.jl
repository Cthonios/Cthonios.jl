"""
$(TYPEDEF)
Names of the two sidesets in a contact interaction.

`side_a` is the primary surface: points are projected onto it and its normal
defines the gap. `side_b` is the secondary surface: the contact energy is
integrated over it. Swap them, or add both orderings, for a symmetric
(two-pass) treatment.
$(TYPEDFIELDS)
"""
struct ContactPair
    side_a::String
    side_b::String
end

ContactPair(side_a::Symbol, side_b::Symbol) = ContactPair(String(side_a), String(side_b))

"""
$(TYPEDEF)
Everything needed to evaluate one contact pair: the two surfaces, the
candidate facets found by the last search and the search parameters.

`interactions[m, b]` is the `m`-th candidate facet of `side_a` for facet `b`
of `side_b` (`0` marks an empty slot) and `num_interactions[b]` is the number
of candidates the search found for facet `b`; when it exceeds
`max_neighbors` the extra candidates were dropped.
$(TYPEDFIELDS)
"""
struct ContactPairCache{
    SA <: ContactSurface,
    SB <: ContactSurface,
    IM <: AbstractMatrix{<:Integer},
    IV <: AbstractVector{<:Integer},
    BV <: AbstractVector{<:BBox}
}
    "primary surface"
    side_a::SA
    "secondary surface"
    side_b::SB
    "candidate primary facets for each secondary facet, `max_neighbors x num_facets(side_b)`"
    interactions::IM
    "number of candidates found for each secondary facet"
    num_interactions::IV
    "bounding boxes of the primary facets"
    boxes_a::BV
    "bounding boxes of the secondary facets"
    boxes_b::BV
    "bounding boxes are grown by this fraction of their largest extent before the search"
    search_tolerance::Float64
    "a projection is accepted only if its tangential offset is below this fraction of the primary facet size"
    projection_tolerance::Float64
end

"""
$(TYPEDSIGNATURES)
Set up the cache of a contact pair between two surfaces.

Keywords
- `max_neighbors`: candidate primary facets stored per secondary facet.
- `search_tolerance`: relative growth of facet bounding boxes in the search;
  penetrations deeper than about this fraction of a facet size are missed.
- `projection_tolerance`: quadrature points whose closest point lies outside
  the primary surface by more than this fraction of a facet size are not in
  contact (e.g. points beyond the edge of the primary surface).
"""
function ContactPairCache(
    side_a::ContactSurface, side_b::ContactSurface;
    max_neighbors::Int = spatial_dimension(side_a) == 2 ? 8 : 32,
    search_tolerance::Real = 0.5,
    projection_tolerance::Real = 0.25
)
    if spatial_dimension(side_a) != spatial_dimension(side_b)
        throw(ArgumentError("Contact surfaces must have the same spatial dimension"))
    end
    interactions = zeros(Int, max_neighbors, num_facets(side_b))
    num_interactions = zeros(Int, num_facets(side_b))
    boxes_a = Vector{BBox{Float64}}(undef, num_facets(side_a))
    boxes_b = Vector{BBox{Float64}}(undef, num_facets(side_b))
    return ContactPairCache(
        side_a, side_b, interactions, num_interactions,
        boxes_a, boxes_b,
        Float64(search_tolerance), Float64(projection_tolerance)
    )
end

"""
$(TYPEDSIGNATURES)
Set up the cache of `pair` from the sidesets of `mesh`. Keywords not used by
[`ContactSurface`](@ref) (`interp_type`, `p_degree`, `q_degree`) are passed to
the surface-based constructor.
"""
function ContactPairCache(
    mesh, pair::ContactPair;
    interp_type = Lagrange,
    p_degree = nothing,
    q_degree = nothing,
    kwargs...
)
    side_a = ContactSurface(mesh, pair.side_a; interp_type = interp_type, p_degree = p_degree, q_degree = q_degree)
    side_b = ContactSurface(mesh, pair.side_b; interp_type = interp_type, p_degree = p_degree, q_degree = q_degree)
    return ContactPairCache(side_a, side_b; kwargs...)
end

Adapt.@adapt_structure ContactPairCache

max_neighbors(cache::ContactPairCache) = size(cache.interactions, 1)
spatial_dimension(cache::ContactPairCache) = spatial_dimension(cache.side_a)

function Base.show(io::IO, cache::ContactPairCache)
    println(io, "ContactPairCache:")
    println(io, "  Primary (side a):")
    show(io, cache.side_a; tab = "    ")
    println(io, "  Secondary (side b):")
    show(io, cache.side_b; tab = "    ")
    println(io, "  Max neighbors        = $(max_neighbors(cache))")
    println(io, "  Search tolerance     = $(cache.search_tolerance)")
    println(io, "  Projection tolerance = $(cache.projection_tolerance)")
end

"""
$(TYPEDSIGNATURES)
Contact pair caches for every pair in `contact_pairs`, as a `NamedTuple`
keyed by `contact_pair_<side_a>_<side_b>`. Keywords go to
[`ContactPairCache`](@ref).
"""
function create_contact_pair_caches(mesh, contact_pairs; kwargs...)
    syms = map(x -> Symbol("contact_pair_$(x.side_a)_$(x.side_b)"), contact_pairs)
    caches = map(x -> ContactPairCache(mesh, x; kwargs...), contact_pairs)
    return NamedTuple{tuple(syms...)}(tuple(caches...))
end
