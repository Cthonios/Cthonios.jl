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

"""
$(TYPEDEF)
Everything needed to evaluate one contact pair: the two surfaces, the
candidate facets found by the last search and the search parameters.

`interactions[m, b]` is the `m`-th candidate facet of `side_a` for facet `b`
of `side_b` (`0` marks an empty slot) and `num_interactions[b]` is the number
of candidates the search found for facet `b`; when it exceeds
`max_neighbors` the extra candidates were dropped. `smoothing_facets` and
`rim_edges` are only used with `gap_smoothing`: the primary facets blended at
every secondary quadrature point (the second closest one in 2D) and, in 3D, a
bit mask per primary facet of its edges on the boundary of the surface. `contact_points` holds the
projection of every secondary quadrature point, refilled by every
evaluation (so a cache must not be evaluated concurrently).

Both sides have the same surface type `S`, which does not depend on the
element types of the surfaces beyond their padded capacity. Caches of
different element types and quadrature rules therefore share one concrete
type, can be stored in a concretely typed `Vector` (see
[`create_contact_pair_caches`](@ref)) and use the same compiled kernels.
$(TYPEDFIELDS)
"""
struct ContactPairCache{
    S  <: ContactSurface,
    IM <: AbstractMatrix{<:Integer},
    IV <: AbstractVector{<:Integer},
    BV <: AbstractVector{<:BBox},
    PM <: AbstractMatrix{<:ContactPoint}
}
    side_a::S
    side_b::S
    interactions::IM
    num_interactions::IV
    boxes_a::BV
    boxes_b::BV
    contact_points::PM
    smoothing_facets::IM
    rim_edges::IV
    search_tolerance::Float64
    projection_tolerance::Float64
    gap_smoothing::Float64
end

"""
$(TYPEDSIGNATURES)
Set up the cache of a contact pair between two surfaces. Surfaces of
different capacities are padded to the larger one.

Keywords
- `max_neighbors`: candidate primary facets stored per secondary facet.
- `search_tolerance`: relative growth of facet bounding boxes in the search;
  penetrations deeper than about this fraction of a facet size are missed.
  With `Inf` the `max_neighbors` nearest facets are stored, as in OptimiSM.
- `projection_tolerance`: quadrature points whose closest point lies outside
  the primary surface by more than this fraction of a facet size are not in
  contact (e.g. points beyond the edge of the primary surface). With `Inf`
  every point is paired with its closest facet, even one that it does not
  face, as in OptimiSM.
- `gap_smoothing`: length over which the gap constraint (see
  [`signed_gaps!`](@ref)) is smoothed across corners between primary facets,
  or 0 for no smoothing. In 2D this is the smoothing of OptimiSM, for straight
  edges only. In 3D the gaps of adjacent facets are blended within this
  distance of their edges, which should be well below half a facet size.
"""
function ContactPairCache(
    side_a::ContactSurface, side_b::ContactSurface;
    max_neighbors::Int = spatial_dimension(side_a) == 2 ? 8 : 32,
    search_tolerance::Real = 0.5,
    projection_tolerance::Real = 0.25,
    gap_smoothing::Real = 0.
)
    if gap_smoothing > 0 && spatial_dimension(side_a) == 2 && num_nodes_per_facet(side_a) != 2
        throw(ArgumentError("gap_smoothing in 2D is only implemented for a primary surface of two node edges"))
    end
    side_a, side_b = pad_surfaces([side_a, side_b])
    interactions = zeros(Int, max_neighbors, num_facets(side_b))
    num_interactions = zeros(Int, num_facets(side_b))
    boxes_a = Vector{BBox{Float64}}(undef, num_facets(side_a))
    boxes_b = Vector{BBox{Float64}}(undef, num_facets(side_b))
    P = contact_point_type(side_a.basis, Float64)
    contact_points = Matrix{P}(undef, num_quadrature_points(side_b), num_facets(side_b))
    patches = gap_smoothing > 0 && spatial_dimension(side_a) == 3
    num_smoothing = patches ? _max_node_valence(side_a) : 1
    smoothing_facets = zeros(Int, num_smoothing * size(contact_points, 1), num_facets(side_b))
    rim_edges = patches ? _rim_edges(side_a) : zeros(Int, num_facets(side_a))
    return ContactPairCache(
        side_a, side_b, interactions, num_interactions,
        boxes_a, boxes_b, contact_points, smoothing_facets, rim_edges,
        Float64(search_tolerance), Float64(projection_tolerance), Float64(gap_smoothing)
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
    println(io, "  Gap smoothing        = $(cache.gap_smoothing)")
end

"""
$(TYPEDSIGNATURES)
Contact pair caches for every pair in `contact_pairs`, in the same order, as
a `Vector` with a concrete element type: every surface is padded to the
largest capacity among all pairs. Keywords go to [`ContactPairCache`](@ref).
"""
function create_contact_pair_caches(
    mesh, contact_pairs::AbstractVector{ContactPair};
    interp_type = Lagrange,
    p_degree = nothing,
    q_degree = nothing,
    kwargs...
)
    isempty(contact_pairs) && throw(ArgumentError("No contact pairs given"))
    surfs = mapreduce(vcat, contact_pairs) do pair
        [
            ContactSurface(mesh, pair.side_a; interp_type = interp_type, p_degree = p_degree, q_degree = q_degree)
            ContactSurface(mesh, pair.side_b; interp_type = interp_type, p_degree = p_degree, q_degree = q_degree)
        ]
    end
    surfs = pad_surfaces(surfs)
    caches = [ContactPairCache(surfs[2i - 1], surfs[2i]; kwargs...) for i in eachindex(contact_pairs)]
    return caches
end
