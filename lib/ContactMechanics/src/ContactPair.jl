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

@enum ProjectionKind::UInt8 begin
    NO_PROJECTION
    CLOSEST_POINT
    SIGNED_GAP
end

"""
$(TYPEDEF)
What the `contact_points` of a [`ContactPairCache`](@ref) hold and the
configuration they were computed in, so that evaluations in the same
configuration (e.g. Hessian vector products within a linear solve) reuse them.
$(TYPEDFIELDS)
"""
mutable struct ProjectionState{V <: AbstractVector{<:Number}}
    const X::V
    const U::V
    kind::ProjectionKind
end

ProjectionState(X, U) = ProjectionState(X, U, NO_PROJECTION)

_invalidate!(state::ProjectionState) = (state.kind = NO_PROJECTION; nothing)

function _is_current(state::ProjectionState, kind, X, U)
    return state.kind == kind && length(state.U) == length(U) && state.U == U.data && state.X == X.data
end

function _set_current!(state::ProjectionState, kind, X, U)
    for (old, new) in ((state.X, X.data), (state.U, U.data))
        length(old) == length(new) || resize!(old, length(new))
        copyto!(old, new)
    end
    state.kind = kind
    return nothing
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
evaluation in a new configuration, which `projection_state` keeps track of (so
a cache must not be evaluated concurrently). The fields
between `gap_smoothing` and `projection_state` are only used by [`Mortar`](@ref): the multiplier of every facet vertex,
the hat functions of the vertices at the quadrature points, the area that
belongs to every multiplier and a scratch array.

Both sides have the same surface type `S`, which does not depend on the
element types of the surfaces beyond their padded capacity. Caches of
different element types and quadrature rules therefore share one concrete
type, can be stored in a concretely typed `Vector` (see
[`create_contact_pair_caches`](@ref)) and use the same compiled kernels.
$(TYPEDFIELDS)
"""
struct ContactPairCache{
    D  <: AbstractContactDiscretization,
    S  <: ContactSurface,
    IM <: AbstractMatrix{<:Integer},
    IV <: AbstractVector{<:Integer},
    BV <: AbstractVector{<:BBox},
    PM <: AbstractMatrix{<:ContactPoint},
    RM <: AbstractMatrix{<:Number},
    RV <: AbstractVector{<:Number},
    PS <: ProjectionState
}
    discretization::D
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
    multipliers::IM
    multiplier_hats::RM
    multiplier_areas::RV
    quadrature_scratch::RM
    projection_state::PS
end

const GaussPointPairCache = ContactPairCache{GaussPointToSurface}
const MortarPairCache = ContactPairCache{Mortar}

"""
$(TYPEDSIGNATURES)
Set up the cache of a contact pair between two surfaces. Surfaces of
different capacities are padded to the larger one.

Keywords
- `discretization`: [`GaussPointToSurface`](@ref)`()` or [`Mortar`](@ref)`()`,
  which also sets the default of `q_degree`.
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
  or 0 for no smoothing. Penalty and barrier contact with
  `GaussPointToSurface` do not use it. In 2D this is the smoothing of OptimiSM, for straight
  edges only. In 3D the gaps of adjacent facets are blended within this
  distance of their edges, which should be well below half a facet size.
  Set up from a mesh, [`Mortar`](@ref) defaults to a fifth of the shortest edge
  of the primary facets where smoothing is available.
  Smoothing keeps the contact force but shifts it between nodes near the edges,
  so a uniform pressure is only reproduced exactly without it.
"""
function ContactPairCache(
    side_a::ContactSurface, side_b::ContactSurface;
    discretization::AbstractContactDiscretization = GaussPointToSurface(),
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
    multipliers, hats, num_multipliers = _multiplier_layout(discretization, side_b)
    scratch_size = discretization isa Mortar ? size(contact_points) : (0, 0)
    return ContactPairCache(
        discretization, side_a, side_b, interactions, num_interactions,
        boxes_a, boxes_b, contact_points, smoothing_facets, rim_edges,
        Float64(search_tolerance), Float64(projection_tolerance), Float64(gap_smoothing),
        multipliers, hats, zeros(num_multipliers), zeros(scratch_size),
        ProjectionState(Float64[], Float64[])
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
    discretization = GaussPointToSurface(),
    gap_smoothing = nothing,
    kwargs...
)
    settings = (; interp_type = interp_type, p_degree = p_degree, q_degree = q_degree, discretization = discretization)
    side_a = ContactSurface(mesh, pair.side_a; settings...)
    side_b = ContactSurface(mesh, pair.side_b; settings...)
    gap_smoothing = something(gap_smoothing, default_gap_smoothing(discretization, side_a, mesh.nodal_coords))
    return ContactPairCache(side_a, side_b; discretization = discretization, gap_smoothing = gap_smoothing, kwargs...)
end

max_neighbors(cache::ContactPairCache) = size(cache.interactions, 1)
spatial_dimension(cache::ContactPairCache) = spatial_dimension(cache.side_a)

function Base.show(io::IO, cache::ContactPairCache)
    println(io, "ContactPairCache:")
    println(io, "  Discretization       = $(nameof(typeof(cache.discretization)))")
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
    discretization = GaussPointToSurface(),
    gap_smoothing = nothing,
    kwargs...
)
    isempty(contact_pairs) && throw(ArgumentError("No contact pairs given"))
    settings = (; interp_type = interp_type, p_degree = p_degree, q_degree = q_degree, discretization = discretization)
    surfs = mapreduce(vcat, contact_pairs) do pair
        [ContactSurface(mesh, pair.side_a; settings...), ContactSurface(mesh, pair.side_b; settings...)]
    end
    surfs = pad_surfaces(surfs)
    caches = map(eachindex(contact_pairs)) do i
        side_a, side_b = surfs[2i - 1], surfs[2i]
        τ = something(gap_smoothing, default_gap_smoothing(discretization, side_a, mesh.nodal_coords))
        ContactPairCache(side_a, side_b; discretization = discretization, gap_smoothing = τ, kwargs...)
    end
    return caches
end
