# Broad phase contact search with ImplicitBVH.jl
#
# 1. a bounding box of every facet in the current configuration is computed
#    in a kernel and grown by `search_tolerance` times its largest extent
#    (2D boxes get a zero z extent),
# 2. a BVH is built over each surface and the two trees are traversed against
#    each other; on GPU arrays ImplicitBVH runs this on the device,
# 3. the overlapping (primary, secondary) pairs are binned per secondary facet
#    into `interactions` with atomic counters. Pairs of facets that share a
#    node are skipped: in self contact these are a facet and its neighbors,
#    which touch by construction and would otherwise fill the candidate slots.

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

@kernel function _facet_bounding_boxes_kernel!(
    boxes, facets, X, U, tol, ::Val{ND}, ::Val{NN}
) where {ND, NN}
    f = @index(Global)
    T = eltype(X)
    # plain scalar loops: this kernel has to compile for GPUs
    lo1, lo2, lo3 = typemax(T), typemax(T), zero(T)
    up1, up2, up3 = typemin(T), typemin(T), zero(T)
    if ND == 3
        lo3, up3 = typemax(T), typemin(T)
    end
    for i in 1:NN
        k = (facets[i, f] - 1) * ND
        x1 = X[k + 1] + U[k + 1]
        x2 = X[k + 2] + U[k + 2]
        lo1, up1 = min(lo1, x1), max(up1, x1)
        lo2, up2 = min(lo2, x2), max(up2, x2)
        if ND == 3
            x3 = X[k + 3] + U[k + 3]
            lo3, up3 = min(lo3, x3), max(up3, x3)
        end
    end
    δ = tol * max(up1 - lo1, up2 - lo2, up3 - lo3)
    lo3 = ifelse(ND == 3, lo3 - δ, zero(T))
    up3 = ifelse(ND == 3, up3 + δ, zero(T))
    boxes[f] = BBox{T}((lo1 - δ, lo2 - δ, lo3), (up1 + δ, up2 + δ, up3))
end

function _facet_bounding_boxes!(boxes, surf::ContactSurface, X, U, tol)
    nf = num_facets(surf)
    nf == 0 && return boxes
    backend = KA.get_backend(boxes)
    ND = spatial_dimension(surf)
    NN = node_capacity(surf.basis)
    _facet_bounding_boxes_kernel!(backend)(
        boxes, surf.facets, X, U, tol, Val(ND), Val(NN);
        ndrange = nf
    )
    return boxes
end

@kernel function _bin_interactions_kernel!(
    interactions, num_interactions, contacts, facets_a, facets_b, ::Val{NNa}, ::Val{NNb}
) where {NNa, NNb}
    i = @index(Global)
    a, b = contacts[i]
    if !_shares_node(facets_a, a, facets_b, b, Val(NNa), Val(NNb))
        slot = Atomix.@atomic num_interactions[b] += 1
        if slot <= size(interactions, 1)
            interactions[slot, b] = a
        end
    end
end

# squared distance between the closest nodes of facets a and b
@inline function _node_distance_sq(facets_a, a, facets_b, b, X, U, ::Val{ND}, ::Val{NNa}, ::Val{NNb}) where {ND, NNa, NNb}
    xa = facet_coordinates(facets_a, X, U, a, Val(ND), Val(NNa))
    xb = facet_coordinates(facets_b, X, U, b, Val(ND), Val(NNb))
    d = typemax(eltype(xa))
    for j in 1:NNb, i in 1:NNa
        v = xa[:, i] - xb[:, j]
        d = min(d, dot(v, v))
    end
    return d
end

# the candidates of facet b are the closest facets by node distance, in order
@kernel function _nearest_interactions_kernel!(
    interactions, num_interactions, facets_a, facets_b, X, U, nd, nna::Val{NNa}, nnb::Val{NNb}
) where {NNa, NNb}
    b = @index(Global)
    last_d, last_a = typemin(eltype(X)), 0
    n = 0
    for slot in axes(interactions, 1)
        best_d, best_a = typemax(eltype(X)), 0
        for a in axes(facets_a, 2)
            if !_shares_node(facets_a, a, facets_b, b, nna, nnb)
                d = _node_distance_sq(facets_a, a, facets_b, b, X, U, nd, nna, nnb)
                if (d, a) > (last_d, last_a) && d < best_d
                    best_d, best_a = d, a
                end
            end
        end
        best_a == 0 && break
        interactions[slot, b] = best_a
        last_d, last_a = best_d, best_a
        n = slot
    end
    num_interactions[b] = n
end

"""
$(TYPEDSIGNATURES)
Broad phase search: find the candidate primary facets of every secondary
facet in the current configuration `X + U` with a BVH from ImplicitBVH.jl.
Facets that share a node are never candidates, so a pair of one sideset with
itself (self contact) needs no special treatment.
With an infinite `search_tolerance` the candidates are the `max_neighbors`
facets with the closest nodes instead, found by brute force as in OptimiSM.
Call this whenever the configuration has changed enough that new facets may
come into contact, e.g. at the start of every load step.

Returns the number of secondary facets whose candidates did not all fit in
`max_neighbors` (a warning is printed when this is nonzero).
"""
function update_interactions!(cache::ContactPairCache, X, U)
    if size(X) != size(U)
        throw(DimensionMismatch("X and U have different sizes"))
    end
    _invalidate!(cache.projection_state)
    interactions, num_interactions = cache.interactions, cache.num_interactions
    fill!(interactions, 0)
    fill!(num_interactions, 0)

    if num_facets(cache.side_a) == 0 || num_facets(cache.side_b) == 0
        return 0
    end

    if isinf(cache.search_tolerance)
        _nearest_interactions_kernel!(KA.get_backend(interactions))(
            interactions, num_interactions, cache.side_a.facets, cache.side_b.facets, X, U,
            Val(spatial_dimension(cache)), Val(node_capacity(cache.side_a.basis)),
            Val(node_capacity(cache.side_b.basis));
            ndrange = num_facets(cache.side_b)
        )
        return 0
    end

    _facet_bounding_boxes!(cache.boxes_a, cache.side_a, X.data, U.data, cache.search_tolerance)
    _facet_bounding_boxes!(cache.boxes_b, cache.side_b, X.data, U.data, cache.search_tolerance)

    bvh_a = BVH(cache.boxes_a, BBox{Float64})
    bvh_b = BVH(cache.boxes_b, BBox{Float64})
    traversal = traverse(bvh_a, bvh_b)
    contacts = traversal.contacts

    if length(contacts) > 0
        backend = KA.get_backend(interactions)
        _bin_interactions_kernel!(backend)(
            interactions, num_interactions, contacts,
            cache.side_a.facets, cache.side_b.facets,
            Val(node_capacity(cache.side_a.basis)), Val(node_capacity(cache.side_b.basis));
            ndrange = length(contacts)
        )
    end

    n_overflow = count(>(max_neighbors(cache)), num_interactions)
    if n_overflow > 0
        @warn "$n_overflow secondary facets found more than $(max_neighbors(cache)) " *
              "candidate facets; extra candidates were dropped. Increase max_neighbors " *
              "or decrease search_tolerance."
    end
    return n_overflow
end

function update_interactions!(caches::AbstractVector{<:ContactPairCache}, X, U)
    n = 0
    for cache in caches
        n += update_interactions!(cache, X, U)
    end
    return n
end
