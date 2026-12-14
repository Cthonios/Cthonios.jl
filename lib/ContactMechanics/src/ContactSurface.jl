"""
$(TYPEDEF)
A contact surface: a set of facets (edges in 2D, faces in 3D) of one element
type, the static basis used to interpolate them and a quadrature rule.

The type depends on the element type only through the capacities of the
basis, so surfaces padded to a common capacity (see [`pad_surface`](@ref))
have the same type. `facets` has one row per node of the capacity; the rows
of padded nodes repeat the first node of the facet, which carries zero shape
functions there.

$(TYPEDFIELDS)
"""
struct ContactSurface{
    B <: SurfaceBasis,
    RM <: AbstractMatrix{<:Number},
    RV <: AbstractVector{<:Number},
    IM <: AbstractMatrix{<:Integer}
}
    basis::B
    quadrature_points::RM
    quadrature_weights::RV
    facets::IM
end

"""
$(TYPEDSIGNATURES)
Contact surface from a surface element type and a facet connectivity matrix
(`num_nodes_per_facet x num_facets`). Facet nodes must be ordered such that the
facet normal (see [`normal_and_measure`](@ref)) points out of the body, which
is the Exodus side ordering.

`q_degree` is the Gauss-Legendre degree of the quadrature rule on each facet.
"""
function ContactSurface(
    surface_element::ReferenceFiniteElements.AbstractElementType,
    facets::AbstractMatrix{<:Integer};
    q_degree::Int = polynomial_degree(surface_element) + 1
)
    basis = SurfaceBasis(surface_element)
    if size(facets, 1) != num_surface_nodes(basis)
        throw(DimensionMismatch(
            "Facets have $(size(facets, 1)) nodes but $surface_element has $(num_surface_nodes(basis))"
        ))
    end
    points, weights = surface_quadrature(surface_element, q_degree)
    return ContactSurface(basis, points, weights, convert(Matrix{Int}, facets))
end

"""
$(TYPEDSIGNATURES)
Contact surface from the sideset `sset_name` of an `UnstructuredMesh`. The
facet element type is the boundary element of the volume element of the block
the sideset lives on; `interp_type` and `p_degree` are interpreted as in
`FiniteElementContainers.FunctionSpace`. `discretization` sets the default of
`q_degree`.
"""
function ContactSurface(
    mesh, sset_name::String;
    interp_type = Lagrange,
    p_degree::Union{Nothing, Int} = nothing,
    q_degree::Union{Nothing, Int} = nothing,
    discretization::AbstractContactDiscretization = GaussPointToSurface()
)
    sset_name = String(sset_name)
    block = _sideset_block(mesh, sset_name)
    elem_name = uppercase(mesh.element_types[block])
    elem_type = FiniteElementContainers.elem_type_map[elem_name]
    p = p_degree === nothing ? FiniteElementContainers._default_p[elem_name] : p_degree
    interp = FiniteElementContainers._block_interp_type(elem_name, interp_type)
    volume_element = elem_type{interp, p}()
    surface_element = boundary_element(volume_element, 1)
    facets = _sideset_facets(mesh, sset_name, block, volume_element)

    if q_degree === nothing
        q_degree = default_q_degree(discretization, surface_element)
    end
    return ContactSurface(surface_element, facets; q_degree = q_degree)
end

"""
$(TYPEDSIGNATURES)
Copy of `surf` with its basis padded to node capacity `NN` and monomial
capacity `NM` (see [`pad_basis`](@ref)).
"""
function pad_surface(surf::ContactSurface, nn::Val{NN}, nm::Val{NM}) where {NN, NM}
    basis = pad_basis(surf.basis, nn, nm)
    facets = surf.facets[1:num_nodes_per_facet(surf), :]
    pad = repeat(facets[1:1, :], NN - size(facets, 1))
    return ContactSurface(basis, surf.quadrature_points, surf.quadrature_weights, vcat(facets, pad))
end

"""
$(TYPEDSIGNATURES)
Pad `surfs` to the largest node and monomial capacity among them so they all
have the same concrete type.
"""
function pad_surfaces(surfs::AbstractVector{<:ContactSurface})
    if !allequal(map(spatial_dimension, surfs))
        throw(ArgumentError("Contact surfaces must have the same spatial dimension"))
    end
    nn = maximum(s -> node_capacity(s.basis), surfs)
    nm = maximum(s -> monomial_capacity(s.basis), surfs)
    return [pad_surface(s, Val(nn), Val(nm)) for s in surfs]
end

default_q_degree(::GaussPointToSurface, el) = polynomial_degree(el) + 1

function _sideset_block(mesh, sset_name::String)
    elems = mesh.sideset_elems[sset_name]
    blocks = String[]
    for name in block_names(mesh)
        if any(in(Set(mesh.element_id_maps[name])), elems)
            push!(blocks, name)
        end
    end
    if length(blocks) != 1
        throw(ArgumentError(
            "Contact sideset $sset_name must lie in exactly one element block, found $(blocks)"
        ))
    end
    return blocks[1]
end

# Facet connectivity taken from the side of the parent element, which orders
# the nodes for an outward normal. The side nodes stored with a sideset follow
# whatever order the mesh reader gives (e.g. the direction of a gmsh curve).
function _sideset_facets(mesh, sset_name::String, block::String, volume_element)
    conn = mesh.element_conns[block]
    elems = indexin(mesh.sideset_elems[sset_name], mesh.element_id_maps[block])
    sides = mesh.sideset_sides[sset_name]
    side_dofs = boundary_dofs(volume_element)
    facets = zeros(Int, size(side_dofs, 1), length(sides))
    for (f, (e, s)) in enumerate(zip(elems, sides))
        facets[:, f] .= conn[side_dofs[:, s], e]
    end
    return facets
end

num_facets(surf::ContactSurface) = size(surf.facets, 2)
num_nodes_per_facet(surf::ContactSurface) = num_surface_nodes(surf.basis)
num_quadrature_points(surf::ContactSurface) = length(surf.quadrature_weights)
spatial_dimension(surf::ContactSurface) = spatial_dimension(surf.basis)
quadrature_point(surf::ContactSurface, q) =
    _quadrature_point(surf.quadrature_points, q, Val(parametric_dimension(surf.basis)))
quadrature_weight(surf::ContactSurface, q) = surf.quadrature_weights[q]

function Base.show(io::IO, surf::ContactSurface; tab = "")
    println(io, "$(tab)ContactSurface:")
    println(io, "$(tab)  Number of facets             = $(num_facets(surf))")
    println(io, "$(tab)  Nodes per facet              = $(num_nodes_per_facet(surf))")
    println(io, "$(tab)  Quadrature points per facet  = $(num_quadrature_points(surf))")
    println(io, "$(tab)  Reference domain             = $(shape(surf.basis.domain))")
    println(io, "$(tab)  Node capacity                = $(node_capacity(surf.basis))")
end

# nodal coordinates (X + U) of facet f as a static ND x NN matrix
@inline function facet_coordinates(
    facets, X, U, f, ::Val{ND}, ::Val{NN}
) where {ND, NN}
    return SMatrix{ND, NN, eltype(X), ND * NN}(ntuple(i -> begin
        d = (i - 1) % ND + 1
        n = facets[(i - 1) ÷ ND + 1, f]
        k = (n - 1) * ND + d
        X[k] + U[k]
    end, Val(ND * NN)))
end

"""
$(TYPEDSIGNATURES)
Current coordinates of the nodes of facet `f` as an `ND x NN` static matrix.
`X` and `U` are nodal fields (matrices `ND x num_nodes` or `H1Field`s).
Columns past the number of facet nodes are padding.
"""
function facet_coordinates(surf::ContactSurface, X, U, f::Integer)
    ND = spatial_dimension(surf)
    NN = node_capacity(surf.basis)
    return facet_coordinates(surf.facets, X.data, U.data, f, Val(ND), Val(NN))
end
