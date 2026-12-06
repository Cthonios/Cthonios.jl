"""
$(TYPEDEF)
A contact surface: a set of facets (edges in 2D, faces in 3D) of one element
type, the static basis used to interpolate them and a quadrature rule.

$(TYPEDFIELDS)
"""
struct ContactSurface{
    B <: SurfaceBasis,
    Q <: SurfaceQuadrature,
    IM <: AbstractMatrix{<:Integer}
}
    "static interpolation of a facet"
    basis::B
    "quadrature rule used when this surface is the secondary (integrated) side"
    quadrature::Q
    "node ids of each facet, `num_nodes_per_facet x num_facets`, in the surface element's node order"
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
    quadrature = SurfaceQuadrature(surface_element, q_degree)
    return ContactSurface(basis, quadrature, convert(Matrix{Int}, facets))
end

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

"""
$(TYPEDSIGNATURES)
Contact surface from the sideset `sset_name` of an `UnstructuredMesh`. The
facet element type is the boundary element of the volume element of the block
the sideset lives on; `interp_type` and `p_degree` are interpreted as in
`FiniteElementContainers.FunctionSpace`.
"""
function ContactSurface(
    mesh, sset_name::Union{String, Symbol};
    interp_type = Lagrange,
    p_degree::Union{Nothing, Int} = nothing,
    q_degree::Union{Nothing, Int} = nothing
)
    sset_name = String(sset_name)
    block = _sideset_block(mesh, sset_name)
    elem_name = uppercase(mesh.element_types[block])
    elem_type = FiniteElementContainers.elem_type_map[elem_name]
    p = p_degree === nothing ? FiniteElementContainers._default_p[elem_name] : p_degree
    interp = FiniteElementContainers._block_interp_type(elem_name, interp_type)
    volume_element = elem_type{interp, p}()
    surface_element = boundary_element(volume_element, 1)

    n_sides = length(mesh.sideset_sides[sset_name])
    side_nodes = mesh.sideset_side_nodes[sset_name]
    facets = reshape(collect(side_nodes), length(side_nodes) ÷ max(n_sides, 1), n_sides)

    if q_degree === nothing
        q_degree = polynomial_degree(surface_element) + 1
    end
    return ContactSurface(surface_element, facets; q_degree = q_degree)
end

num_facets(surf::ContactSurface) = size(surf.facets, 2)
num_nodes_per_facet(surf::ContactSurface) = size(surf.facets, 1)
num_quadrature_points(surf::ContactSurface) = num_quadrature_points(surf.quadrature)
spatial_dimension(surf::ContactSurface) = spatial_dimension(surf.basis)

function Base.show(io::IO, surf::ContactSurface; tab = "")
    println(io, "$(tab)ContactSurface:")
    println(io, "$(tab)  Number of facets             = $(num_facets(surf))")
    println(io, "$(tab)  Nodes per facet              = $(num_nodes_per_facet(surf))")
    println(io, "$(tab)  Quadrature points per facet  = $(num_quadrature_points(surf))")
    println(io, "$(tab)  Reference domain             = $(typeof(surf.basis.domain))")
end

Adapt.@adapt_structure ContactSurface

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
"""
function facet_coordinates(surf::ContactSurface, X, U, f::Integer)
    ND = spatial_dimension(surf)
    NN = num_surface_nodes(surf.basis)
    return facet_coordinates(surf.facets, _flat(X), _flat(U), f, Val(ND), Val(NN))
end
