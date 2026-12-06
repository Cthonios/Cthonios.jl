module ContactMechanics

# Contact is organized along two axes
#   1. the enforcement strategy: how the contact constraint is discretized
#      (currently quadrature-point-to-surface, see Assembly.jl)
#   2. the formulation: how the constraint is enforced (currently
#      frictionless penalty, see PenaltyContact.jl)
#
# Surfaces may be made of any facet type ReferenceFiniteElements provides
# (edges in 2D, triangles and quadrilaterals in 3D, any polynomial degree).
# The broad phase search uses ImplicitBVH.jl and every evaluation runs in
# KernelAbstractions kernels, so all of it works on GPU arrays.

export AbstractContactFormulation
export ContactPair
export ContactPairCache
export ContactSurface
export PenaltyContact
export assemble_contact_matrix_action!
export assemble_contact_vector!
export contact_energy
export contact_gaps
export contact_stiffness
export create_contact_pair_caches
export update_interactions!

import Adapt
import Atomix
import KernelAbstractions as KA
using DocStringExtensions
using FiniteElementContainers
using ImplicitBVH
using ImplicitBVH: BBox
using KernelAbstractions: @index, @kernel
using LinearAlgebra
using ReferenceFiniteElements
using SparseArrays
using StaticArrays

"""
$(TYPEDEF)
Supertype of contact constraint enforcement methods (penalty, augmented
Lagrangian, ...).
"""
abstract type AbstractContactFormulation end

include("SurfaceInterpolation.jl")
include("ContactSurface.jl")
include("ContactPair.jl")
include("ClosestPointProjection.jl")
include("GapLinearization.jl")
include("Search.jl")
include("PenaltyContact.jl")
include("Assembly.jl")

end # module ContactMechanics
