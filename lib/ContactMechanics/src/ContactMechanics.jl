module ContactMechanics

export AbstractContactFormulation
export BarrierContact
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
include("ClosestPointProjection.jl")
include("GapLinearization.jl")
include("ContactPair.jl")
include("Search.jl")
include("PenaltyContact.jl")
include("BarrierContact.jl")
include("Assembly.jl")

end # module ContactMechanics
