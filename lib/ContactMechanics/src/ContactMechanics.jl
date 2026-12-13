module ContactMechanics

export AbstractContactFormulation
export AbstractFrictionModel
export BarrierContact
export ContactPair
export ContactPairCache
export ContactSurface
export CoulombFriction
export FrictionCache
export PenaltyContact
export assemble_contact_matrix_action!
export assemble_contact_vector!
export contact_energy
export contact_gaps
export contact_stiffness
export create_contact_pair_caches
export update_friction_points!
export update_interactions!
export update_normal_forces!

import Atomix
import ForwardDiff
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
include("GapConstraint.jl")
include("SmoothedGap.jl")
include("PatchGap.jl")
include("Friction.jl")

end # module ContactMechanics
