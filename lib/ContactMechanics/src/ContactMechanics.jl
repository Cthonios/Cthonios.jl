module ContactMechanics

export AbstractContactDiscretization
export AbstractContactFormulation
export AbstractFrictionModel
export BarrierContact
export ContactPair
export ContactPairCache
export ContactSurface
export CoulombFriction
export FrictionCache
export GaussPointToSurface
export Mortar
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

"""
$(TYPEDEF)
Supertype of the ways to turn the gap between two surfaces into discrete gaps
that a formulation acts on, see [`GaussPointToSurface`](@ref) and
[`Mortar`](@ref).
"""
abstract type AbstractContactDiscretization end

"""
$(TYPEDEF)
Contact acts on the gap at every quadrature point of the secondary surface.
"""
struct GaussPointToSurface <: AbstractContactDiscretization end

"""
$(TYPEDEF)
Contact acts on weighted averages of the gap, one per vertex of the secondary
surface, see `MortarContact.jl`. The quadrature rule sets the accuracy of the
averages but not their number.
"""
struct Mortar <: AbstractContactDiscretization end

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
include("MortarContact.jl")

end # module ContactMechanics
