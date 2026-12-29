module Cthonios

# Re-exports from FiniteElementContainers
export DirichletBC
export InitialCondition
export NeumannBC
export PlaneStrain
export ThreeDimensional
export TimerOutput
export TimeStepper
export UnstructuredMesh
export create_unknowns
export energy
export residual
export stiffness
export @SVector

# re-exports from FiniteElementSolvers
export AMGPreconditioner
export AugmentedLagrangeSolver
export BoundConstrainedSolver
export CholeskyPreconditioner
export EigenSolver
export ExplicitSolver
export ImplicitSolver
export JacobiPreconditioner
export LLDLPreconditioner
export LUPreconditioner
export NoPreconditioner
export NoPredictor
export TangentPredictor
export TrustRegionSolver
export initialize!

# re-exports from ContactMechanics
export ContactPair
export BarrierContact
export CoulombFriction
export GaussPointToSurface
export Mortar
export PenaltyContact

# objectives
export BoundConstrainedObjective
export ConstrainedObjective
export ConstrainedPredictor
export ContactConstraint
export ContactObjective
export EigenObjective
export ExplicitDynamicsObjective
export ImplicitDynamicsObjective
export QuasiStaticObjective
export RigidPlaneConstraint

# physics
export HeatConduction
export LinearSolidMechanics
export PhaseFieldSolidMechanics
export SolidMechanics

# qois
export ScalarQOIExtractor

# sims
export SingleDomainSimulation
# export evolve!

import ConstitutiveModels
import ContactMechanics: ContactPair
import FiniteElementContainers as FEC
import FiniteElementContainers: 
    AbstractField,
    BCBookKeeping,
    DofManager,
    FunctionSpace,
    H1Field,
    InitialCondition,
    DirichletBC,
    L2Field,
    NeumannBC,
    PlaneStrain,
    PostProcessor,
    ScalarFunction,
    SparseMatrixAssembler,
    ThreeDimensional,
    TimeStepper,
    UnstructuredMesh,
    VectorFunction,
    create_field,
    create_parameters,
    create_unknowns,
    energy,
    mass,
    mass!,
    mass_action,
    residual,
    residual!,
    stiffness,
    stiffness!,
    stiffness_action!
import FiniteElementSolvers as FES
import ForwardDiff
import KernelAbstractions as KA
import KernelAbstractions: CPU
import Tensors: SymmetricTensor, Tensor, symmetric
using ContactMechanics
using DocStringExtensions
using FiniteElementPhysicsKernels
using FiniteElementSolvers
using Gmsh
using Krylov
using LinearAlgebra
using Printf
using ReferenceFiniteElements
using SparseArrays
using StaticArrays
using StructArrays
using TimerOutputs

# include("contact/Contact.jl")
include("objectives/Objectives.jl")
include("Physics.jl")
include("QOIExtractors.jl")
include("Simulations.jl")

end # module
