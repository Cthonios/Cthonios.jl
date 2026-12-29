module FiniteElementSolvers

export AMGPreconditioner
export AbstractObjective
export AugmentedLagrangeSolver
export BoundConstrainedSolver
export CholeskyPreconditioner
export EigenSolver
export ExplicitSolver
export ImplicitSolver
export JacobiPreconditioner
export KrylovSolver
export LLDLPreconditioner
export LUPreconditioner
export NewtonSolver
export NoPreconditioner
export NoPredictor
export TangentPredictor
export TrustRegionSolver
export assembler
export gradient
export hessian
export initialize!
export lumped_mass
export mass_matrix
export update_preconditioner!
export value
export solve!

import AlgebraicMultigrid as AMG
import FiniteElementContainers as FEC
import LimitedLDLFactorizations: factorized, lldl
using Arpack
using DocStringExtensions
using FiniteElementContainers
using Krylov
using LinearAlgebra
using Printf
using TimerOutputs

"""
"""
abstract type AbstractObjective{
    RT <: Number,
    RV <: AbstractArray{RT, 1},
    A # Assembler type
} end

function FiniteElementContainers.create_field(o::AbstractObjective)
    return FiniteElementContainers.create_field(o.assembler)
end

function FiniteElementContainers.create_unknowns(o::AbstractObjective)
    return FiniteElementContainers.create_unknowns(o.assembler)
end

function assembler(o::AbstractObjective)
    return o.assembler
end

function gradient end
function hessian end
function hvp end
function initialize! end
function lumped_mass end
function mass_matrix end
function value end

# common solver pieces
include("LinearSolvers.jl")
include("Preconditioners.jl")
include("Predictors.jl")

# nonlinear solvers
include("NewtonSolver.jl")
include("TrustRegionSolver.jl")
include("AugmentedLagrange.jl")
include("BoundConstrainedSolver.jl")

# compound user facing solvers built on above
include("EigenSolver.jl")
include("ExplicitSolver.jl")
include("ImplicitSolver.jl")

end # module FiniteElementSolvers
