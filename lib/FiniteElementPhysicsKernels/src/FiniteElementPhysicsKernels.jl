module FiniteElementPhysicsKernels

export setup_function
export stable_time_step
export HeatConduction
export LinearSolidMechanics
export PhaseFieldSolidMechanics
export SolidMechanics

import FiniteElementContainers
import FiniteElementContainers: AbstractPhysics,
    ElementMatrix,
    ElementVector,
    FunctionSpace,
    GeneralFormulation,
    GeneralFunction,
    PlaneStrain,
    ScalarFunction,
    VectorFunction,
    discrete_gradient,
    extract_stiffness,
    extract_stress,
    gradients_and_gradients_contribution,
    gradients_and_values_contribution,
    gradients_contribution,
    interpolate_field_gradients,
    interpolate_field_values_and_gradients,
    interpolate_field_values,
    map_interpolants,
    modify_field_gradients,
    num_cell_quadrature_points,
    num_dimensions,
    num_fields,
    values_and_gradients_contribution,
    values_and_values_contribution,
    values_contribution,
    state_variables
using ConstitutiveModels
using StaticArrays
using Tensors

include("Common.jl")

# physics implementations
include("HeatConduction.jl")
include("LinearSolidMechanics.jl")
include("PhaseFieldSolidMechanics.jl")
include("SolidMechanics.jl")

end # module FiniteElementPhysicsKernels
