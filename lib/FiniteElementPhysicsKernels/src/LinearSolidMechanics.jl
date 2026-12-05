struct LinearSolidMechanics{NF, NP, NS, Form, Model} <: AbstractSolidMechanics{NF, NP, NS, Form, Model}
    formulation::Form
    constitutive_model::Model
end

function LinearSolidMechanics(formulation, model)
    @assert model isa LinearElastic
    NF = num_dimensions(formulation)
    NP = ConstitutiveModels.num_properties(model)
    NS = ConstitutiveModels.num_state_variables(model)
    return LinearSolidMechanics{NF, NP, NS, typeof(formulation), typeof(model)}(
        formulation, model
    )
end

@inline function FiniteElementContainers.energy(
    physics::LinearSolidMechanics, interps, x_el, t, dt, u_el, u_el_old, state_old_q, state_new_q, props_el
)
    interps = map_interpolants(interps, x_el)
    (; X_q, N, ∇N_X, JxW) = interps
    ∇u_q = interpolate_field_gradients(physics, interps, u_el)
  
    # kinematics
    ∇u_q = modify_field_gradients(physics.formulation, ∇u_q)
    ε_q = linear_strain(∇u_q)

    # constitutive
    θ = 0.0 # TODO
    ψ_q = ConstitutiveModels.helmholtz_free_energy(
        physics.constitutive_model, props_el, state_old_q, state_new_q, dt, ε_q, θ
    )  
    return JxW * ψ_q
end

@inline function FiniteElementContainers.residual!(
    storage, e,
    physics::LinearSolidMechanics, t, dt, props_el, 
    state_old_q, state_new_q,
    conn, interps, x_el, u_el, u_el_old
  )
    interps = map_interpolants(interps, x_el)
    (; X_q, N, ∇N_X, JxW) = interps
    ∇u_q = interpolate_field_gradients(physics, interps, u_el)
  
    # kinematics
    ∇u_q = modify_field_gradients(physics.formulation, ∇u_q)
    ε_q = linear_strain(∇u_q)

    # constitutive
    θ = 0.0 # TODO
    σ_q = ConstitutiveModels.cauchy_stress(
        physics.constitutive_model, props_el, state_old_q, state_new_q, dt, ε_q, θ
    )
    scatter_with_gradients!(storage, physics.formulation, e, conn, ∇N_X, JxW * σ_q)
    return nothing
end

@inline function FiniteElementContainers.stiffness!(
    storage, e,
    physics::LinearSolidMechanics, t, dt, props_el, 
    state_old_q, state_new_q,
    conn, interps, x_el, u_el, u_el_old
)
    interps = map_interpolants(interps, x_el)
    (; X_q, N, ∇N_X, JxW) = interps
    ∇u_q = interpolate_field_gradients(physics, interps, u_el)
  
    # kinematics
    ∇u_q = modify_field_gradients(physics.formulation, ∇u_q)
    ε_q = linear_strain(∇u_q)

    # constitutive
    θ = 0. # TODO
    C_q = ConstitutiveModels.spatial_tangent(
        physics.constitutive_model, props_el, state_old_q, state_new_q, dt, ε_q, θ
    )
    scatter_with_gradients_and_gradients!(
      storage, physics.formulation, e, conn, ∇N_X, JxW * C_q
    )
    return nothing
end

@inline function FiniteElementContainers.stiffness_action!(
    storage, e,
    physics::LinearSolidMechanics, t, dt, props_el, 
    state_old_q, state_new_q,
    conn, interps, x_el, u_el, u_el_old, v_el
  )
    interps = map_interpolants(interps, x_el)
    (; ∇N_X, JxW) = interps
    ∇u_q = interpolate_field_gradients(physics, interps, u_el)
    ∇u_q = modify_field_gradients(physics.formulation, ∇u_q)
    ε_q = linear_strain(∇u_q)

    # constitutive
    θ = 0. # TODO
    C_q = ConstitutiveModels.spatial_tangent(
        physics.constitutive_model, props_el, state_old_q, state_new_q, dt, ε_q, θ
    )
    scatter_with_gradients_and_gradients!(storage, physics.formulation, e, conn, ∇N_X, JxW * C_q, v_el)
    return nothing
end
