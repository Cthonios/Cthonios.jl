"""
    LinearSolidMechanics(formulation, model)

Small strain solid mechanics with the model `LinearElastic()`.
"""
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
    R_el,
    physics::LinearSolidMechanics, ref_fe, X_el, t, dt, props_el, state,
    u_el, u_el_old
)
    for q in 1:num_cell_quadrature_points(ref_fe)
        interps = map_interpolants(ref_fe, X_el, q)
        state_old_q, state_new_q = state_variables(state, q)
        (; ∇N_X, JxW) = interps
        ∇u_q = interpolate_field_gradients(physics, interps, u_el)

        # kinematics
        ∇u_q = modify_field_gradients(physics.formulation, ∇u_q)
        ε_q = linear_strain(∇u_q)

        # constitutive
        θ = 0.0 # TODO
        σ_q = ConstitutiveModels.cauchy_stress(
            physics.constitutive_model, props_el, state_old_q, state_new_q, dt, ε_q, θ
        )
        R_el += gradients_contribution(physics.formulation, ∇N_X, JxW * σ_q)
    end
    return nothing
end

@inline function FiniteElementContainers.stiffness!(
    K_el,
    physics::LinearSolidMechanics, ref_fe, X_el, t, dt, props_el, state,
    u_el, u_el_old
)
    for q in 1:num_cell_quadrature_points(ref_fe)
        interps = map_interpolants(ref_fe, X_el, q)
        state_old_q, state_new_q = state_variables(state, q)
        (; ∇N_X, JxW) = interps
        ∇u_q = interpolate_field_gradients(physics, interps, u_el)

        # kinematics
        ∇u_q = modify_field_gradients(physics.formulation, ∇u_q)
        ε_q = linear_strain(∇u_q)

        # constitutive
        θ = 0.0 # TODO
        C_q = ConstitutiveModels.spatial_tangent(
            physics.constitutive_model, props_el, state_old_q, state_new_q, dt, ε_q, θ
        )
        K_el += gradients_and_gradients_contribution(physics.formulation, ∇N_X, JxW * C_q)
    end
    return nothing
end

@inline function FiniteElementContainers.stiffness_action!(
    Kv_el,
    physics::LinearSolidMechanics, ref_fe, X_el, t, dt, props_el, state,
    u_el, u_el_old, v_el
)
    for q in 1:num_cell_quadrature_points(ref_fe)
        interps = map_interpolants(ref_fe, X_el, q)
        state_old_q, state_new_q = state_variables(state, q)
        (; ∇N_X, JxW) = interps
        ∇u_q = interpolate_field_gradients(physics, interps, u_el)

        # kinematics
        ∇u_q = modify_field_gradients(physics.formulation, ∇u_q)
        ε_q = linear_strain(∇u_q)

        # constitutive
        θ = 0.0 # TODO
        C_q = ConstitutiveModels.spatial_tangent(
            physics.constitutive_model, props_el, state_old_q, state_new_q, dt, ε_q, θ
        )
        Kv_el += gradients_and_gradients_contribution(physics.formulation, ∇N_X, JxW * C_q) * v_el
    end
    return nothing
end
