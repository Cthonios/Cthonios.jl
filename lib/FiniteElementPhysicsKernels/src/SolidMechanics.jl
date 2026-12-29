"""
    SolidMechanics(formulation, model)

Finite deformation solid mechanics with a model from ConstitutiveModels.
"""
struct SolidMechanics{NF, NP, NS, Form, Model} <: AbstractSolidMechanics{NF, NP, NS, Form, Model}
    formulation::Form
    constitutive_model::Model
end

function SolidMechanics(formulation, model)
    NF = num_dimensions(formulation)
    NP = ConstitutiveModels.num_properties(model)
    NS = ConstitutiveModels.num_state_variables(model)
    return SolidMechanics{NF, NP, NS, typeof(formulation), typeof(model)}(
        formulation, model
    )
end

@inline function FiniteElementContainers.energy(
    physics::SolidMechanics, interps, x_el, t, dt, u_el, u_el_old, state_old_q, state_new_q, props_el
)
    interps = map_interpolants(interps, x_el)
    (; X_q, N, ∇N_X, JxW) = interps
    ∇u_q = interpolate_field_gradients(physics, interps, u_el)
  
    # kinematics
    ∇u_q = modify_field_gradients(physics.formulation, ∇u_q)

    # constitutive
    θ = 0.0 # TODO
    ψ_q = ConstitutiveModels.helmholtz_free_energy(
        physics.constitutive_model, props_el, state_old_q, state_new_q, dt, ∇u_q, θ
    )  
    return JxW * ψ_q
end

# NOTE this does not integrate things
@inline function general_material_qoi(
    func,
    physics::SolidMechanics, interps, x_el, t, dt, u_el, u_el_old, state_old_q, state_new_q, props_el
)
    interps = map_interpolants(interps, x_el)
    (; X_q, N, ∇N_X, JxW) = interps
    ∇u_q = interpolate_field_gradients(physics, interps, u_el)
  
    # kinematics
    ∇u_q = modify_field_gradients(physics.formulation, ∇u_q)

    # constitutive
    θ = 0.0 # TODO
    ψ_q = func(
        physics.constitutive_model, props_el, state_old_q, state_new_q, dt, ∇u_q, θ
    )  
    return ψ_q
end

@inline function general_integrated_material_qoi(
    func,
    physics::SolidMechanics, interps, x_el, t, dt, u_el, u_el_old, state_old_q, state_new_q, props_el
)
    interps = map_interpolants(interps, x_el)
    (; X_q, N, ∇N_X, JxW) = interps
    ∇u_q = interpolate_field_gradients(physics, interps, u_el)
  
    # kinematics
    ∇u_q = modify_field_gradients(physics.formulation, ∇u_q)

    # constitutive
    θ = 0.0 # TODO
    ψ_q = func(
        physics.constitutive_model, props_el, state_old_q, state_new_q, dt, ∇u_q, θ
    )  
    return JxW * ψ_q
end

@inline function FiniteElementContainers.residual(
    physics::SolidMechanics, interps, x_el, t, dt, u_el, u_el_old, state_old_q, state_new_q, props_el
)
    interps = map_interpolants(interps, x_el)
    (; X_q, N, ∇N_X, JxW) = interps
    ∇u_q = interpolate_field_gradients(physics, interps, u_el)
  
    # kinematics
    ∇u_q = modify_field_gradients(physics.formulation, ∇u_q)

    # constitutive
    θ = 0.0 # TODO
    P_q = ConstitutiveModels.pk1_stress(
        physics.constitutive_model, props_el, state_old_q, state_new_q, dt, ∇u_q, θ
    )    
    # turn into voigt notation
    P_q = extract_stress(physics.formulation, P_q)
    G_q = discrete_gradient(physics.formulation, ∇N_X)
    f_q = G_q * P_q
    return JxW * f_q[:]
end

@inline function FiniteElementContainers.residual!(
    R_el,
    physics::SolidMechanics, ref_fe, X_el, t, dt, props_el, state,
    u_el, u_el_old
)
    for q in 1:num_cell_quadrature_points(ref_fe)
        interps = map_interpolants(ref_fe, X_el, q)
        state_old_q, state_new_q = state_variables(state, q)
        (; ∇N_X, JxW) = interps
        ∇u_q = interpolate_field_gradients(physics, interps, u_el)

        # kinematics
        ∇u_q = modify_field_gradients(physics.formulation, ∇u_q)

        # constitutive
        θ = 0.0 # TODO
        P_q = ConstitutiveModels.pk1_stress(
            physics.constitutive_model, props_el, state_old_q, state_new_q, dt, ∇u_q, θ
        )
        R_el += gradients_contribution(physics.formulation, ∇N_X, JxW * P_q)
    end
    return nothing
end

@inline function FiniteElementContainers.stiffness(  
    physics::SolidMechanics, interps, x_el, t, dt, u_el, u_el_old, state_old_q, state_new_q, props_el
)
    interps = map_interpolants(interps, x_el)
    (; X_q, N, ∇N_X, JxW) = interps
    ∇u_q = interpolate_field_gradients(physics, interps, u_el)
    
    # kinematics
    ∇u_q = modify_field_gradients(physics.formulation, ∇u_q)

    # constitutive
    θ = 0. # TODO
    A_q = ConstitutiveModels.material_tangent(
        physics.constitutive_model, props_el, state_old_q, state_new_q, dt, ∇u_q, θ
    )
    # turn into voigt notation
    K_q = extract_stiffness(physics.formulation, A_q)
    G_q = discrete_gradient(physics.formulation, ∇N_X)
    return JxW * G_q * K_q * G_q'
end

@inline function FiniteElementContainers.stiffness!(
    K_el,
    physics::SolidMechanics, ref_fe, X_el, t, dt, props_el, state,
    u_el, u_el_old
)
    for q in 1:num_cell_quadrature_points(ref_fe)
        interps = map_interpolants(ref_fe, X_el, q)
        state_old_q, state_new_q = state_variables(state, q)
        (; ∇N_X, JxW) = interps
        ∇u_q = interpolate_field_gradients(physics, interps, u_el)

        # kinematics
        ∇u_q = modify_field_gradients(physics.formulation, ∇u_q)

        # constitutive
        θ = 0.0 # TODO
        A_q = ConstitutiveModels.material_tangent(
            physics.constitutive_model, props_el, state_old_q, state_new_q, dt, ∇u_q, θ
        )
        K_el += gradients_and_gradients_contribution(physics.formulation, ∇N_X, JxW * A_q)
    end
    return nothing
end

@inline function FiniteElementContainers.stiffness_action(
    physics::SolidMechanics, interps, x_el, t, dt, u_el, u_el_old, v_el, state_old_q, state_new_q, props_el
)
    interps = map_interpolants(interps, x_el)
    (; ∇N_X, JxW) = interps
    ∇u_q = interpolate_field_gradients(physics, interps, u_el)
    ∇u_q = modify_field_gradients(physics.formulation, ∇u_q)

    # constitutive
    θ = 0. # TODO
    A_q = ConstitutiveModels.material_tangent(
        physics.constitutive_model, props_el, state_old_q, state_new_q, dt, ∇u_q, θ
    )
    # turn into voigt notation
    K_q = extract_stiffness(physics.formulation, A_q)
    G_q = discrete_gradient(physics.formulation, ∇N_X)
    return JxW * G_q * (K_q * (G_q' * v_el))
end

@inline function FiniteElementContainers.stiffness_action!(
    Kv_el,
    physics::SolidMechanics, ref_fe, X_el, t, dt, props_el, state,
    u_el, u_el_old, v_el
)
    for q in 1:num_cell_quadrature_points(ref_fe)
        interps = map_interpolants(ref_fe, X_el, q)
        state_old_q, state_new_q = state_variables(state, q)
        (; ∇N_X, JxW) = interps
        ∇u_q = interpolate_field_gradients(physics, interps, u_el)

        # kinematics
        ∇u_q = modify_field_gradients(physics.formulation, ∇u_q)

        # constitutive
        θ = 0.0 # TODO
        A_q = ConstitutiveModels.material_tangent(
            physics.constitutive_model, props_el, state_old_q, state_new_q, dt, ∇u_q, θ
        )
        Kv_el += gradients_and_gradients_contribution(physics.formulation, ∇N_X, JxW * A_q) * v_el
    end
    return nothing
end
