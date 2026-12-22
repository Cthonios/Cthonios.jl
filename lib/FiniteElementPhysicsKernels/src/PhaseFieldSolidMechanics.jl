"""
    PhaseFieldSolidMechanics(formulation, model)

Displacement coupled to a phase field for fracture, with the fields
``(u_x, u_y, d)`` at each node, for a constitutive model with the
`ConstitutiveModels.AbstractPhaseFieldModel` interface. Only plane strain
is implemented. Both the in-place kernels, the default, and the kernels
returning element quantities, for `use_inplace_methods = false`, are defined.
"""
struct PhaseFieldSolidMechanics{NF, NP, NS, Form, Model} <: AbstractSolidMechanics{NF, NP, NS, Form, Model}
    formulation::Form
    constitutive_model::Model
end

function PhaseFieldSolidMechanics(
    formulation::PlaneStrain, model::ConstitutiveModels.AbstractPhaseFieldModel
)
    NF = num_dimensions(formulation) + 1
    NP = ConstitutiveModels.num_properties(model)
    NS = ConstitutiveModels.num_state_variables(model)
    return PhaseFieldSolidMechanics{NF, NP, NS, typeof(formulation), typeof(model)}(
        formulation, model
    )
end

function setup_function(fspace::FunctionSpace, ::PhaseFieldSolidMechanics)
    return GeneralFunction(VectorFunction(fspace, "displ"), ScalarFunction(fspace, "phase"))
end

# ∇u, d and ∇d at a quadrature point, padded to 3D
@inline function _phase_field_kinematics(
    physics::PhaseFieldSolidMechanics{3, NP, NS, <:PlaneStrain}, interps, u_el::SVector{NDPE, T}
) where {NP, NS, NDPE, T}
    U_q, ∇U_q = interpolate_field_values_and_gradients(physics, interps, u_el)
    ∇u_q = modify_field_gradients(
        physics.formulation,
        SMatrix{2, 2, T, 4}((∇U_q[1, 1], ∇U_q[2, 1], ∇U_q[1, 2], ∇U_q[2, 2]))
    )
    ∇d_q = Vec{3, T}((∇U_q[3, 1], ∇U_q[3, 2], zero(T)))
    return ∇u_q, U_q[3], ∇d_q
end

@inline function FiniteElementContainers.energy(
    physics::PhaseFieldSolidMechanics, interps, x_el, t, dt, u_el, u_el_old, state_old_q, state_new_q, props_el
)
    interps = map_interpolants(interps, x_el)
    ∇u_q, d_q, ∇d_q = _phase_field_kinematics(physics, interps, u_el)
    θ = 0.0 # TODO
    ψ_q = ConstitutiveModels.helmholtz_free_energy(
        physics.constitutive_model, props_el, state_old_q, state_new_q, dt, ∇u_q, θ, d_q, ∇d_q
    )
    return interps.JxW * ψ_q
end

# r_(a,i) = P_iJ ∂N_a/∂X_J,  r_(a,d) = f N_a + q_J ∂N_a/∂X_J
@inline function FiniteElementContainers.residual(
    physics::PhaseFieldSolidMechanics{3}, interps, x_el, t, dt, u_el::SVector{NDPE, T}, u_el_old, state_old_q, state_new_q, props_el
) where {NDPE, T}
    interps = map_interpolants(interps, x_el)
    (; N, ∇N_X, JxW) = interps
    ∇u_q, d_q, ∇d_q = _phase_field_kinematics(physics, interps, u_el)
    θ = 0.0 # TODO
    P, f, q = ConstitutiveModels.phase_field_gradients(
        physics.constitutive_model, props_el, state_old_q, state_new_q, dt, ∇u_q, θ, d_q, ∇d_q
    )
    vals = ntuple(Val(NDPE)) do k
        a, i = divrem(k - 1, 3) .+ 1
        if i < 3
            P[i, 1] * ∇N_X[a, 1] + P[i, 2] * ∇N_X[a, 2]
        else
            f * N[a] + q[1] * ∇N_X[a, 1] + q[2] * ∇N_X[a, 2]
        end
    end
    return JxW * SVector{NDPE, T}(vals)
end

# second variation of ψ in (∇u, d, ∇d) at the nodal dofs (a, i), (b, j)
@inline function FiniteElementContainers.stiffness(
    physics::PhaseFieldSolidMechanics{3}, interps, x_el, t, dt, u_el::SVector{NDPE, T}, u_el_old, state_old_q, state_new_q, props_el
) where {NDPE, T}
    interps = map_interpolants(interps, x_el)
    (; N, ∇N_X, JxW) = interps
    ∇u_q, d_q, ∇d_q = _phase_field_kinematics(physics, interps, u_el)
    θ = 0. # TODO
    A, B, c, h, G = ConstitutiveModels.phase_field_hessians(
        physics.constitutive_model, props_el, state_old_q, state_new_q, dt, ∇u_q, θ, d_q, ∇d_q
    )
    vals = ntuple(Val(NDPE * NDPE)) do m
        k, l = (m - 1) % NDPE + 1, (m - 1) ÷ NDPE + 1
        a, i = divrem(k - 1, 3) .+ 1
        b, j = divrem(l - 1, 3) .+ 1
        if i < 3 && j < 3
            s = zero(T)
            for J in 1:2, L in 1:2
                s += A[i, J, j, L] * ∇N_X[a, J] * ∇N_X[b, L]
            end
            s
        elseif i < 3
            (B[i, 1] * ∇N_X[a, 1] + B[i, 2] * ∇N_X[a, 2]) * N[b]
        elseif j < 3
            N[a] * (B[j, 1] * ∇N_X[b, 1] + B[j, 2] * ∇N_X[b, 2])
        else
            s = c * N[a] * N[b]
            for J in 1:2
                s += h[J] * (N[a] * ∇N_X[b, J] + ∇N_X[a, J] * N[b])
                for L in 1:2
                    s += G[J, L] * ∇N_X[a, J] * ∇N_X[b, L]
                end
            end
            s
        end
    end
    return JxW * SMatrix{NDPE, NDPE, T, NDPE * NDPE}(vals)
end

# the displacement takes dofs 1 and 2 and the phase field dof 3 of each node
@inline _phase_field_formulation(::PhaseFieldSolidMechanics{3, NP, NS, <:PlaneStrain}) where {NP, NS} =
    PlaneStrain{3}()

# r_(a,i) = P_iJ ∂N_a/∂X_J,  r_(a,d) = f N_a + q_J ∂N_a/∂X_J
@inline function FiniteElementContainers.residual!(
    R_el::ElementVector,
    physics::PhaseFieldSolidMechanics{3}, ref_fe, X_el, t, dt, props_el, state,
    u_el, u_el_old
)
    form = _phase_field_formulation(physics)
    for q in 1:num_cell_quadrature_points(ref_fe)
        interps = map_interpolants(ref_fe, X_el, q)
        state_old_q, state_new_q = state_variables(state, q)
        (; N, ∇N_X, JxW) = interps
        ∇u_q, d_q, ∇d_q = _phase_field_kinematics(physics, interps, u_el)
        θ = 0.0 # TODO
        P_q, f_q, q_q = ConstitutiveModels.phase_field_gradients(
            physics.constitutive_model, props_el, state_old_q, state_new_q, dt, ∇u_q, θ, d_q, ∇d_q
        )
        R_el += gradients_contribution(form, ∇N_X, JxW * P_q)
        R_el += values_contribution(form, N, JxW * f_q; dof_start = 3)
        R_el += gradients_contribution(form, ∇N_X, JxW * q_q; dof_start = 3)
    end
    return nothing
end

# second variation of ψ in (∇u, d, ∇d), block by block
@inline function FiniteElementContainers.stiffness!(
    K_el::ElementMatrix,
    physics::PhaseFieldSolidMechanics{3}, ref_fe, X_el, t, dt, props_el, state,
    u_el, u_el_old
)
    form = _phase_field_formulation(physics)
    for q in 1:num_cell_quadrature_points(ref_fe)
        interps = map_interpolants(ref_fe, X_el, q)
        state_old_q, state_new_q = state_variables(state, q)
        (; N, ∇N_X, JxW) = interps
        ∇u_q, d_q, ∇d_q = _phase_field_kinematics(physics, interps, u_el)
        θ = 0.0 # TODO
        A, B, c, h, G = ConstitutiveModels.phase_field_hessians(
            physics.constitutive_model, props_el, state_old_q, state_new_q, dt, ∇u_q, θ, d_q, ∇d_q
        )
        K_el += gradients_and_gradients_contribution(form, ∇N_X, JxW * A)
        K_el += gradients_and_values_contribution(form, ∇N_X, N, JxW * B; col_dof_start = 3)
        K_el += values_and_gradients_contribution(form, N, ∇N_X, JxW * B; row_dof_start = 3)
        K_el += values_and_values_contribution(form, N, JxW * c; row_dof_start = 3, col_dof_start = 3)
        K_el += gradients_and_values_contribution(form, ∇N_X, N, JxW * h; row_dof_start = 3, col_dof_start = 3)
        K_el += values_and_gradients_contribution(form, N, ∇N_X, JxW * h; row_dof_start = 3, col_dof_start = 3)
        K_el += gradients_and_gradients_contribution(form, ∇N_X, JxW * G; row_dof_start = 3, col_dof_start = 3)
    end
    return nothing
end

@inline function FiniteElementContainers.stiffness_action!(
    Kv_el::ElementVector,
    physics::PhaseFieldSolidMechanics{3}, ref_fe, X_el, t, dt, props_el, state,
    u_el, u_el_old, v_el
)
    form = _phase_field_formulation(physics)
    for q in 1:num_cell_quadrature_points(ref_fe)
        interps = map_interpolants(ref_fe, X_el, q)
        state_old_q, state_new_q = state_variables(state, q)
        (; N, ∇N_X, JxW) = interps
        ∇u_q, d_q, ∇d_q = _phase_field_kinematics(physics, interps, u_el)
        θ = 0.0 # TODO
        A, B, c, h, G = ConstitutiveModels.phase_field_hessians(
            physics.constitutive_model, props_el, state_old_q, state_new_q, dt, ∇u_q, θ, d_q, ∇d_q
        )
        Kv_el += gradients_and_gradients_contribution(form, ∇N_X, JxW * A) * v_el
        Kv_el += gradients_and_values_contribution(form, ∇N_X, N, JxW * B; col_dof_start = 3) * v_el
        Kv_el += values_and_gradients_contribution(form, N, ∇N_X, JxW * B; row_dof_start = 3) * v_el
        Kv_el += values_and_values_contribution(form, N, JxW * c; row_dof_start = 3, col_dof_start = 3) * v_el
        Kv_el += gradients_and_values_contribution(form, ∇N_X, N, JxW * h; row_dof_start = 3, col_dof_start = 3) * v_el
        Kv_el += values_and_gradients_contribution(form, N, ∇N_X, JxW * h; row_dof_start = 3, col_dof_start = 3) * v_el
        Kv_el += gradients_and_gradients_contribution(form, ∇N_X, JxW * G; row_dof_start = 3, col_dof_start = 3) * v_el
    end
    return nothing
end

# assemblers without in-place methods call the kernels named by the in-place
# methods with these signatures, and expect element quantities back
@inline function FiniteElementContainers.residual!(
    physics::PhaseFieldSolidMechanics, interps, x_el, t, dt, u_el, u_el_old, state_old_q, state_new_q, props_el
)
    return FiniteElementContainers.residual(
        physics, interps, x_el, t, dt, u_el, u_el_old, state_old_q, state_new_q, props_el
    )
end

@inline function FiniteElementContainers.stiffness!(
    physics::PhaseFieldSolidMechanics, interps, x_el, t, dt, u_el, u_el_old, state_old_q, state_new_q, props_el
)
    return FiniteElementContainers.stiffness(
        physics, interps, x_el, t, dt, u_el, u_el_old, state_old_q, state_new_q, props_el
    )
end

@inline function FiniteElementContainers.stiffness_action!(
    physics::PhaseFieldSolidMechanics, interps, x_el, t, dt, u_el, u_el_old, state_old_q, state_new_q, props_el
)
    return FiniteElementContainers.stiffness(
        physics, interps, x_el, t, dt, u_el, u_el_old, state_old_q, state_new_q, props_el
    )
end

@inline function FiniteElementContainers.stiffness_action(
    physics::PhaseFieldSolidMechanics, interps, x_el, t, dt, u_el, u_el_old, v_el, state_old_q, state_new_q, props_el
)
    K_el = FiniteElementContainers.stiffness(
        physics, interps, x_el, t, dt, u_el, u_el_old, state_old_q, state_new_q, props_el
    )
    return K_el * v_el
end
