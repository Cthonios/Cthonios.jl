"""
    HeatConduction()

Heat conduction with a constant heat capacity and Fourier's law.
"""
struct HeatConduction <: AbstractPhysics{1, 3, 0}
    constitutive_model::ConstitutiveModels.Thermal
end

function HeatConduction()
    return HeatConduction(ConstitutiveModels.Thermal(
        ConstitutiveModels.SimpleHeatCapacity(),
        FouriersLaw()
    ))
end

function FiniteElementContainers.create_properties(physics::HeatConduction, inputs)
    return ConstitutiveModels.initialize_props(physics.constitutive_model, inputs)
end

function setup_function(fspace::FunctionSpace, ::HeatConduction)
    return ScalarFunction(fspace, "temperature")
end

@inline function FiniteElementContainers.residual!(
    R_el,
    physics::HeatConduction, ref_fe, X_el, t, dt, props_el, state,
    u_el, u_el_old
)
    ρ, θ_0, c, k = props_el
    for q in 1:num_cell_quadrature_points(ref_fe)
        interps = map_interpolants(ref_fe, X_el, q)
        (; N, ∇N_X, JxW) = interps
        u_q, ∇u_q = interpolate_field_values_and_gradients(physics, interps, u_el)
        u_q_old = interpolate_field_values(physics, interps, u_el_old)
        dudt = (u_q - u_q_old) / dt
        R_q = ρ * c * dudt * N' + k * ∇u_q * ∇N_X'
        R_el += JxW * R_q
    end
    return nothing
end

@inline function FiniteElementContainers.stiffness!(
    K_el,
    physics::HeatConduction, ref_fe, X_el, t, dt, props_el, state,
    u_el, u_el_old
)
    ρ, θ_0, c, k = props_el
    for q in 1:num_cell_quadrature_points(ref_fe)
        interps = map_interpolants(ref_fe, X_el, q)
        (; N, ∇N_X, JxW) = interps
        K_q = ρ * c * N * N' + k * ∇N_X * ∇N_X'
        K_el += JxW * K_q
    end
    return nothing
end
