# this one could be implemented more intelligently
function characteristic_element_length(
    x_el::SMatrix{1, N, T, N2},
    u_el::SMatrix{1, N, T, N2} = zero(u_el::SMatrix{1, N, T, N2})
) where {N, N2, T <: Number}
    x_cur = x_el + u_el
    ndim = 1
    nnpe = length(x_cur) ÷ ndim
    h2 = typemax(T)
    for i in 1:(nnpe - 1)
        xi = x_cur[(i - 1) * ndim + 1]
        for j in (i + 1):nnpe
            dx = x_cur[(j - 1) * ndim + 1] - xi
            h2 = min(h2, dx * dx)
        end
    end
    return sqrt(h2)
end

function characteristic_element_length(
    x_el::SMatrix{2, N, T, N2},
    u_el::SMatrix{2, N, T, N2} = zero(u_el::SMatrix{2, N, T, N2})
) where {N, N2, T <: Number}
    x_cur = x_el + u_el
    ndim = 2
    nnpe = length(x_cur) ÷ ndim
    h2 = typemax(T)
    for i in 1:(nnpe - 1)
        xi = x_cur[(i - 1) * ndim + 1]
        yi = x_cur[(i - 1) * ndim + 2]
        for j in (i + 1):nnpe
            dx = x_cur[(j - 1) * ndim + 1] - xi
            dy = x_cur[(j - 1) * ndim + 2] - yi
            h2 = min(h2, dx * dx + dy * dy)
        end
    end
    return sqrt(h2)
end

function characteristic_element_length(
    x_el::SMatrix{3, N, T, N2},
    u_el::SMatrix{3, N, T, N2} = zero(u_el::SMatrix{3, N, T, N2})
) where {N, N2, T <: Number}
    x_cur = x_el + u_el
    ndim = 3
    nnpe = length(x_cur) ÷ ndim
    h2 = typemax(T)
    for i in 1:(nnpe - 1)
        xi = x_cur[(i - 1) * ndim + 1]
        yi = x_cur[(i - 1) * ndim + 2]
        zi = x_cur[(i - 1) * ndim + 3]
        for j in (i + 1):nnpe
            dx = x_cur[(j - 1) * ndim + 1] - xi
            dy = x_cur[(j - 1) * ndim + 2] - yi
            dz = x_cur[(j - 1) * ndim + 3] - zi
            h2 = min(h2, dx * dx + dy * dy + dz * dz)
        end
    end
    return sqrt(h2)
end

# TODO hook this up to models
abstract type AbstractKinematics end

struct LinearKinematics
end

struct NonlinearKinematics
end

abstract type AbstractSolidMechanics{NF, NP, NS, FM, CM} <: AbstractPhysics{NF, NP, NS} end

function FiniteElementContainers.create_properties(physics::AbstractSolidMechanics, inputs)
    return ConstitutiveModels.initialize_props(physics.constitutive_model, inputs)
end

function FiniteElementContainers.create_initial_state(physics::AbstractSolidMechanics)
    return ConstitutiveModels.initialize_state(physics.constitutive_model)
end

function setup_function(fspace::FunctionSpace, ::AbstractSolidMechanics)
    return VectorFunction(fspace, "displ")
end

@inline function FiniteElementContainers.mass(
    physics::AbstractSolidMechanics,
    interps, x_el,
    t, dt,
    u_el, u_el_old,
    state_old_q, state_new_q,
    props_el,
)
    (; N, JxW) = map_interpolants(interps, x_el)
    ρ = props_el[1]
    N_vec = _field_interpolation(physics, N)
    return JxW * ρ * N_vec * N_vec'
end

# N ⊗ I, dofs are ordered node by node
@inline function _field_interpolation(
    ::AbstractSolidMechanics{NF}, N::SVector{NN, T}
) where {NF, NN, T}
    return SMatrix{NF * NN, NF, T, NF * NF * NN}(
        ntuple(Val(NF * NF * NN)) do i
            row, d = mod1(i, NF * NN), fld1(i, NF * NN)
            mod1(row, NF) == d ? N[fld1(row, NF)] : zero(T)
        end
    )
end

"""
Kernel of `FiniteElementContainers.assemble_lumped_mass!`, the row sums of `mass`.
"""
@inline function FiniteElementContainers.lumped_mass(
    physics::AbstractSolidMechanics{NF},
    interps, x_el,
    t, dt,
    u_el, u_el_old,
    state_old_q, state_new_q,
    props_el,
) where NF
    (; N, JxW) = map_interpolants(interps, x_el)
    ρ = props_el[1]
    return JxW * ρ * _field_interpolation(physics, N) * ones(SVector{NF, eltype(N)})
end

@inline function FiniteElementContainers.mass!(
    M_el,
    physics::AbstractSolidMechanics, ref_fe, X_el, t, dt, props_el, state,
    u_el, u_el_old
)
    ρ = props_el[1]
    for q in 1:num_cell_quadrature_points(ref_fe)
        interps = map_interpolants(ref_fe, X_el, q)
        (; N, JxW) = interps
        M_el += values_and_values_contribution(physics.formulation, N, JxW * ρ)
    end
    return nothing
end

@inline function FiniteElementContainers.mass_action(
    physics::AbstractSolidMechanics,
    interps, x_el,
    t, dt,
    u_el, u_el_old, v_el,
    state_old_q, state_new_q,
    props_el,
)
    (; N, JxW) = map_interpolants(interps, x_el)
    ρ = props_el[1]
    N_vec = _field_interpolation(physics, N)
    return JxW * ρ * N_vec * (N_vec' * v_el)
end

function setup_function(fspace::FunctionSpace, physics::AbstractPhysics)
    @assert false "setup_function needs to be implemented for $(typeof(physcs)). This method should return the functions necessary for this physics"
end

"""
Time a pressure wave needs to cross the element. Multiply it by a CFL number.
"""
@inline function stable_time_step(
    physics::AbstractSolidMechanics, interps, x_el, t, dt, u_el, u_el_old, state_old_q, state_new_q, props_el
)   
    N, D = size(interps.∇N_ξ)
    x_el = SMatrix{D, N, eltype(x_el), N * D}(x_el.data)
    u_el = SMatrix{D, N, eltype(u_el), N * D}(u_el.data)
    l = characteristic_element_length(x_el, u_el)
    ρ = props_el[1]
    M = p_wave_modulus(physics.constitutive_model, props_el)
    c_p = sqrt(M / ρ)
    return l / c_p
end
