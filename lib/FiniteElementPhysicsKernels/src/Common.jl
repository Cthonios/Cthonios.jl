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

# TODO fix this so its not hardcoded to 3D!
@inline function FiniteElementContainers.mass(
    physics::AbstractSolidMechanics,
    interps, x_el,
    t, dt,
    u_el, u_el_old,
    state_old_q, state_new_q,
    props_el,
)
    cell = map_interpolants(interps, x_el)
    (; N, JxW) = cell

    # Build element mass matrix in interleaved DOF ordering:
    #   M_el[3*(n-1)+d, 3*(m-1)+d'] = δ(d,d') * N[n] * N[m]
    # i.e. kron(N*N', I_3).  The FEC assembly infrastructure expects
    # rows/cols in the same interleaved order as discrete_gradient, so
    # "N_vec * N_vec'" with a block-ordered N_vec would be wrong.
    N_nodes = size(N, 1)
    NDOF    = 3 * N_nodes
    tup = zeros(SVector{NDOF * NDOF, eltype(N)})
    for n in 1:N_nodes
        for m in 1:N_nodes
            Nnm = N[n] * N[m]
            for d in 1:3
                r = 3 * (n - 1) + d
                c = 3 * (m - 1) + d
                linear_idx = r + NDOF * (c - 1)   # column-major flat index
                tup = setindex(tup, Nnm, linear_idx)
            end
        end
    end
    ρ = props_el[1]
    M_el = SMatrix{NDOF, NDOF, eltype(N), NDOF * NDOF}(tup.data)
    return JxW * ρ * M_el
end

@inline function FiniteElementContainers.mass!(
    storage, e,
    physics::AbstractSolidMechanics, t, dt, props_el, 
    state_old_q, state_new_q,
    conn, interps, x_el, u_el, u_el_old
)
    interps = map_interpolants(interps, x_el)
    (; X_q, N, ∇N_X, JxW) = interps

    ρ = props_el[1]

    scatter_with_values_and_values!(
      storage, physics.formulation, e, conn, N, JxW * ρ
    )
    return nothing
end

# TODO fix this so its not hardcoded to 3D!
@inline function FiniteElementContainers.mass_action(
    physics::AbstractSolidMechanics,
    interps, x_el,
    t, dt,
    u_el, u_el_old, v_el,
    state_old_q, state_new_q,
    props_el,
)
    cell = map_interpolants(interps, x_el)
    (; N, JxW) = cell
    ρ = props_el[1]
    # Correct M·v in interleaved DOF ordering:
    #   (M·v)[3*(n-1)+d] = N[n] * Σ_m N[m] * v_el[3*(m-1)+d]
    # i.e. per-direction dot products, NOT a single dot over all DOFs.
    N_nodes = size(N, 1)
    s1 = sum(N[m] * v_el[3 * (m - 1) + 1] for m in 1:N_nodes)
    s2 = sum(N[m] * v_el[3 * (m - 1) + 2] for m in 1:N_nodes)
    s3 = sum(N[m] * v_el[3 * (m - 1) + 3] for m in 1:N_nodes)
    tup = zeros(SVector{3 * N_nodes, eltype(v_el)})
    for n in 1:N_nodes
        k = 3 * (n - 1)
        tup = setindex(tup, N[n] * s1, k + 1)
        tup = setindex(tup, N[n] * s2, k + 2)
        tup = setindex(tup, N[n] * s3, k + 3)
    end
    return JxW * ρ * tup
end

function setup_function(fspace::FunctionSpace, physics::AbstractPhysics)
    @assert false "setup_function needs to be implemented for $(typeof(physcs)). This method should return the functions necessary for this physics"
end

# TODO don't hardcode CFL!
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
    CFL = 0.1
    stable_dt = CFL * l / c_p
    return stable_dt
end
