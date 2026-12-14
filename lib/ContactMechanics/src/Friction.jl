"""
$(TYPEDEF)
Supertype of isotropic friction models. A model is defined by a potential
``\\psi(r)`` of the slip distance ``r`` per unit normal force, through
[`friction_potential`](@ref) and [`friction_potential_derivatives`](@ref).
"""
abstract type AbstractFrictionModel end

"""
$(TYPEDEF)
Regularized Coulomb friction of OptimiSM (`optimism/contact/Friction.py`),

``\\psi(r) = \\mu \\begin{cases} r^2 / (2 s_{reg}) & r \\le s_{reg} \\\\ r - s_{reg} / 2 & r > s_{reg} \\end{cases}``

The friction force grows linearly with slip up to ``\\mu`` times the normal
force at the slip ``s_{reg}`` and is constant beyond it.
$(TYPEDFIELDS)
"""
struct CoulombFriction{T <: Number} <: AbstractFrictionModel
    coefficient::T
    slip_regularization::T

    function CoulombFriction(coefficient::Number, slip_regularization::Number)
        if !(coefficient >= 0)
            throw(ArgumentError("CoulombFriction needs a non-negative coefficient, got $coefficient"))
        end
        if !(slip_regularization > 0)
            throw(ArgumentError("CoulombFriction needs a positive slip_regularization, got $slip_regularization"))
        end
        μ, s = promote(coefficient, slip_regularization)
        return new{typeof(μ)}(μ, s)
    end
end

"""
$(TYPEDSIGNATURES)
Friction potential ``\\psi(r)`` per unit normal force at the slip distance `r`.
"""
@inline function friction_potential(model::CoulombFriction, r)
    s = model.slip_regularization
    return model.coefficient * ifelse(r <= s, r * r / (2 * s), r - s / 2)
end

"""
$(TYPEDSIGNATURES)
The pair ``\\alpha = \\psi'(r) / r`` and ``\\beta = \\alpha'(r) / r``, both
finite at ``r = 0``. The friction force per unit normal force is ``\\alpha``
times the slip vector.
"""
@inline function friction_potential_derivatives(model::CoulombFriction, r)
    μ, s = model.coefficient, model.slip_regularization
    r̂ = max(r, s)
    β = -μ / (r̂ * r̂ * r̂)
    return μ / r̂, ifelse(r <= s, zero(β), β)
end

# For a quadrature point x_q of the secondary surface the relative motion over
# a load step is
#
#   s = Σ_k N_k(ξ⁰) x_k - x_q - s⁰
#
# with ξ⁰ its projection onto the primary facet at the start of the step,
# which is frozen (see GapConstraint.jl), and s⁰ the tangential distance between the two points then.
# With n the current secondary normal, m = |m| n the area vector of the
# tangents J = ∂x/∂ξ and λ the frozen normal force the energy is
#
#   W = λ ψ(|τ|),   τ = (I - n nᵀ) s,   c = n ⋅ s
#
# and its derivatives with respect to s and J are
#
#   ∂W/∂s = λ α τ
#   ∂W/∂J = (∂m/∂J)ᵀ g_m,   g_m = -λ α c τ / |m|
#
# s and J are linear in the nodal coordinates, so the Hessian action is the
# directional derivative of these two along (δs, δJ).

# adjoint of the area vector: (∂m/∂J)ᵀ g, which is bilinear in J and g in 3D
@inline _area_vector_adjoint(::SMatrix{2, 1, T, 2}, g) where T = SMatrix{2, 1, T, 2}(-g[2], g[1])
@inline _area_vector_adjoint(J::SMatrix{3, 2, T, 6}, g) where T = hcat(cross(J[:, 2], g), cross(g, J[:, 1]))

@inline _area_vector_variation(::SMatrix{2, 1, T, 2}, δJ) where T = SVector{2, T}(δJ[2], -δJ[1])
@inline _area_vector_variation(J::SMatrix{3, 2, T, 6}, δJ) where T = cross(δJ[:, 1], J[:, 2]) + cross(J[:, 1], δJ[:, 2])

@inline _area_vector_adjoint_variation(J::SMatrix{2, 1, T, 2}, g, δJ, δg) where T = _area_vector_adjoint(J, δg)
@inline _area_vector_adjoint_variation(J::SMatrix{3, 2, T, 6}, g, δJ, δg) where T = _area_vector_adjoint(J, δg) + _area_vector_adjoint(δJ, g)

@inline function _tangential_slip(s, J)
    n, _ = normal_and_measure(J)
    return s - dot(n, s) * n
end

# (∂W/∂s, ∂W/∂J) for a unit normal force
@inline function _friction_gradient(model, s, J)
    n, l = normal_and_measure(J)
    c = dot(n, s)
    τ = s - c * n
    α, _ = friction_potential_derivatives(model, norm(τ))
    return α * τ, _area_vector_adjoint(J, (-α * c / l) * τ)
end

# directional derivative of `_friction_gradient` along (δs, δJ)
@inline function _friction_hessian_action(model, s, J, δs, δJ)
    n, l = normal_and_measure(J)
    c = dot(n, s)
    τ = s - c * n
    α, β = friction_potential_derivatives(model, norm(τ))

    δm = _area_vector_variation(J, δJ)
    δl = dot(n, δm)
    δn = (δm - δl * n) / l
    δc = dot(n, δs) + dot(s, δn)
    δτ = δs - δc * n - c * δn
    δα = β * dot(τ, δτ)

    f, δf = α * τ, δα * τ + α * δτ
    g_m = (-c / l) * f
    δg_m = (-c / l) * δf - ((δc - c * δl / l) / l) * f
    return δf, _area_vector_adjoint_variation(J, g_m, δJ, δg_m)
end

"""
$(TYPEDEF)
Start of step data of one secondary quadrature point: whether it had a closest
point on the primary surface, the facet and reference coordinates of that
point, which slip is measured from, and the tangential offset between the two
points.
$(TYPEDFIELDS)
"""
struct FrictionPoint{T, PD, ND}
    valid::Bool
    primary_facet::Int32
    ξ::SVector{PD, T}
    offset::SVector{ND, T}
end

"""
$(TYPEDEF)
Friction of one contact pair, the frozen data of the incremental potential

``\\Pi_f = \\sum_q \\lambda_q \\, \\psi(|\\tau_q|)``

of OptimiSM (`compute_friction_potential` in `optimism/contact/Contact.py`),
where ``\\tau_q`` is the slip of secondary quadrature point ``q`` since the
last [`update_friction_points!`](@ref) and ``\\lambda_q`` its normal force,
from [`update_normal_forces!`](@ref) or the multipliers of an augmented
Lagrangian. The start of the slip and the normal force are constants in the
derivatives of the potential, so the Hessian is symmetric.

It takes the place of the contact formulation in [`contact_energy`](@ref),
[`assemble_contact_vector!`](@ref), [`assemble_contact_matrix_action!`](@ref)
and [`contact_stiffness`](@ref), with the `ContactPairCache` it was made from.
$(TYPEDFIELDS)
"""
struct FrictionCache{
    M  <: AbstractFrictionModel,
    PM <: AbstractMatrix{<:FrictionPoint},
    RM <: AbstractMatrix{<:Number}
}
    model::M
    points::PM
    normal_forces::RM
    normal_forces_new::RM
end

"""
$(TYPEDSIGNATURES)
Friction cache for the contact pair of `cache`, with zero normal forces.
"""
function FrictionCache(model::AbstractFrictionModel, cache::ContactPairCache)
    backend = KA.get_backend(cache.contact_points)
    ND = spatial_dimension(cache)
    P = FrictionPoint{Float64, ND - 1, ND}
    points = KA.allocate(backend, P, _ndrange(cache))
    fill!(points, P(false, Int32(0), zero(SVector{ND - 1, Float64}), zero(SVector{ND, Float64})))
    return FrictionCache(
        model, points,
        KA.zeros(backend, Float64, _ndrange(cache)...),
        KA.zeros(backend, Float64, _ndrange(cache)...)
    )
end

function Base.show(io::IO, friction::FrictionCache)
    println(io, "FrictionCache:")
    println(io, "  Model  = $(friction.model)")
    println(io, "  Points = $(join(size(friction.points), " x "))")
end

const _FrictionCaches = AbstractVector{<:FrictionCache}
const _ContactPairCaches = AbstractVector{<:ContactPairCache}

# relative motion s (without the offset s⁰) and secondary tangents J, with the
# shape functions needed to map them back to the nodes
@inline function _friction_kinematics(
    basis_a::SurfaceBasis{PD, NNa}, basis_b::SurfaceBasis{PD, NNb},
    qpoints_b, facets_a, facets_b, a, ξa, q, b, X, U
) where {PD, NNa, NNb}
    ND = PD + 1
    ξq = _quadrature_point(qpoints_b, q, Val(PD))
    Na = shape_function_values(basis_a, ξa)
    Nb = shape_function_values(basis_b, ξq)
    ∇Nb = shape_function_gradients(basis_b, ξq)
    xa = facet_coordinates(facets_a, X, U, a, Val(ND), Val(NNa))
    xb = facet_coordinates(facets_b, X, U, b, Val(ND), Val(NNb))
    return xa * Na - xb * Nb, xb * ∇Nb, Na, Nb, ∇Nb
end

# Local node i of [secondary nodes; primary nodes]: its global node, and the
# weights w and ∇w that its displacement u adds to s and J as w u and u ∇wᵀ
@inline function _friction_node(basis_b::SurfaceBasis{PD}, facets_a, facets_b, a, b, Na, Nb, ∇Nb, i) where PD
    NB = num_surface_nodes(basis_b)
    if i <= NB
        return Int(facets_b[i, b]), -Nb[i], ∇Nb[i, :]
    else
        return Int(facets_a[i - NB, a]), Na[i - NB], zero(SVector{PD, eltype(∇Nb)})
    end
end

@inline _num_local_nodes(basis_a, basis_b) = num_surface_nodes(basis_a) + num_surface_nodes(basis_b)

###############################################################################
# Kernels
###############################################################################
@kernel function _friction_point_kernel!(
    friction_points, points, basis_a, basis_b, qpoints_b, facets_a, facets_b, X, U
)
    q, b = @index(Global, NTuple)
    p = points[q, b]
    P = eltype(friction_points)
    a = Int(p.primary_facet)
    if a > 0
        s, J, _, _, _ = _friction_kinematics(
            basis_a, basis_b, qpoints_b, facets_a, facets_b, a, p.ξ, q, b, X, U
        )
        friction_points[q, b] = P(true, p.primary_facet, p.ξ, _tangential_slip(s, J))
    else
        friction_points[q, b] = P(false, p.primary_facet, p.ξ, zero(friction_points[q, b].offset))
    end
end

@kernel function _normal_force_kernel!(normal_forces, form, points)
    q, b = @index(Global, NTuple)
    p = points[q, b]
    normal_forces[q, b] = ifelse(
        p.active, contact_pressure(form, p.gap) * p.JxW, zero(eltype(normal_forces))
    )
end

@kernel function _friction_energy_kernel!(
    E, model, points, λ, basis_a, basis_b, qpoints_b, facets_a, facets_b, X, U
)
    q, b = @index(Global, NTuple)
    p = points[q, b]
    if p.valid && λ[q, b] != 0
        s, J, _, _, _ = _friction_kinematics(
            basis_a, basis_b, qpoints_b, facets_a, facets_b, Int(p.primary_facet), p.ξ, q, b, X, U
        )
        E[q, b] = λ[q, b] * friction_potential(model, norm(_tangential_slip(s - p.offset, J)))
    end
end

@kernel function _friction_residual_kernel!(
    R, model, points, λ, basis_a, basis_b::SurfaceBasis{PD}, qpoints_b, facets_a, facets_b, X, U
) where PD
    q, b = @index(Global, NTuple)
    p = points[q, b]
    if p.valid && λ[q, b] != 0
        ND = PD + 1
        a = Int(p.primary_facet)
        s, J, Na, Nb, ∇Nb = _friction_kinematics(
            basis_a, basis_b, qpoints_b, facets_a, facets_b, a, p.ξ, q, b, X, U
        )
        g_s, g_J = _friction_gradient(model, s - p.offset, J)
        for i in 1:_num_local_nodes(basis_a, basis_b)
            n, w, ∇w = _friction_node(basis_b, facets_a, facets_b, a, b, Na, Nb, ∇Nb, i)
            r = λ[q, b] * (w * g_s + g_J * ∇w)
            for d in 1:ND
                Atomix.@atomic R[(n - 1) * ND + d] += r[d]
            end
        end
    end
end

@kernel function _friction_matrix_action_kernel!(
    Hv, model, points, λ, basis_a, basis_b::SurfaceBasis{PD}, qpoints_b, facets_a, facets_b, X, U, V
) where PD
    q, b = @index(Global, NTuple)
    p = points[q, b]
    if p.valid && λ[q, b] != 0
        ND = PD + 1
        a = Int(p.primary_facet)
        s, J, Na, Nb, ∇Nb = _friction_kinematics(
            basis_a, basis_b, qpoints_b, facets_a, facets_b, a, p.ξ, q, b, X, U
        )
        δs, δJ, _, _, _ = _friction_kinematics(
            basis_a, basis_b, qpoints_b, facets_a, facets_b, a, p.ξ, q, b, V, _Zeros()
        )
        h_s, h_J = _friction_hessian_action(model, s - p.offset, J, δs, δJ)
        for i in 1:_num_local_nodes(basis_a, basis_b)
            n, w, ∇w = _friction_node(basis_b, facets_a, facets_b, a, b, Na, Nb, ∇Nb, i)
            r = λ[q, b] * (w * h_s + h_J * ∇w)
            for d in 1:ND
                Atomix.@atomic Hv[(n - 1) * ND + d] += r[d]
            end
        end
    end
end

@kernel function _friction_stiffness_coo_kernel!(
    Is, Js, Vs, model, points, λ, basis_a, basis_b::SurfaceBasis{PD}, qpoints_b, facets_a, facets_b, X, U
) where PD
    q, b = @index(Global, NTuple)
    ND = PD + 1
    NN = _num_local_nodes(basis_a, basis_b)
    L = ND * NN
    offset = ((b - 1) * size(points, 1) + (q - 1)) * L * L
    p = points[q, b]
    if p.valid && λ[q, b] != 0
        a = Int(p.primary_facet)
        s, J, Na, Nb, ∇Nb = _friction_kinematics(
            basis_a, basis_b, qpoints_b, facets_a, facets_b, a, p.ξ, q, b, X, U
        )
        for j in 1:NN, dj in 1:ND
            nj, wj, ∇wj = _friction_node(basis_b, facets_a, facets_b, a, b, Na, Nb, ∇Nb, j)
            e = setindex(zero(s), one(eltype(s)), dj)
            h_s, h_J = _friction_hessian_action(model, s - p.offset, J, wj * e, e * ∇wj')
            col = (j - 1) * ND + dj
            for i in 1:NN
                ni, wi, ∇wi = _friction_node(basis_b, facets_a, facets_b, a, b, Na, Nb, ∇Nb, i)
                k = λ[q, b] * (wi * h_s + h_J * ∇wi)
                for di in 1:ND
                    entry = offset + (col - 1) * L + (i - 1) * ND + di
                    Is[entry] = (ni - 1) * ND + di
                    Js[entry] = (nj - 1) * ND + dj
                    Vs[entry] = k[di]
                end
            end
        end
    else
        for i in 1:L * L
            Is[offset + i] = 1
            Js[offset + i] = 1
            Vs[offset + i] = zero(eltype(Vs))
        end
    end
end

###############################################################################
# Host side API
###############################################################################
_friction_kernel_args(friction::FrictionCache, cache::ContactPairCache) =
    (friction.model, friction.points, friction.normal_forces, _light_kernel_args(cache)...)

"""
$(TYPEDSIGNATURES)
Measure slip from the configuration `X + U` from now on: freeze the closest
primary point of every secondary quadrature point there. Call this at the
start of a load step with the converged configuration of the last one, after
[`update_interactions!`](@ref) in that configuration. Points without a valid
projection have no friction until the next call.
"""
function update_friction_points!(friction::FrictionCache, cache::ContactPairCache, X, U)
    _check_fields(cache, X, U)
    num_facets(cache.side_b) == 0 && return nothing
    points = _update_gap_points!(cache, X, U)
    _friction_point_kernel!(KA.get_backend(U))(
        friction.points, points, _light_kernel_args(cache)..., X, U;
        ndrange = _ndrange(cache), workgroupsize = _workgroupsize(cache)
    )
    return nothing
end

function update_friction_points!(frictions::_FrictionCaches, caches::_ContactPairCaches, X, U)
    foreach((f, c) -> update_friction_points!(f, c, X, U), frictions, caches)
    return nothing
end

"""
$(TYPEDSIGNATURES)
Set the normal forces that scale friction to those of the contact formulation
`form` in the configuration `X + U`, unless they differ from the current ones
by at most `tolerance` relative to their norm. Returns whether they were left
as they are, i.e. whether the lagged normal forces have converged.
"""
function update_normal_forces!(
    friction::FrictionCache, form::AbstractContactFormulation, cache::ContactPairCache, X, U;
    tolerance::Real = 0.
)
    return update_normal_forces!([friction], form, [cache], X, U; tolerance = tolerance)
end

function update_normal_forces!(
    frictions::_FrictionCaches, form::AbstractContactFormulation, caches::_ContactPairCaches, X, U;
    tolerance::Real = 0.
)
    change, scale = 0., 0.
    for (friction, cache) in zip(frictions, caches)
        _check_fields(cache, X, U)
        num_facets(cache.side_b) == 0 && continue
        λ, λ_new = friction.normal_forces, friction.normal_forces_new
        _normal_forces!(λ_new, form, cache, X, U)
        change += mapreduce((x, y) -> abs2(x - y), +, λ_new, λ)
        scale += sum(abs2, λ_new)
    end
    sqrt(change) <= tolerance * sqrt(scale) && return true
    for friction in frictions
        copyto!(friction.normal_forces, friction.normal_forces_new)
    end
    return false
end

"""
$(TYPEDSIGNATURES)
Set the normal forces that scale friction to the multipliers `λ` of the gap
constraints, an array of size [`gap_dims`](@ref).
"""
function set_normal_forces!(friction::FrictionCache, ::GaussPointPairCache, λ)
    copyto!(friction.normal_forces, λ)
    return friction
end

function _normal_forces!(λ, form, cache::GaussPointPairCache, X, U)
    points = _update_contact_points!(cache, X, U)
    _normal_force_kernel!(KA.get_backend(U))(λ, form, points; ndrange = _ndrange(cache), workgroupsize = _workgroupsize(cache))
    return λ
end

function contact_energy(friction::FrictionCache, cache::ContactPairCache, X, U)
    _check_fields(cache, X, U)
    num_facets(cache.side_b) == 0 && return zero(eltype(U))
    backend = KA.get_backend(U)
    E = KA.zeros(backend, eltype(U), _ndrange(cache)...)
    _friction_energy_kernel!(backend)(
        E, _friction_kernel_args(friction, cache)..., X, U; ndrange = _ndrange(cache), workgroupsize = _workgroupsize(cache)
    )
    return sum(E)
end

function contact_energy(frictions::_FrictionCaches, caches::_ContactPairCaches, X, U)
    E = zero(eltype(U))
    for (friction, cache) in zip(frictions, caches)
        E += contact_energy(friction, cache, X, U)
    end
    return E
end

function assemble_contact_vector!(R, friction::FrictionCache, cache::ContactPairCache, X, U)
    _check_fields(cache, X, U)
    size(R) == size(U) || throw(DimensionMismatch("R and U have different sizes"))
    num_facets(cache.side_b) == 0 && return R
    _friction_residual_kernel!(KA.get_backend(U))(
        R.data, _friction_kernel_args(friction, cache)..., X, U; ndrange = _ndrange(cache), workgroupsize = _workgroupsize(cache)
    )
    return R
end

function assemble_contact_vector!(R, frictions::_FrictionCaches, caches::_ContactPairCaches, X, U)
    for (friction, cache) in zip(frictions, caches)
        assemble_contact_vector!(R, friction, cache, X, U)
    end
    return R
end

function assemble_contact_matrix_action!(Hv, friction::FrictionCache, cache::ContactPairCache, X, U, V)
    _check_fields(cache, X, U)
    size(V) == size(U) || throw(DimensionMismatch("V and U have different sizes"))
    size(Hv) == size(U) || throw(DimensionMismatch("Hv and U have different sizes"))
    num_facets(cache.side_b) == 0 && return Hv
    _friction_matrix_action_kernel!(KA.get_backend(U))(
        Hv.data, _friction_kernel_args(friction, cache)..., X, U, V.data; ndrange = _ndrange(cache), workgroupsize = _workgroupsize(cache)
    )
    return Hv
end

function assemble_contact_matrix_action!(
    Hv, frictions::_FrictionCaches, caches::_ContactPairCaches, X, U, V
)
    for (friction, cache) in zip(frictions, caches)
        assemble_contact_matrix_action!(Hv, friction, cache, X, U, V)
    end
    return Hv
end

function contact_stiffness_coo(friction::FrictionCache, cache::ContactPairCache, X, U)
    _check_fields(cache, X, U)
    Is, Js, Vs = _allocate_stiffness_coo(cache, U)
    num_facets(cache.side_b) == 0 && return Is, Js, Vs
    _friction_stiffness_coo_kernel!(KA.get_backend(U))(
        Is, Js, Vs, _friction_kernel_args(friction, cache)..., X, U; ndrange = _ndrange(cache), workgroupsize = _workgroupsize(cache)
    )
    return Is, Js, Vs
end

function contact_stiffness(friction::FrictionCache, cache::ContactPairCache, X, U)
    return contact_stiffness([friction], [cache], X, U)
end

function contact_stiffness(frictions::_FrictionCaches, caches::_ContactPairCaches, X, U)
    blocks = [contact_stiffness_coo(f, c, X, U) for (f, c) in zip(frictions, caches)]
    return _sparse_stiffness(blocks, U)
end
