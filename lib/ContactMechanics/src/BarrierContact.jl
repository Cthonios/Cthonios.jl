"""
$(TYPEDEF)
Frictionless barrier contact of OptimiSM (`optimism/contact/IntegralPenaltyContact.py`).
With the normalized gap ``\\hat g = 1 + g / \\delta`` the energy of a contact
pair is

``\\Pi_c = \\int_{\\Gamma_b^0} \\kappa \\left( \\frac{1}{\\hat g} + \\hat g - 2 \\right) dA_0 \\quad \\text{where } g < 0``

where ``\\delta`` is the largest overlap allowed. The energy and its slope
vanish at ``g = 0`` and the energy grows without bound as the overlap
approaches ``\\delta``; at or beyond it the energy is infinite, so a trust
region solver rejects any step that crosses the barrier. For small overlaps
it acts like [`PenaltyContact`](@ref) with penalty ``2 \\kappa / \\delta^2``.

OptimiSM integrates ``1 / \\hat g`` in closed form over each mortar segment
of a linear edge, which is where its logarithm comes from; here the energy
density is integrated with the quadrature rule of the secondary surface like
every other formulation. With ``\\kappa = 1`` the integrand matches OptimiSM.
$(TYPEDFIELDS)
"""
struct BarrierContact{T <: Number} <: AbstractContactFormulation
    "energy per unit area scale ``\\kappa``"
    stiffness::T
    "largest overlap allowed ``\\delta``"
    max_overlap::T

    function BarrierContact(stiffness::Number, max_overlap::Number)
        if !(max_overlap > 0)
            throw(ArgumentError("BarrierContact needs a positive max_overlap, got $max_overlap"))
        end
        κ, δ = promote(stiffness, max_overlap)
        return new{typeof(κ)}(κ, δ)
    end
end

@inline _normalized_gap(form::BarrierContact, g) = one(g) + g / form.max_overlap

@inline function energy_density(form::BarrierContact, g)
    ĝ = _normalized_gap(form, g)
    e = form.stiffness * (inv(ĝ) + ĝ - 2)
    e = ifelse(ĝ > zero(ĝ), e, oftype(e, Inf))
    return ifelse(g < zero(g), e, zero(e))
end

@inline function energy_density_derivatives(form::BarrierContact, g)
    δ = form.max_overlap
    ĝ = _normalized_gap(form, g)
    feasible = ĝ > zero(ĝ)
    de = form.stiffness / δ * (one(ĝ) - inv(ĝ * ĝ))
    d2e = 2 * form.stiffness / (δ * δ * ĝ * ĝ * ĝ)
    de = ifelse(feasible, de, oftype(de, -Inf))
    d2e = ifelse(feasible, d2e, oftype(d2e, Inf))
    in_contact = g < zero(g)
    return ifelse(in_contact, de, zero(de)), ifelse(in_contact, d2e, zero(d2e))
end

@inline contact_pressure(form::BarrierContact, g) = -first(energy_density_derivatives(form, g))
