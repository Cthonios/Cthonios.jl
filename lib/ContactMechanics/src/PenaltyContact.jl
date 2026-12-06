"""
$(TYPEDEF)
Frictionless penalty contact. The energy of a contact pair is

``\\Pi_c = \\int_{\\Gamma_b^0} \\frac{\\kappa}{2} \\langle -g \\rangle^2 \\, dA_0``

where ``g`` is the gap between a point of the secondary surface and its
closest point on the primary surface (negative in penetration), ``\\kappa``
is the penalty parameter and the integral is over the secondary surface in
the reference configuration.
$(TYPEDFIELDS)
"""
struct PenaltyContact{T <: Number} <: AbstractContactFormulation
    "penalty parameter (force / length^3 in 3D, force / length^2 per unit thickness in 2D)"
    penalty::T
end

"""
$(TYPEDSIGNATURES)
Contact energy per unit area as a function of the gap.
"""
@inline function energy_density(form::PenaltyContact, g)
    return ifelse(g < zero(g), 0.5 * form.penalty * g * g, zero(g))
end

"""
$(TYPEDSIGNATURES)
First and second derivatives of [`energy_density`](@ref) with respect to the
gap. Every contact formulation implements both functions.
"""
@inline function energy_density_derivatives(form::PenaltyContact, g)
    in_contact = g < zero(g)
    return ifelse(in_contact, form.penalty * g, zero(g)), ifelse(in_contact, one(g) * form.penalty, zero(g))
end

"""
$(TYPEDSIGNATURES)
Contact pressure (positive in compression) as a function of the gap.
"""
@inline function contact_pressure(form::PenaltyContact, g)
    return ifelse(g < zero(g), -form.penalty * g, zero(g))
end
