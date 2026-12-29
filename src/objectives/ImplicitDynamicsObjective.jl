"""
$(TYPEDEF)
Newmark dynamics with the parameters ``\\beta`` and ``\\gamma``. `initialize!` accepts
`displ_ics` and `vel_ics`.
$(TYPEDFIELDS)
"""
mutable struct ImplicitDynamicsObjective{RT, RV, A} <: AbstractSolidMechanicsObjective{RT, RV, A}
    assembler::A
    #
    β::RT
    γ::RT
    α_hht::RT
    #
    external_energy::RT
    internal_energy::RT
    kinetic_energy::RT
    #
    v::RV
    a::RV
    u_prev::RV
    v_prev::RV
    a_prev::RV
    u_pred::RV
    du::RV
    R_eff::RV
    F_int_n::RV
    #
    hvp_scratch::RV
    #
    timer::TimerOutput
end

function ImplicitDynamicsObjective(
    assembler,
    β = 0.25, γ = 0.5, α_hht = 0.0
)
    RT = eltype(assembler.constraint_storage)

    external_energy = zero(RT)
    internal_energy = zero(RT)
    kinetic_energy = zero(RT)

    v = create_unknowns(assembler)
    a = create_unknowns(assembler)
    u_prev = create_unknowns(assembler)
    v_prev = create_unknowns(assembler)
    a_prev = create_unknowns(assembler)
    u_pred = create_unknowns(assembler)
    du = create_unknowns(assembler)
    R_eff = create_unknowns(assembler)
    F_int_n = create_unknowns(assembler)

    hvp_scratch = create_unknowns(assembler)

    timer = TimerOutput()

    return ImplicitDynamicsObjective(
        assembler,
        β, γ, α_hht,
        external_energy, internal_energy, kinetic_energy,
        v, a,
        u_prev, v_prev, a_prev,
        u_pred, du, R_eff, F_int_n,
        hvp_scratch,
        timer
    )
end

function default_output_settings(::ImplicitDynamicsObjective)
    return OutputSettings(; acceleration = true, velocity = true)
end

function FES.initialize!(
    o::ImplicitDynamicsObjective, u, p;
    displ_ics = nothing,
    vel_ics = nothing
)
    p.times.time_current = zero(p.times.time_current)
    _resize_unknowns!(
        u, o.v, o.a, o.u_prev, o.v_prev, o.a_prev, o.u_pred, o.du,
        o.R_eff, o.F_int_n, o.hvp_scratch
    )

    # apply initial conditions 
    # TODO make this better in FEC
    if displ_ics !== nothing
        u_all = create_field(o)
        FiniteElementContainers.update_ic_values!(displ_ics, p.coords)
        FiniteElementContainers.update_field_ics!(u_all, displ_ics)
        FiniteElementContainers.extract_field_unknowns!(u, assembler(o).dof, u_all)
    end

    if vel_ics !== nothing
        v_all = create_field(o)
        FEC.update_ic_values!(vel_ics, p.coords)
        FEC.update_field_ics!(v_all, vel_ics)
        FEC.extract_field_unknowns!(o.v, assembler(o).dof, v_all)
    end

    # setup mass matrix once
    FEC.assemble_mass!(assembler(o), mass!, u, p)
    M = FEC.mass(assembler(o))

    # rhs = -gradient(o, u, p)
    rhs = -_internal_force(o, u, p)
    a0, stats = Krylov.cg(M, rhs; atol = 0.0, rtol = 1e-12, verbose = 0)
    o.a .= a0
    return nothing
end

function step!(solver, o::ImplicitDynamicsObjective, u, p; verbose = true)
    FEC.update_time!(p)
    FEC.update_bc_values!(p, assembler(o))
    Δt = FEC.time_step(p)
    _step_begin_banner(o, p; verbose = verbose)

    # predict
    c_M = one(Δt) / (o.β * Δt * Δt)
    o.u_prev .= u
    o.v_prev .= o.v
    o.a_prev .= o.a
    @. u = o.u_prev + Δt * o.v_prev + Δt * Δt * (0.5 - o.β) * o.a_prev
    @. o.v = o.v_prev + Δt * (one(o.γ) - o.γ) * o.a_prev
    o.u_pred .= u
    fill!(o.du, zero(eltype(o.du)))

    # solve
    solve!(solver, o, u, p)

    # correct
    @. o.a = c_M * (u - o.u_pred)
    @. o.v += Δt * o.γ * o.a

    # update some values
    value(o, u, p)
    FEC.assemble_matrix_free_action!(assembler(o), mass_action, u, o.v, p)
    o.kinetic_energy = 0.5 * dot(o.v, FEC.hvp(assembler(o), o.v))

    _step_end_banner(o, p; verbose = verbose)
    return nothing
end

function FES.gradient(o::ImplicitDynamicsObjective, u, p)
    Δt = FEC.time_step(p)
    c_M = one(Δt) / (o.β * Δt * Δt)

    # get gradient
    R_int = _internal_force(o, u, p)

    # calculate du
    @. o.du = u - o.u_pred

    # need mass action
    FEC.assemble_matrix_free_action!(assembler(o), mass_action, u, o.du, p)
    M_du = FEC.hvp(assembler(o), o.du)
    @. o.R_eff = ((1 + o.α_hht) * R_int + c_M * M_du - o.α_hht * o.F_int_n)
    return o.R_eff
end

function FES.hessian(o::ImplicitDynamicsObjective, u, p; symmetric = false)
    # assumes assemble_mass! has already been called
    Δt = FEC.time_step(p)
    c_M = one(Δt) / (o.β * Δt * Δt)
    asm = assembler(o)
    FEC.assemble_stiffness!(asm, stiffness!, u, p)
    @. asm.stiffness_storage += c_M * asm.mass_storage

    if symmetric
        H = FEC.stiffness(asm) |> Symmetric
    else
        H = FEC.stiffness(asm)
    end
    return H
end

function FES.hvp(o::ImplicitDynamicsObjective, u, v, p)
    Δt = FEC.time_step(p)
    c_M = one(Δt) / (o.β * Δt * Δt)

    FEC.assemble_matrix_free_action!(assembler(o), FEC.stiffness_action, u, v, p)
    Kv = FEC.hvp(assembler(o), v)

    o.hvp_scratch .= Kv

    FEC.assemble_matrix_free_action!(assembler(o), mass_action, u, v, p)

    Mv = FEC.hvp(assembler(o), v)

    # (K + c_M M)v
    @. o.hvp_scratch += c_M * Mv

    return o.hvp_scratch
end

function FES.value(o::ImplicitDynamicsObjective, u, p)
    # TODO external energy
    o.external_energy = zero(o.external_energy)
    FEC.assemble_scalar!(assembler(o), energy, u, p)
    o.internal_energy = sum(assembler(o).scalar_quadrature_storage)
    @. o.du = u - o.u_pred
    FEC.assemble_matrix_free_action!(assembler(o), mass_action, u, o.du, p)
    Mdu = FEC.hvp(assembler(o), o.du)

    Δt = FEC.time_step(p)
    c_M = one(Δt) / (o.β * Δt * Δt)

    # potential of the inertia in the minimization, not the kinetic energy
    return o.external_energy + o.internal_energy + 0.5 * c_M * dot(o.du, Mdu)
end

# TODO change name to _external_and_internal_force
# because that's what it really is
function _internal_force(o::ImplicitDynamicsObjective, u, p)
    # o.inertial_force .= lumped_mass .* o.a
    FEC.assemble_vector!(assembler(o), residual!, u, p)
    # o.internal_force .= assembler(o).residual_storage
    FEC.assemble_vector_neumann_bc!(assembler(o), u, p)
    FEC.assemble_vector_source!(assembler(o), u, p)
    # o.external_force .= assembler(o).residual_storage .- o.internal_force
    return FEC.residual(assembler(o))
end

function _step_end_banner(o::ImplicitDynamicsObjective, p; verbose::Bool = true)
    if verbose
        @info "External energy        = $(o.external_energy)"
        @info "Internal energy        = $(o.internal_energy)"
        @info "Kinetic energy         = $(o.kinetic_energy)"
        @info "Total energy           = $(o.external_energy + o.internal_energy + o.kinetic_energy)"
    end
end
