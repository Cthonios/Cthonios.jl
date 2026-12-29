# currently uses central difference method

"""
$(TYPEDEF)
Central difference dynamics with a diagonal mass matrix. `initialize!` requires a `CFL`
number and accepts `displ_ics` and `vel_ics`.
$(TYPEDFIELDS)
"""
mutable struct ExplicitDynamicsObjective{RT, RV, A} <: AbstractSolidMechanicsObjective{RT, RV, A}
    assembler::A
    #
    γ::RT
    CFL::RT
    #
    external_energy::RT
    internal_energy::RT
    kinetic_energy::RT
    v::RV
    a::RV
    R_eff::RV
    lumped_mass::RV
    #
    value_scratch::RV
    #
    step_number::Int
    #
    timer::TimerOutput
end

function ExplicitDynamicsObjective(assembler)
    RT = eltype(assembler.constraint_storage)

    external_energy = zero(RT)
    internal_energy = zero(RT)
    kinetic_energy = zero(RT)

    v = create_unknowns(assembler)
    a = create_unknowns(assembler)
    R_eff = create_unknowns(assembler)
    lumped_mass = create_unknowns(assembler)
    value_scratch = create_unknowns(assembler)
    timer = TimerOutput()

    return ExplicitDynamicsObjective(
        assembler,
        0.5, 0.0,
        external_energy, internal_energy, kinetic_energy,
        v, a,
        R_eff, lumped_mass,
        value_scratch,
        0, timer
    )
end

function default_output_settings(::ExplicitDynamicsObjective)
    return OutputSettings(; 
        acceleration = true, velocity = true,
        output_exodus_every = 100
    )
end

function FES.initialize!(
    o::ExplicitDynamicsObjective, u, p;
    CFL = nothing,
    displ_ics = nothing,
    vel_ics = nothing
)
    if CFL === nothing
        println("You need to specify a CFL number")
        @assert false
    end
    o.CFL = CFL
    _resize_unknowns!(u, o.v, o.a, o.R_eff, o.lumped_mass, o.value_scratch)

    # fill!(p.times.time_current, zero(eltype(p.times.time_current)))
    p.times.time_current = zero(p.times.time_current)
    Δt = _compute_stable_dt(assembler(o), p, o.CFL)
    p.times.Δt = Δt

    # setup lumped mass once
    FEC.assemble_lumped_mass!(assembler(o), FEC.lumped_mass, u, p)
    o.lumped_mass .= FEC.lumped_mass(assembler(o))
    if any(<=(0), o.lumped_mass)
        throw(ArgumentError(
            "The lumped mass is not positive. Explicit dynamics needs linear elements and a positive density"
        ))
    end

    # apply initial conditions 
    # TODO make this better in FEC
    if displ_ics !== nothing
        u_all = create_field(o)
        FEC.update_ic_values!(displ_ics, p.coords)
        FEC.update_field_ics!(u_all, displ_ics)
        FEC.extract_field_unknowns!(u, assembler(o).dof, u_all)
    end

    if vel_ics !== nothing
        v_all = create_field(o)
        FEC.update_ic_values!(vel_ics, p.coords)
        FEC.update_field_ics!(v_all, vel_ics)
        FEC.extract_field_unknowns!(o.v, assembler(o).dof, v_all)
    end

    # calculate mechanics stuff at beginning
    value(o, u, p)

    # calculate rhs
    rhs = -gradient(o, u, p)
    # TODO external force
    # external_force = create_field(o.assembler)
    # o.external_force .= external_force
    # o.inertial_force .= internal_force .- external_force
    # o.solution_rate_rate.data .= o.inertial_force.data ./ o.lumped_mass
    m = lumped_mass(o, u, p)
    o.a .= rhs ./ m
    return nothing
end

function step!(solver, o::ExplicitDynamicsObjective, u, p; verbose = true)
    @timeit o.timer "ExplicitDynamicsObjective - step!" begin
        FEC.update_time!(p)
        FEC.update_bc_values!(p, assembler(o))

        # unpack some stuff for convenience
        Δt = FEC.time_step(p)

        # predict
        @timeit o.timer "predict" begin
            @. u   += Δt * o.v + 0.5 * Δt^2 * o.a
            @. o.v += (one(o.γ) - o.γ) * Δt * o.a
        end

        # "solve"
        @timeit o.timer "solve" begin
            @timeit o.timer "gradient" begin
                R_eff = gradient(o, u, p)
            end
            m = lumped_mass(o, u, p)
            @timeit o.timer "solve" begin
                @. o.a = -(R_eff / m)
            end
        end

        # correct
        @timeit o.timer "correct" begin
            @. o.v += o.γ * Δt * o.a
        end

        # evaluate stuff at end of step
        value(o, u, p)
    end
    _step_log(o, p)
end

function FES.gradient(o::ExplicitDynamicsObjective, u, p)
    # o.inertial_force .= lumped_mass .* o.a
    FEC.assemble_vector!(assembler(o), residual!, u, p)
    # o.internal_force .= assembler(o).residual_storage
    FEC.assemble_vector_neumann_bc!(assembler(o), u, p)
    FEC.assemble_vector_source!(assembler(o), u, p)
    # o.external_force .= assembler(o).residual_storage .- o.internal_force
    return FEC.residual(assembler(o))
end

function FES.lumped_mass(o::ExplicitDynamicsObjective, u, p)
    return o.lumped_mass
end

function FES.value(o::ExplicitDynamicsObjective, u, p)
    # TODO external energy
    o.external_energy = zero(o.external_energy)
    FEC.assemble_scalar!(assembler(o), energy, u, p)
    o.internal_energy = sum(assembler(o).scalar_quadrature_storage)
    map!((m, v) -> 0.5 * m * v * v, o.value_scratch, o.lumped_mass, o.v)
    o.kinetic_energy = reduce(+, o.value_scratch)
    return o.external_energy + o.internal_energy + o.kinetic_energy
end

# copied from Carina.jl
function _compute_stable_dt(asm, p, CFL)
    fspace = FEC.function_space(asm.dof)
    stable_dts = L2Field(undef, Float64, 1, FEC.block_quadrature_sizes(fspace))
    fill!(stable_dts, 0.0)

    # Assemble per-element char lengths on device
    U_zeros = zeros(Float64, length(asm.dof.unknown_dofs))
    FEC.assemble_quadrature_quantity!(
        stable_dts, nothing, asm.dof,
        stable_time_step,
        U_zeros, p
    )
    stable_dt = reduce(min, stable_dts)
    return CFL * stable_dt
end

function _step_log(o::ExplicitDynamicsObjective, p)
    if o.step_number % 1000 == 0
        @info "Step      Current      Time        Internal    External    Kinetic"
        @info "Number    Time         Increment   Energy      Energy      Energy"
    end

    if o.step_number % 100 == 0
        str = @sprintf "%8d  %.4e   %.4e  %.4e  %.4e  %.4e" o.step_number p.times.time_current p.times.Δt[1] o.internal_energy[1] o.external_energy[1] o.kinetic_energy[1]
        @info str
    end

    o.step_number = o.step_number + 1
end
