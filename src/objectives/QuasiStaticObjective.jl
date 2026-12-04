mutable struct QuasiStaticObjective{RT, RV, A, NF} <: AbstractSolidMechanicsObjective{RT, RV, A}
    assembler::A
    #
    external_energy::RT
    internal_energy::RT
    external_force::H1Field{RT, RV, NF}
    internal_force::H1Field{RT, RV, NF}
    solution_old::H1Field{RT, RV, NF}
    #
    timer::TimerOutput
end

function QuasiStaticObjective(assembler)
    RT = eltype(assembler.constraint_storage)
    external_energy = zero(RT)
    internal_energy = zero(RT)
    external_force = create_field(assembler)
    internal_force = create_field(assembler)
    solution_old = create_field(assembler)

    timer = TimerOutput()

    return QuasiStaticObjective(
        assembler,
        external_energy, internal_energy,
        external_force, internal_force,
        solution_old,
        timer
    )
end

# objective hooks
function FES.gradient(o::QuasiStaticObjective, u, p)
    FEC.assemble_vector!(assembler(o), residual!, u, p)
    o.internal_force .= assembler(o).residual_storage
    FEC.assemble_vector_neumann_bc!(assembler(o), u, p) # for tractions
    FEC.assemble_vector_source!(assembler(o), u, p)     # for body forces
    o.external_force .= assembler(o).residual_storage .- o.internal_force
    return residual(assembler(o))
end

function FES.hessian(o::QuasiStaticObjective, u, p)
    FEC.assemble_stiffness!(assembler(o), stiffness!, u, p)
    return FEC.stiffness(assembler(o))
end

function hessian_symmetric(o::QuasiStaticObjective, u, p)
    H = hessian(o, u, p)
    return H |> Symmetric
end

function FES.hvp(o::QuasiStaticObjective, u, v, p)
    asm = assembler(o)
    FEC.assemble_matrix_action!(asm, stiffness_action!, u, v, p)
    return FEC.hvp(asm, v)
end

function FES.initialize!(::QuasiStaticObjective, u, p)
    p.times.time_current = zero(typeof(p.times.time_current))
    return nothing
end

function FES.mass_matrix(o::QuasiStaticObjective, u, p)
    FEC.assemble_mass!(assembler(o), mass!, u, p)
    M = FiniteElementContainers.mass(assembler(o))
    return M |> Symmetric
end

# NOTE I think this assumes o.external_force is already populated
function FES.value(o::QuasiStaticObjective, U, p)
    FEC.assemble_scalar!(assembler(o), energy, U, p)
    o.internal_energy = reduce(+, assembler(o).scalar_quadrature_storage)
    # TODO need an actual neumann energy method in FEContainers
    # fill!(o.external_energy, dot(o.external_force, U))
    o.external_energy = dot(o.external_force, p.field)
    return o.external_energy + o.internal_energy
end

function step!(solver, o::QuasiStaticObjective, u, p; verbose = true)
    FEC.update_time!(p)
    FEC.update_bc_values!(p, o.assembler)
    _step_begin_banner(o, p; verbose = verbose)
    solve!(solver, o, u, p)

    # update values at end of step
    gradient(o, u, p)
    value(o, u, p)

    # update old solution
    copyto!(o.solution_old, p.field)
    copyto!(p.state_old, p.state_new)

    _step_end_banner(o, p; verbose = verbose)
    return nothing
end

# logging hooks
function _step_end_banner(o::QuasiStaticObjective, p; verbose::Bool = true)
    if verbose
        @info "External energy        = $(o.external_energy)"
        @info "Internal energy        = $(o.internal_energy)"
        @info "Total energy           = $(o.external_energy + o.internal_energy)"
    end
end
