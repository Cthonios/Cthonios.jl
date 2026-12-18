Base.@kwdef struct OutputSettings
    # nodal variables
    acceleration::Bool       = false
    displacement::Bool       = true
    temperature::Bool        = false
    velocity::Bool           = false
    # element/quadrature variables
    cauchy_stress::Bool      = false
    # global variables
    external_energy::Bool    = false
    internal_energy::Bool    = false
    kinetic_energy::Bool     = false
    # output frequency
    output_exodus_every::Int = 1
end

function default_output_settings(::AbstractObjective)
    return OutputSettings()
end

# TODO need a lot of work of element variables
function initialize_postprocessor(mesh, output_file, objective, output_settings)
    fspace = FEC.function_space(assembler(objective))
    pp = PostProcessor(mesh, output_file)

    try
        if output_settings.acceleration
            a = VectorFunction(fspace, "acceleration")
            FEC.add_function!(pp, a)
        end

        if output_settings.displacement
            FEC.add_function!(pp, assembler(objective).dof.var)
        end

        if output_settings.temperature
            theta = ScalarFunction(fspace, "temperature")
            FEC.add_function!(pp, theta)
        end

        if output_settings.velocity
            v = VectorFunction(fspace, "velocity")
            FEC.add_function!(pp, v)
        end

        if output_settings.cauchy_stress
            nq = maximum(first, FEC.block_quadrature_sizes(fspace))
            for ext in ("(XX)", "(XY)", "(XZ)", "(YY)", "(YZ)", "(ZZ)"), q in 1:nq
                push!(pp.element_names, "cauchy_stress_$(ext)_$q")
            end
        end
    catch e
        close(pp)
    end

    FEC.finalize_setup!(pp)
    return pp
end

function run!(
    solver, objective::AbstractObjective, u, p,
    mesh, output_file;
    initialize_settings = (;),
    output_settings = default_output_settings(objective),
    verbose::Bool = true
)
    pp = initialize_postprocessor(mesh, output_file, objective, output_settings)
    FES.initialize!(objective, u, p; initialize_settings...)
    time_end = p.times.time_end
    n = 2
    try
        # post-process first step in try block
        postprocess!(pp, output_settings, n, objective, u, p)
        while FEC.current_time(p.times) < time_end - 1e3 * eps(time_end)
            step!(solver, objective, u, p; verbose = verbose)
            if n % output_settings.output_exodus_every == 0
                postprocess!(pp, output_settings, n, objective, u, p)
            end
            n = n + 1
        end
    finally
        close(pp)
    end
    return nothing
end

abstract type AbstractSolidMechanicsObjective{RT, RV, A} <: AbstractObjective{RT, RV, A} end

function postprocess!(pp::PostProcessor, output_settings, n, objective::AbstractSolidMechanicsObjective, u, p)
    FEC.write_times(pp, n, FEC.current_time(p.times))
    dim = size(p.field, 1)
    if output_settings.acceleration
        FEC.write_field(pp, n, _vector_field_names("acceleration", dim), p.field)
    end
    if output_settings.displacement
        FEC.write_field(pp, n, names(assembler(objective).dof.var), p.field)
    end
    if output_settings.velocity
        FEC.write_field(pp, n, _vector_field_names("velocity", dim), p.field)
    end
    if output_settings.cauchy_stress
        _write_cauchy_stress!(pp, n, objective, u, p)
    end
end

# The state is already converged when output is written, so the stress is
# evaluated with Δt = 0, which returns it without a further state increment.
@inline function _converged_cauchy_stress(model, props, Z_old, Z_new, dt, ∇u, θ)
    return symmetric(ConstitutiveModels.cauchy_stress(model, props, Z_old, Z_new, zero(dt), ∇u, θ))
end

@inline function _cauchy_stress_qoi(args...)
    return FiniteElementPhysicsKernels.general_material_qoi(_converged_cauchy_stress, args...)
end

function _write_cauchy_stress!(pp, n, objective, u, p)
    asm = assembler(objective)
    fspace = FEC.function_space(asm)
    ST = SymmetricTensor{2, 3, eltype(u), 6}
    storage = FEC.L2Field(undef, ST, 1, FEC.block_quadrature_sizes(fspace))
    FEC.assemble_quadrature_quantity!(
        storage, nothing, asm.dof, _cauchy_stress_qoi, u, p, FEC.AssembledStruct{ST}()
    )
    for (b, block_name) in enumerate(keys(p.physics))
        σ = FEC.block_view(storage, b)
        FEC.write_field(pp, n, String(block_name), "cauchy_stress", Matrix(σ[1, :, :]))
    end
    return nothing
end

function setup_assembler(
    ::Type{<:AbstractSolidMechanicsObjective}, mesh;
    use_inplace_methods::Bool = true
)
    fspace = FunctionSpace(mesh, H1Field, Lagrange)
    u = VectorFunction(fspace, "displ")
    dof = DofManager(u)
    assembler = SparseMatrixAssembler(dof; use_inplace_methods = use_inplace_methods)
    return assembler
end

# the fields come from the physics when it is not plain solid mechanics
setup_assembler(objective_type, mesh, physics) = setup_assembler(objective_type, mesh)

function setup_assembler(
    ::Type{<:AbstractSolidMechanicsObjective}, mesh,
    physics::NamedTuple{K, <:Tuple{Vararg{PhaseFieldSolidMechanics}}};
    use_inplace_methods::Bool = true
) where K
    fspace = FunctionSpace(mesh, H1Field, Lagrange)
    var = setup_function(fspace, first(values(physics)))
    dof = DofManager(var)
    return SparseMatrixAssembler(dof; use_inplace_methods = use_inplace_methods)
end

# function _setup_solid_mechanics_assembler(
#     mesh,
#     q_degree = 2,
#     use_condensed = false,
#     use_inplace_methods = true
# )
#     fspace = FunctionSpace(mesh, H1Field, Lagrange)
#     u = VectorFunction(fspace, "displ")
#     dof = DofManager(u; use_condensed = use_condensed)
#     assembler = SparseMatrixAssembler(dof; use_inplace_methods = use_inplace_methods)
#     return assembler
# end

# helpers
function _vector_field_names(base_name::String, dim::Int)
    if dim == 2
        field_names = map(x -> "$(base_name)_$x", ("x", "y"))
    elseif dim == 3
        field_names = map(x -> "$(base_name)_$x", ("x", "y", "z"))
    else
        @assert false
    end
    return field_names
end

# logging hooks
function _step_begin_banner(::AbstractObjective, p; verbose::Bool = true)
    if verbose
        time_curr = FEC.current_time(p.times)
        time_start = sum(p.times.time_start)
        time_end = sum(p.times.time_end)
        str = "\n" * repeat('=', 132) * "\n"
        str = str * "Start time       = $time_start\n"
        str = str * "Current time     = $time_curr\n"
        str = str * "End time         = $time_end\n"
        str = str * "Percent complete = $(time_curr / time_end * 100)%\n"
        str = str * repeat('=', 132) * "\n"
        @info str
    end
    return nothing
end

function _step_end_banner(::AbstractObjective, p; verbose::Bool = true)
end


# include("DesignObjective.jl")
include("EigenObjective.jl")
include("ExplicitDynamicsObjective.jl")
include("HeatConductionObjective.jl")
include("ImplicitDynamicsObjective.jl")
include("QuasiStaticObjective.jl")
include("ContactObjective.jl")
include("ConstrainedObjective.jl")
include("BoundConstrainedObjective.jl")
include("ContactConstraint.jl")
