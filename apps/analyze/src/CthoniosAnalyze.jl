import FiniteElementContainers as FEC
import FiniteElementContainers.AppTools as AT
import FiniteElementContainers.InputFileParser as IP
using ConstitutiveModels
using Cthonios
using Exodus
using FiniteElementContainers
using YAML

const FORMULATIONS = Dict(
    "PlaneStrain"      => PlaneStrain(),
    "ThreeDimensional" => ThreeDimensional()
)
const MODELS = Dict(
    "Gent"       => Hyperelastic(Gent()),
    "NeoHookean" => Hyperelastic(NeoHookean())
)
const PRECONDITIONERS = Dict(
    "amg"      => AMGPreconditioner,
    "cholesky" => CholeskyPreconditioner,
    "jacobi"   => JacobiPreconditioner,
    "lldl"     => LLDLPreconditioner,
    "none"     => NoPreconditioner
)
const PREDICTORS = Dict(
    "none"    => NoPredictor,
    "tangent" => TangentPredictor
)

function FEC.InputFileParser._parse_yaml_file(input_file::String)
    return YAML.load_file(input_file, YAML.StaticConstructor())
end

function _lookup(options, name, what)
    haskey(options, name) && return options[name]
    error("Unknown $what \"$name\", expected one of $(join(sort!(collect(keys(options))), ", "))")
end

_block(settings, key) = get(settings, key, Dict{String, Any}())

function _setup_physics(sim)
    parser = sim.input_settings.parser
    materials = IP.get_nested_block(parser, "materials")
    settings = IP.get_nested_block(parser, "physics")
    formulation = _lookup(FORMULATIONS, settings["kinematics"], "kinematics")

    physics, props = Dict{String, Any}(), Dict{String, Any}()
    for (material, assignment) in settings["material assignment"]
        model = assignment["model"]
        for block in IP.get_string_array(assignment, "blocks", parser.input_style)
            haskey(physics, block) && error("Block $block has more than one material")
            physics[block] = SolidMechanics(formulation, _lookup(MODELS, model, "model"))
            props[block] = create_properties(physics[block], materials[material][model])
        end
    end
    names = Tuple(Symbol.(keys(physics)))
    return NamedTuple{names}(Tuple(values(physics))), props
end

function _setup(objective_type, sim)
    sim.input_settings.time.time === nothing && error("The input file has no \"time\" section")
    physics, props = _setup_physics(sim)
    asm = Cthonios.setup_assembler(objective_type, sim.mesh, physics)
    p = create_parameters(
        sim.mesh, asm, physics, props;
        dirichlet_bcs = sim.dbcs,
        neumann_bcs   = sim.nbcs,
        sources       = sim.srcs,
        times         = sim.input_settings.time.time
    )
    return objective_type(asm), create_unknowns(asm), p
end

function _quasistatic(sim, output_file)
    isempty(sim.ics) || error("quasistatic does not support initial conditions")
    objective, u, p = _setup(QuasiStaticObjective, sim)
    settings = _block(sim.input_settings.parser.data, "solver")
    nonlinear = _block(settings, "nonlinear solver")
    type = get(nonlinear, "type", "TrustRegionSolver")
    type == "TrustRegionSolver" || error("Unknown nonlinear solver \"$type\", expected TrustRegionSolver")
    kwargs = (Symbol(replace(k, " " => "_")) => v for (k, v) in nonlinear if k != "type")

    P = _lookup(
        PRECONDITIONERS,
        get(_block(settings, "preconditioner"), "type", "cholesky"), "preconditioner"
    )
    predictor = _lookup(
        PREDICTORS,
        get(_block(settings, "predictor"), "type", "tangent"), "predictor"
    )
    solver = ImplicitSolver(
        TrustRegionSolver(objective, u, p; kwargs...),
        P(objective, u, p),
        predictor(objective, u, p)
    )
    Cthonios.run!(solver, objective, u, p, sim.mesh, output_file)
end

function _explicit(sim, output_file)
    objective, u, p = _setup(ExplicitDynamicsObjective, sim)
    CFL = get(sim.input_settings.time.dict, "CFL", 0.1)
    vel_ics = InitialConditions(sim.mesh, Cthonios.assembler(objective).dof, sim.ics)
    solver = ExplicitSolver(objective, u, p)
    Cthonios.run!(
        solver, objective, u, p, sim.mesh, output_file;
        initialize_settings = (; CFL = CFL, vel_ics = vel_ics)
    )
end

function _eigen(sim, output_file)
    isempty(sim.ics) || error("eigen does not support initial conditions")
    objective, u, p = _setup(EigenObjective, sim)
    n_modes = get(_block(sim.input_settings.parser.data, "solver"), "number of modes", 10)
    solver = EigenSolver(objective, u, p, n_modes)
    Cthonios.run!(solver, objective, u, p, sim.mesh, output_file)
end

const ANALYSES = Dict(
    "eigen"       => _eigen,
    "explicit"    => _explicit,
    "quasistatic" => _quasistatic
)

function _help_message()
    println(
        """
        usage: cthonios <analysis> -d <dimension> -i <input file> -l <log file> [-o <output file>]

          <analysis>             $(join(sort!(collect(keys(ANALYSES))), ", "))
          -d, --dimension        2 or 3
          -i, --input-file       TOML or YAML file, paths in it are relative to the working directory
          -l, --log-file         file to log the input to
          -o, --output-file      Exodus file for the results, output.exo by default
          -h, --help             show this message"""
    )
end

function analyze(args::Vector{String})
    if isempty(args) || "-h" in args || "--help" in args
        _help_message()
        return nothing
    end
    run_analysis = _lookup(ANALYSES, first(args), "analysis")
    id = findfirst(in(("-d", "--dimension")), args)
    dimension = id === nothing || id == length(args) ? "" : args[id + 1]
    dimension in ("2", "3") || error("Set the dimension with -d 2 or -d 3")
    D = parse(Int, dimension)

    app = AT.App{D, D}(first(args))
    AT.add_cli_arg!(app, "--dimension"; short_name = "-d")
    AT.add_cli_arg!(app, "--output-file"; default = "output.exo", is_required = false, short_name = "-o")
    sim = AT.setup(app, args)
    try
        run_analysis(sim, AT.get_cli_arg(app, "--output-file"))
    finally
        close(sim.log_file)
    end
    return nothing
end

function @main(ARGS::Vector{String})
    analyze(ARGS)
    return 0
end
