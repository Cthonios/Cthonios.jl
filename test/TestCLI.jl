function _cli_input(; ics = "", solver = "", load = "0.1 * t")
    return """
    [mesh]
    dimension = 3
    "file path" = "cube.g"
    "file type" = "exodus"

    [functions.zero]
    type = "scalar expression"
    expression = "0.0"
    variables = ["x", "y", "z", "t"]

    [functions.load]
    type = "scalar expression"
    expression = "$load"
    variables = ["x", "y", "z", "t"]

    [functions.velocity]
    type = "scalar expression"
    expression = "1.0"
    variables = ["x", "y", "z"]

    [["boundary conditions".dirichlet]]
    function = "zero"
    "side sets" = ["ssy-"]
    variables = ["displ_x", "displ_y", "displ_z"]

    [["boundary conditions".dirichlet]]
    function = "load"
    "side sets" = ["ssy+"]
    variables = ["displ_y"]

    $ics

    [materials.rubber.NeoHookean]
    density = 1.0
    "Young's modulus" = 1.0
    "Poisson's ratio" = 0.3

    [physics]
    kinematics = "ThreeDimensional"

    [physics."material assignment".rubber]
    blocks = ["cube"]
    model = "NeoHookean"

    [time]
    "start time" = 0.0
    "end time" = 1.0
    "number of time steps" = 2

    $solver
    """
end

@testset "analyze app" begin
    root = dirname(dirname(@__FILE__))
    ics = """
    [["initial conditions"]]
    function = "velocity"
    blocks = ["cube"]
    variables = ["displ_z"]
    """
    solver = """
    [solver]
    "number of modes" = 3

    [solver.preconditioner]
    type = "amg"
    """
    mktempdir() do dir
        cp(root * "/examples/mechanics/cube/cube.g", dir * "/cube.g")
        write(dir * "/quasistatic.toml", _cli_input(; solver = solver))
        write(dir * "/eigen.toml", _cli_input(; solver = solver))
        write(dir * "/explicit.toml", _cli_input(; ics = ics))
        code = """
        using Pkg
        Pkg.instantiate()
        include("$root/apps/analyze/src/CthoniosAnalyze.jl")
        for name in ("quasistatic", "eigen", "explicit")
            analyze([name, "-d", "3", "-i", name * ".toml", "-l", name * ".log", "-o", name * ".exo"])
        end
        U = ExodusDatabase("quasistatic.exo", "r") do exo
            read_values(exo, NodalVariable, read_number_of_time_steps(exo), "displ_y")
        end
        @assert maximum(U) ≈ 0.1
        """
        cmd = addenv(
            `$(Base.julia_cmd()) --project=$root/apps/analyze -e $code`,
            "JULIA_LOAD_PATH" => nothing, "JULIA_PROJECT" => nothing
        )
        @test success(pipeline(Cmd(cmd; dir = dir); stdout = devnull, stderr = dir * "/err.log")) ||
            (println(read(dir * "/err.log", String)); false)
        @test all(name -> isfile(dir * "/$name.exo"), ("quasistatic", "eigen", "explicit"))
    end
end
