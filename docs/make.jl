# Build the documentation with
#
#   julia --project=docs docs/make.jl
#
# Pass --draft to skip every code block, which takes seconds and is enough to
# check text and links. Figures are missing from a draft.
using Cthonios
using Documenter
using Literate

const DRAFT = "--draft" in ARGS
const EXAMPLES = ["hole_array", "column_buckle", "self_contact_frame", "phase_field_fracture"]
const GENERATED = joinpath(@__DIR__, "src", "generated")

rm(GENERATED; force = true, recursive = true)
for name in EXAMPLES
    Literate.markdown(
        joinpath(@__DIR__, "examples", "$name.jl"), GENERATED;
        documenter = true, credit = false
    )
end

makedocs(;
    modules = [
        Cthonios,
        Cthonios.ContactMechanics,
        Cthonios.FiniteElementPhysicsKernels,
        Cthonios.FiniteElementSolvers
    ],
    authors = "Craig M. Hamel <cmhamel32@gmail.com> and contributors",
    repo = Remotes.GitHub("Cthonios", "Cthonios.jl"),
    sitename = "Cthonios.jl",
    format = Documenter.HTML(;
        prettyurls = get(ENV, "CI", "false") == "true",
        canonical = "https://cthonios.github.io/Cthonios.jl",
        edit_link = "main",
        size_threshold = nothing
    ),
    pages = [
        "Home" => "index.md",
        "Getting started" => "getting_started.md",
        "Examples" => [
            "Hole array" => "generated/hole_array.md",
            "Column buckling" => "generated/column_buckle.md",
            "Self-contact" => "generated/self_contact_frame.md",
            "Phase field fracture" => "generated/phase_field_fracture.md"
        ],
        "Theory" => [
            "Mechanics as minimization" => "theory/minimization.md",
            "Contact" => "theory/contact.md",
            "Phase field fracture" => "theory/phase_field.md",
            "Dynamics and vibrations" => "theory/dynamics.md"
        ],
        "Manual" => [
            "Simulations" => "manual/simulations.md",
            "Objectives" => "manual/objectives.md",
            "Solvers" => "manual/solvers.md",
            "Contact" => "manual/contact.md"
        ],
        "API reference" => [
            "Cthonios" => "api/cthonios.md",
            "Solvers" => "api/solvers.md",
            "Physics" => "api/physics.md",
            "Contact" => "api/contact.md"
        ]
    ],
    checkdocs = :none,
    draft = DRAFT,
    warnonly = DRAFT
)

if !DRAFT
    deploydocs(; repo = "github.com/Cthonios/Cthonios.jl", devbranch = "main")
end
