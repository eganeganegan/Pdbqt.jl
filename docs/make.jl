using Documenter
using PDBQT

makedocs(
    sitename="PDBQT.jl",
    modules=[PDBQT],
    checkdocs=:exports,
    remotes=nothing,
    format=Documenter.HTML(
        prettyurls=get(ENV, "CI", "false") == "true",
        edit_link="main",
        repolink="https://github.com/eganeganegan/PDBQT.jl",
        canonical="https://eganeganegan.github.io/PDBQT.jl/",
    ),
    pages=[
        "Getting started" => "index.md",
        "API reference" => "api.md",
    ],
)
