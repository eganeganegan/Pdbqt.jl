using Documenter
using Pdbqt

makedocs(
    sitename="Pdbqt.jl",
    modules=[Pdbqt],
    checkdocs=:exports,
    remotes=nothing,
    format=Documenter.HTML(
        prettyurls=get(ENV, "CI", "false") == "true",
        edit_link="main",
        repolink="https://github.com/eganeganegan/Pdbqt.jl",
        canonical="https://eganeganegan.github.io/Pdbqt.jl/",
    ),
    pages=[
        "Getting started" => "index.md",
        "API reference" => "api.md",
    ],
)
