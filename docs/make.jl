using HybridSystemsSimulation
using Documenter

DocMeta.setdocmeta!(HybridSystemsSimulation, :DocTestSetup, :(using HybridSystemsSimulation); recursive=true)

makedocs(;
    modules=[HybridSystemsSimulation],
    authors="Zdeněk Hurák <hurak@fel.cvut.cz>",
    sitename="HybridSystemsSimulation.jl",
    format=Documenter.HTML(;
        canonical="https://hurak.github.io/HybridSystemsSimulation.jl",
        edit_link="main",
        assets=String[],
    ),
    pages=[
        "Home" => "index.md",
    ],
)

deploydocs(;
    repo="github.com/hurak/HybridSystemsSimulation.jl",
    devbranch="main",
)
