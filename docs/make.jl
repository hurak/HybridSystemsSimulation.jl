using HybridSystemsSimulation
using Documenter

ENV["GKSwstype"] = "100"        # Plots.jl (GR) without a display, e.g. on CI.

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
        "Getting started" => "getting_started.md",
        "Examples" => [
            "Thermostat" => "examples/thermostat.md",
            "Bouncing ball" => "examples/bouncing_ball.md",
        ],
        "Reference" => "reference.md",
    ],
)

deploydocs(;
    repo="github.com/hurak/HybridSystemsSimulation.jl",
    devbranch="main",
)
