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
        assets=["assets/custom.css"],
    ),
    pages=[
        "Home" => "index.md",
        "Getting started" => "getting_started.md",
        "Examples" => [
            "Thermostat" => "examples/thermostat.md",
            "Button-controlled LED" => "examples/button_LED.md",
            "Water tank" => "examples/water_tank.md",
            "Bouncing ball" => "examples/bouncing_ball.md",
            "Rimless wheel" => "examples/rimless_wheel.md",
            "Switching between stable modes" => "examples/switching_stable_modes.md",
            "Switching between unstable modes" => "examples/switching_unstable_modes.md",
            "DC-DC boost converter" => "examples/boost_converter.md",
            "Pendulum swing-up" => "examples/pendulum_swingup.md",
            "Heating and cooling of a room" => "examples/heating_cooling.md",
        ],
        "Reference" => "reference.md",
    ],
)

deploydocs(;
    repo="github.com/hurak/HybridSystemsSimulation.jl",
    devbranch="main",
)
