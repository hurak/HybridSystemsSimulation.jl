<p align="left">
  <img src="docs/src/assets/logo.svg" alt="HybridSystemsSimulation.jl logo" width="300">
</p>

# HybridSystemsSimulation.jl

[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://hurak.github.io/HybridSystemsSimulation.jl/dev/)
[![Build Status](https://github.com/hurak/HybridSystemsSimulation.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/hurak/HybridSystemsSimulation.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/hurak/HybridSystemsSimulation.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/hurak/HybridSystemsSimulation.jl)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

Simulation of individual executions (runs) of hybrid automata defined using [HybridSystems.jl](https://github.com/blegat/HybridSystems.jl).

HybridSystems.jl provides the data structures for hybrid automata, with the dynamics and reset maps from [MathematicalSystems.jl](https://github.com/JuliaReach/MathematicalSystems.jl) and the invariant and guard sets from [LazySets.jl](https://github.com/JuliaReach/LazySets.jl). This package adds the simulation: from a given initial mode and continuous state, it computes the continuous evolution within the modes interleaved with the jumps between them.

## Features

- Accurate switching times: leaving an invariant is found by the event detection of the ODE solver, the times at which the guards hold by bisection on the interpolated solution (no fixed time step).
- Explicit resolution of nondeterminism (overlapping invariants and guards): when to take a transition (`Earliest`, `Latest`, `RandomTime`) and which one (`FirstTransition`, `RandomTransition`).
- Systems with inputs (e.g. control inputs), given by a single function `input(q, x, t)` of the mode, the state and the time.
- Transitions triggered by external events (e.g. pressing a button), given as a sequence of pairs `(time, event)`.
- Any ODE solver for SciMLBase.jl (`Tsit5` by default).
- Detection of blocking and Zeno behavior.
- Plot recipes for Plots.jl: time plots colored by mode, phase portraits, jumps.

## Installation

The package is not yet registered:

```julia
using Pkg
Pkg.add(url="https://github.com/hurak/HybridSystemsSimulation.jl")
```

## Example

A thermostat keeping the temperature between 16 and 20 °C:

```julia
using HybridSystemsSimulation
using HybridSystems, MathematicalSystems, LazySets, Plots

automaton = GraphAutomaton(2)                           # Modes: 1 = on, 2 = off
add_transition!(automaton, 1, 2, 1)                     # on -> off
add_transition!(automaton, 2, 1, 2)                     # off -> on

mode_on = @system(x' = -0.1*x + 5.0, x ∈ HalfSpace([1.0], 20.0), dim=1)    # invariant x ≤ 20
mode_off = @system(x' = -0.1*x, x ∈ HalfSpace([-1.0], -16.0), dim=1)       # invariant x ≥ 16
on2off = ConstrainedIdentityMap(1, HalfSpace([-1.0], -20.0))               # guard x ≥ 20
off2on = ConstrainedIdentityMap(1, HalfSpace([1.0], 16.0))                 # guard x ≤ 16
H = HybridSystem(automaton, [mode_on, mode_off], [on2off, off2on], [AutonomousSwitching()])

sol = simulate(H, 2, [22.0], 30.0)      # From the mode off at 22 °C, for 30 s
jump_times(sol)
plot(sol; xlabel="Time (s)", ylabel="Temperature (°C)")
```

More in the [documentation](https://hurak.github.io/HybridSystemsSimulation.jl/dev/), including the [examples](examples/) of a thermostat (also a nondeterministic one), a button-controlled LED, a water tank, a bouncing ball, a rimless wheel, switching between stable (unstable) modes giving an unstable (stable) automaton, a DC-DC boost converter, a hybrid controller swinging up a pendulum, and the heating and cooling of a room shared by two persons.

## Acknowledgement

This package was developed with the help of [Claude Code](https://claude.com/claude-code), an AI coding assistant by Anthropic. It was not a single "write me a package" request but a step-by-step collaboration: we proceeded file by file and feature by feature (the execution semantics, the sets, the flow with event detection, the enabling of transitions, the simulation loop, the plotting recipes, the examples and the documentation). The design decisions, such as the naming, the resolution of nondeterminism and the treatment of tolerances, were discussed before being implemented, and each step was reviewed, tested and committed before moving to the next one.

The concepts and most of the examples come from the graduate course Hybrid Systems (B3M35HYS/BE3M35HYS) at the Czech Technical University in Prague. Its lecture notes are available online at [hurak.github.io/hys](https://hurak.github.io/hys) (with the sources at [github.com/hurak/hys](https://github.com/hurak/hys)). The references to the literature on the topics covered here (hybrid automata, their execution semantics, the examples) are given in the Literature sections of the lecture notes, and are not repeated in the documentation of this package.
