```@meta
CurrentModule = HybridSystemsSimulation
```

# HybridSystemsSimulation.jl

HybridSystemsSimulation.jl simulates individual executions (runs) of hybrid automata defined using [HybridSystems.jl](https://github.com/blegat/HybridSystems.jl). Given an initial mode (discrete state) and an initial continuous state, it computes the response of the automaton: the continuous evolution within the modes interleaved with the jumps (discrete transitions) between them.

HybridSystems.jl provides the data structures for hybrid automata (with the dynamics in the modes and the reset maps given by [MathematicalSystems.jl](https://github.com/JuliaReach/MathematicalSystems.jl) and the invariant and guard sets by [LazySets.jl](https://github.com/JuliaReach/LazySets.jl)), but no simulation. This package adds it.

## Features

- **Simulation of single executions** from a given initial mode and continuous state by [`simulate`](@ref), with the result in the form of a [`HybridSolution`](@ref): the segments of continuous evolution and the jumps between them, which can be evaluated at any time `t` or hybrid time `(t, j)`.
- **Explicit resolution of nondeterminism.** If the invariant and guard sets overlap, the automaton can take a transition at various times, and possibly choose between several transitions. You decide when ([`Earliest`](@ref), [`Latest`](@ref), [`RandomTime`](@ref)) and which ([`FirstTransition`](@ref), [`RandomTransition`](@ref)).
- **Accurate switching times.** The times at which the state leaves an invariant are found by event detection of the ODE solver, the times at which the guards hold by bisection on the interpolated solution; there is no fixed time step to choose.
- **Any ODE solver** for [SciMLBase.jl](https://github.com/SciML/SciMLBase.jl) (from [OrdinaryDiffEq.jl](https://github.com/SciML/OrdinaryDiffEq.jl) and other packages) can be used; `Tsit5` is the default.
- **Detection of blocking and Zeno behavior**, reported as the reason of [`Termination`](@ref).
- **Inputs.** The systems in the modes (and the reset maps) can have inputs, given by a single function of the mode, the state and the time: a state feedback, an open-loop signal, or both.
- **External events.** Transitions triggered by events from the environment (such as pressing a button), given as a timed word, a sequence of pairs `(time, event)`; events that trigger no transition are ignored, but recorded.
- **Plotting** with [Plots.jl](https://github.com/JuliaPlots/Plots.jl): time plots colored by mode, phase portraits, jumps.

## Where to go next

- [Getting started](@ref) – how to define a hybrid automaton, simulate it, and work with the results.
- Examples – the [Thermostat](@ref) (deterministic and nondeterministic), the [Button-controlled LED](@ref) (external events), the [Water tank](@ref) (a mode change as a modelling choice), the [Bouncing ball](@ref) (resets, Zeno behavior), the [Rimless wheel](@ref) (nonlinear dynamics and reset, a state extended by a discrete variable), two examples on stability: [Switching between stable modes](@ref) (unstable) and [Switching between unstable modes](@ref) (stable), the [DC-DC boost converter](@ref) (three modes, two transitions from one mode, a timer in the state), a hybrid controller for the [Pendulum swing-up](@ref) (inputs), and the [Heating and cooling of a room](@ref) (an exogenous input, the semantics `Latest`, chattering).
- [Reference](@ref) – the documentation of all functions and types.
