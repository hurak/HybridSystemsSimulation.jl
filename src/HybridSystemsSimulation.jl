module HybridSystemsSimulation

using HybridSystems
using MathematicalSystems
using LazySets
using SciMLBase
using OrdinaryDiffEqTsit5: Tsit5
using LinearAlgebra
using Random
using RecipesBase

export simulate
export AbstractTransitionTiming, Earliest, Latest, RandomTime
export AbstractTransitionChoice, FirstTransition, RandomTransition

export event_name

export HybridSolution, Segment, Jump, IgnoredEvent, Termination
export segments, jumps, termination, ignored_events, visited_modes, jump_times, final_mode, final_state, tspan, times,
       state_values, input_value, input_values

include("semantics.jl")
include("sets.jl")
include("events.jl")
include("dynamics.jl")
include("solution.jl")
include("flow.jl")
include("enabledness.jl")
include("simulate.jl")
include("recipes.jl")

end
