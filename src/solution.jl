# Data types for the result of a simulation (a sequence of segments, one per visited mode) and their accessors.

"""
    Termination

The reason why a simulation stopped, one of

- `Termination.FinalTime` – the final time was reached,
- `Termination.Blocked` – the state was about to leave the invariant of the current mode, but no outgoing transition
  was enabled,
- `Termination.MaxJumps` – the maximum number of jumps was reached (possibly a sign of Zeno behavior).

The type of these values is `Termination.T`.
"""
module Termination
@enum T FinalTime Blocked MaxJumps
end

# The state given by the solution `sol` of an ODE at the time `t`. At the first and the last time of the solution, the
# saved states are returned rather than the interpolated ones: the interpolation may differ from them by rounding errors
# (relative to the magnitude of the state), and the last saved state is the one at which the integration stopped (e.g.
# when leaving the invariant), which must be used for the decision about the transitions.
function state_at(sol, t)
    t == sol.t[end] && return sol.u[end]
    t == sol.t[1] && return sol.u[1]
    return sol(t)
end

"""
    Segment

The continuous evolution of the state within a single mode, on the time interval `tspan = (t_start, t_stop)`.

# Fields
- `mode`: the mode (discrete state, location) of the automaton,
- `tspan`: the time interval spent in the mode,
- `sol`: the solution of the ODE returned by the solver (SciMLBase.jl). The solver may have integrated beyond `t_stop`
  (when the transition was taken earlier than necessary); only the part on `tspan` belongs to the segment,
- `input`: the input function `input(q, x, t)` given to `simulate`, or `nothing` if none was given.

Calling `segment(t)` evaluates the state at time `t` (using the interpolation provided by the solver), and
[`input_value`](@ref)`(segment, t)` the input.
"""
struct Segment{Q, T, S, I}
    mode::Q
    tspan::Tuple{T, T}
    sol::S
    input::I
end

Segment(mode, tspan, sol) = Segment(mode, tspan, sol, nothing)

function (segment::Segment)(t::Real)
    t_start, t_stop = segment.tspan
    t_start <= t <= t_stop || throw(DomainError(t, "The time is outside the time span $(segment.tspan) of the segment."))
    return state_at(segment.sol, t)
end

"""
    times(segment::Segment)

The time instants within the segment at which the solver computed the state, including the start and stop times.
"""
function times(segment::Segment)
    t_start, t_stop = segment.tspan
    return [t_start; filter(t -> t_start < t < t_stop, segment.sol.t); t_stop]
end

"""
    state_values(segment::Segment)

The states at the time instants given by [`times`](@ref).
"""
state_values(segment::Segment) = [state_at(segment.sol, t) for t in times(segment)]

"""
    input_value(segment::Segment, t)
    input_value(sol::HybridSolution, t)
    input_value(sol::HybridSolution, t, j)

The input at time `t` (within a segment, or in the solution after the last jump at `t`, or after exactly `j` jumps;
see [`HybridSolution`](@ref)), computed by the input function given to `simulate` from the mode, the state and the
time. A scalar input is returned as a vector with a single element.
"""
input_value(segment::Segment, t::Real) = input_of(segment, segment(t), t)

"""
    input_values(segment::Segment)

The inputs at the time instants given by [`times`](@ref).
"""
input_values(segment::Segment) = [input_of(segment, state_at(segment.sol, t), t) for t in times(segment)]

# The input in the mode of the segment for the state `x` at the time `t`.
function input_of(segment::Segment, x, t)
    isnothing(segment.input) && throw(ArgumentError("No input was given to the simulation."))
    return input_vector(segment.input(segment.mode, x, t))
end

Base.show(io::IO, segment::Segment) =
    print(io, "Segment in the mode $(segment.mode) on [$(segment.tspan[1]), $(segment.tspan[2])]")

"""
    Jump

A (discrete) transition of the automaton taken at a given time.

# Fields
- `time`: the time of the jump,
- `transition`: the transition (as defined by the automaton in HybridSystems.jl),
- `source`, `target`: the modes before and after the jump,
- `state_before`, `state_after`: the continuous states before and after applying the reset map,
- `event`: the name of the external event that triggered the transition, or `nothing` for an autonomous transition
  (see [`event_name`](@ref)).
"""
struct Jump{T, R, Q, X, E}
    time::T
    transition::R
    source::Q
    target::Q
    state_before::X
    state_after::X
    event::E
end

Jump(time, transition, source, target, state_before, state_after) =
    Jump(time, transition, source, target, state_before, state_after, nothing)

function Base.show(io::IO, jump::Jump)
    print(io, "Jump at t = $(jump.time) from the mode $(jump.source) to the mode $(jump.target): ",
          "$(jump.state_before) → $(jump.state_after)")
    isnothing(jump.event) || print(io, " (event $(repr(jump.event)))")
end

"""
    IgnoredEvent

An external event that triggered no transition, because no transition with this event leaves the current mode, or
because the guards of all of them were false at the time of the event (see [`ignored_events`](@ref)).

# Fields
- `time`: the time of the event,
- `event`: the name of the event,
- `mode`, `state`: the mode and the continuous state at the time of the event.
"""
struct IgnoredEvent{T, E, Q, X}
    time::T
    event::E
    mode::Q
    state::X
end

Base.show(io::IO, ignored::IgnoredEvent) =
    print(io, "Event $(repr(ignored.event)) at t = $(ignored.time) ignored in the mode $(ignored.mode) at the state ",
          "$(ignored.state)")

"""
    HybridSolution

A single execution (run) of a hybrid automaton, as returned by `simulate`: the segments of continuous evolution
(one per visited mode) interleaved with jumps, `segments[k]` → `jumps[k]` → `segments[k+1]`, the reason why the
simulation stopped (see [`Termination`](@ref)), and the external events that triggered no transition (see
[`IgnoredEvent`](@ref)).

# Evaluation
- `sol(t)` returns the state at time `t`. At a jump time, it is the state after the jump (after the last one if
  several jumps occur at the same time).
- `sol(t, j)` returns the state at the hybrid time `(t, j)`, that is, at time `t` after exactly `j` jumps.
- [`input_value`](@ref)`(sol, t)` and `input_value(sol, t, j)` return the input (if an input was given to `simulate`).

# Accessors
[`segments`](@ref), [`jumps`](@ref), [`termination`](@ref), [`ignored_events`](@ref), [`visited_modes`](@ref),
[`jump_times`](@ref), [`final_mode`](@ref), [`final_state`](@ref). Iterating over the solution iterates over its
segments.

# Plotting
`plot(sol; kwargs...)` (requires Plots.jl) plots the execution: each segment as a separate series, the jumps as dashed
gray lines connecting the states before and after the jump. Further executions can be added to the same plot by
`plot!`; the colors of the modes are then consistent. Keyword arguments:
- `variable=:state`: what to plot, the state (`:state`) or the input (`:input`, if an input was given to `simulate`),
- `idxs`: the components of the state (or of the input) to plot against time: an integer, or a vector of integers (by
  default all of them), or a tuple `(i, j)` for a phase portrait (the component `j` against the component `i`),
- `color_by`: `:mode` (a color for each mode) or `:component` (a color for each component of the state). By default
  `:mode` if a single component is plotted or for a phase portrait, otherwise `:component`,
- `mode_labels`: the names of the modes in the legend, `mode_labels[q]` for the mode `q` (e.g. a vector of strings for
  the modes `1, 2, …`, or a dictionary). By default `"mode q"`,
- `show_jumps=true`: whether to plot the jumps,
- `show_events=true`: whether to mark the external events (see [`simulate`](@ref)): each event name by its own marker
  shape, filled (black) for the events that triggered a jump (at the state before the jump), hollow (gray) for the
  ignored ones (see [`ignored_events`](@ref)),
- `plotdensity=1000`: the (approximate) number of points used to plot the whole execution (in addition to the time
  steps of the solver), evaluated by the interpolation provided by the solver.

All the other attributes of Plots.jl (e.g. `linewidth`, `xlabel`, `label`) can be used too.
"""
struct HybridSolution{SG <: Segment, J <: Jump, IE <: IgnoredEvent}
    segments::Vector{SG}
    jumps::Vector{J}
    termination::Termination.T
    ignored_events::Vector{IE}
    function HybridSolution(segments::Vector{SG}, jumps::Vector{J}, termination::Termination.T,
                            ignored_events::Vector{IE}=IgnoredEvent[]) where {SG, J, IE}
        length(segments) == length(jumps) + 1 ||
            throw(ArgumentError("The number of segments must be the number of jumps plus one."))
        issorted(ignored_events; by=ignored -> ignored.time) ||
            throw(ArgumentError("The ignored events must be sorted by time."))
        return new{SG, J, IE}(segments, jumps, termination, ignored_events)
    end
end

(sol::HybridSolution)(t::Real) = segment_at(sol, t)(t)
(sol::HybridSolution)(t::Real, j::Integer) = segment_at(sol, t, j)(t)
input_value(sol::HybridSolution, t::Real) = input_value(segment_at(sol, t), t)
input_value(sol::HybridSolution, t::Real, j::Integer) = input_value(segment_at(sol, t, j), t)

# The segment containing the time `t` (the last one if `t` is a jump time), or the one after exactly `j` jumps.
function segment_at(sol::HybridSolution, t)
    k = findlast(segment -> segment.tspan[1] <= t, sol.segments)
    (isnothing(k) || t > sol.segments[end].tspan[2]) &&
        throw(DomainError(t, "The time is outside the time span $(tspan(sol)) of the solution."))
    return sol.segments[k]
end

function segment_at(sol::HybridSolution, t, j)
    0 <= j <= length(sol.jumps) ||
        throw(DomainError(j, "The number of jumps must be between 0 and $(length(sol.jumps))."))
    return sol.segments[j + 1]
end

"""
    segments(sol::HybridSolution)

The segments of continuous evolution, one per visited mode (see [`Segment`](@ref)).
"""
segments(sol::HybridSolution) = sol.segments

"""
    jumps(sol::HybridSolution)

The jumps (discrete transitions) between the segments (see [`Jump`](@ref)).
"""
jumps(sol::HybridSolution) = sol.jumps

"""
    termination(sol::HybridSolution)

The reason why the simulation stopped (see [`Termination`](@ref)).
"""
termination(sol::HybridSolution) = sol.termination

"""
    ignored_events(sol::HybridSolution)

The external events that triggered no transition, in the order of their times (see [`IgnoredEvent`](@ref)). They are
ignored by the simulation, as by the physical system (a press of a button that does nothing), but recorded for
studying the execution.
"""
ignored_events(sol::HybridSolution) = sol.ignored_events

"""
    visited_modes(sol::HybridSolution)

The sequence of modes visited during the execution (a mode can appear more than once).
"""
visited_modes(sol::HybridSolution) = [segment.mode for segment in sol.segments]

"""
    jump_times(sol::HybridSolution)

The times at which the jumps occurred.
"""
jump_times(sol::HybridSolution) = [jump.time for jump in sol.jumps]

"""
    final_mode(sol::HybridSolution)

The mode at the end of the execution.
"""
final_mode(sol::HybridSolution) = last(sol.segments).mode

"""
    final_state(sol::HybridSolution)

The continuous state at the end of the execution.
"""
final_state(sol::HybridSolution) = (segment = last(sol.segments); segment(segment.tspan[2]))

"""
    tspan(sol::HybridSolution)

The time interval covered by the execution.
"""
tspan(sol::HybridSolution) = (first(sol.segments).tspan[1], last(sol.segments).tspan[2])

Base.length(sol::HybridSolution) = length(sol.segments)
Base.getindex(sol::HybridSolution, k) = sol.segments[k]
Base.firstindex(sol::HybridSolution) = firstindex(sol.segments)
Base.lastindex(sol::HybridSolution) = lastindex(sol.segments)
Base.iterate(sol::HybridSolution, k...) = iterate(sol.segments, k...)
Base.eltype(::Type{<:HybridSolution{SG}}) where {SG} = SG

function Base.show(io::IO, sol::HybridSolution)
    t_start, t_stop = tspan(sol)
    print(io, "HybridSolution on [$t_start, $t_stop]: $(length(sol.segments)) segment(s), ",
          "$(length(sol.jumps)) jump(s), ")
    isempty(sol.ignored_events) || print(io, "$(length(sol.ignored_events)) ignored event(s), ")
    print(io, "termination: $(sol.termination)")
end
