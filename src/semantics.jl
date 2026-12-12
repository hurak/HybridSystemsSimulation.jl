# Resolution of the nondeterminism of a hybrid automaton (its execution semantics), given by two independent choices
# that users pass to `simulate` as keyword arguments:
#
# - `transition_timing` (<: AbstractTransitionTiming): when to take a transition,
# - `transition_choice` (<: AbstractTransitionChoice): which transition to take if several are enabled.
#
# Internal interface (used by `simulate`):
#
# - `transition_time(timing, windows, forced)` returns the time at which a transition is taken, or `nothing` if the
#   automaton stays in the current mode. Here `windows` is a sorted vector of disjoint time intervals `(a, b)` (possibly
#   degenerate, `a == b`) within the current segment during which some outgoing transition is enabled, and `forced`
#   tells whether the state is about to leave the invariant at the end of the segment (if not, the final time of the
#   simulation was reached and staying in the mode is an option).
# - `choose_transition(choice, enabled)` returns one of the transitions in the (nonempty) vector `enabled`, which is
#   sorted by the labels of the transitions (see `enabled_transitions`).

# ---------------------------------------------------------------------------------------------------------------------
# When to take a transition
# ---------------------------------------------------------------------------------------------------------------------

"""
    AbstractTransitionTiming

Supertype of the rules deciding *when* a transition is taken, passed to `simulate` as `transition_timing`:
[`Earliest`](@ref), [`Latest`](@ref), [`RandomTime`](@ref).
"""
abstract type AbstractTransitionTiming end

"""
    Earliest()

Take a transition as soon as one is enabled (urgent, or eager, semantics, as in Stateflow).
"""
struct Earliest <: AbstractTransitionTiming end

"""
    Latest()

Take a transition as late as possible: stay in the mode as long as the invariant allows, and take a transition only
when the state is about to leave it (lazy semantics). If no transition is enabled at that moment, take it at the latest
time at which one was enabled.
"""
struct Latest <: AbstractTransitionTiming end

"""
    RandomTime(rng=Random.default_rng(); stay_probability=0.5)

Take a transition at a time chosen at random (uniformly) from the times at which some transition is enabled. If all
these times are isolated instants, one of them is chosen at random (uniformly).

If the final time of the simulation is reached before the state is forced to leave the invariant, staying in the mode
is a valid option too; it is chosen with the probability `stay_probability`.
"""
struct RandomTime{R <: AbstractRNG} <: AbstractTransitionTiming
    rng::R
    stay_probability::Float64
    function RandomTime(rng::R=Random.default_rng(); stay_probability::Real=0.5) where {R <: AbstractRNG}
        0 <= stay_probability <= 1 ||
            throw(ArgumentError("The probability of staying must be in [0, 1], got $stay_probability."))
        return new{R}(rng, stay_probability)
    end
end

transition_time(::Earliest, windows, _) = isempty(windows) ? nothing : first(first(windows))

transition_time(::Latest, windows, forced) = (isempty(windows) || !forced) ? nothing : last(last(windows))

function transition_time(timing::RandomTime, windows, forced)
    isempty(windows) && return nothing
    !forced && rand(timing.rng) < timing.stay_probability && return nothing
    total = sum(b - a for (a, b) in windows)
    total > 0 || return first(rand(timing.rng, windows))     # Only isolated instants: pick one of them.
    s = rand(timing.rng) * total                              # Uniform sample from the union of the windows.
    for (a, b) in windows
        s <= b - a && return a + s
        s -= b - a
    end
    return last(last(windows))                                # Only reachable due to rounding.
end

# ---------------------------------------------------------------------------------------------------------------------
# Which transition to take
# ---------------------------------------------------------------------------------------------------------------------

"""
    AbstractTransitionChoice

Supertype of the rules deciding *which* transition is taken if several are enabled at the same time, passed to
`simulate` as `transition_choice`: [`FirstTransition`](@ref), [`RandomTransition`](@ref).
"""
abstract type AbstractTransitionChoice end

"""
    FirstTransition()

Take the enabled transition with the lowest label (the symbol given to `add_transition!` in HybridSystems.jl). The
labels thus act as priorities (a lower label means a higher priority), which makes the choice deterministic.
"""
struct FirstTransition <: AbstractTransitionChoice end

"""
    RandomTransition(rng=Random.default_rng())

Take one of the enabled transitions chosen at random (uniformly).
"""
struct RandomTransition{R <: AbstractRNG} <: AbstractTransitionChoice
    rng::R
end
RandomTransition() = RandomTransition(Random.default_rng())

choose_transition(::FirstTransition, enabled) = first(enabled)
choose_transition(choice::RandomTransition, enabled) = rand(choice.rng, enabled)
