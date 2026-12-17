# External events: the event names of the transitions (stored in the extension field of the hybrid system), and the
# events given to the simulation (a timed word).
#
# The symbols of the transitions in HybridSystems.jl cannot hold the event names, because they index the reset maps
# (with the guards) and the switchings: transitions with the same event but different guards or resets need distinct
# symbols. The event names are hence assigned separately, by the vector `H.ext[:events]` indexed like `H.resetmaps`
# (by the symbols of the transitions), with `nothing` for the transitions driven by their guards only (autonomous).

"""
    event_name(H, transition)

The name of the event triggering the `transition` of the hybrid system `H`, or `nothing` if the transition is not
triggered by an event (it is autonomous, driven by its guard only).

The event names are given by the vector `H.ext[:events]`, indexed like the reset maps (by the symbols of the
transitions given to `add_transition!`), with `nothing` for the autonomous transitions. If `H.ext` has no entry
`:events`, all transitions are autonomous. For example, all four transitions of a button-controlled LED triggered by
pressing the button:

```julia
H = HybridSystem(automaton, modes, resets, switchings)
H.ext[:events] = [:press, :press, :press, :press]
```
"""
function event_name(H, transition)
    names = event_names(H)
    isnothing(names) && return nothing
    σ = symbol(H, transition)
    checkbounds(Bool, names, σ) || throw(ArgumentError("The event names H.ext[:events] have no entry for the " *
                                                       "transition with the symbol $σ."))
    return names[σ]
end

# The event names of the transitions, `H.ext[:events]`, or `nothing` if not given.
function event_names(H)
    names = get(H.ext, :events, nothing)
    isnothing(names) || names isa AbstractVector ||
        throw(ArgumentError("The event names H.ext[:events] must be a vector (indexed by the symbols of the " *
                            "transitions), got $(typeof(names))."))
    return names
end

# The outgoing transitions of the mode `q` that are autonomous (not triggered by an event), and those triggered by the
# event `event`.
autonomous_transitions(H, q) = [tr for tr in out_transitions(H, q) if isnothing(event_name(H, tr))]
event_transitions(H, q, event) = [tr for tr in out_transitions(H, q) if isequal(event_name(H, tr), event)]

# The names of the events triggering some transition of `H` (the alphabet of the events), in the order of the symbols.
function event_alphabet(H)
    names = event_names(H)
    isnothing(names) && return Any[]
    return unique(name for name in names if !isnothing(name))
end

# Check that the event names of `H` cover all transitions.
function check_event_names(H)
    names = event_names(H)
    isnothing(names) && return nothing
    for transition in transitions(H)
        event_name(H, transition)                         # throws if the transition has no entry
    end
    return nothing
end

"""
    timed_word(events)

The events given to the simulation as a timed word: a vector of pairs `(time, event)` sorted by time. The `events` may
be given as

- an iterable (e.g. a vector) of pairs `(time, event)` (tuples or `time => event`), sorted by time (the order of
  simultaneous events is kept, and gives the order in which they are processed),
- a named tuple with one vector of times per event, e.g. `(press=[1.0, 2.5], reset=[3.0])`, merged into a single
  sequence (simultaneous events are ordered as the fields of the named tuple),
- `nothing` (no events).

The times are converted to floating-point numbers.
"""
timed_word(::Nothing) = Tuple{Float64, Symbol}[]

function timed_word(events::NamedTuple)
    merged = [(t, name) for (name, times) in pairs(events) for t in times]
    return timed_word(sort!(merged; by=first))            # The default sorting algorithm is stable.
end

timed_word(::AbstractDict) =
    throw(ArgumentError("The events cannot be given as a dictionary, as the order of simultaneous events would be " *
                        "undefined; use a named tuple, e.g. (press=[1.0, 2.5], reset=[3.0])."))

function timed_word(events)
    word = map(collect(events)) do event
        (event isa Union{Tuple, Pair} && length(event) == 2) ||
            throw(ArgumentError("Each event must be a pair (time, event), got $event."))
        t, name = first(event), last(event)
        (t isa Real && isfinite(t)) ||
            throw(ArgumentError("The time of an event must be a finite real number, got $t."))
        isnothing(name) && throw(ArgumentError("The name of an event must not be nothing (at t = $t)."))
        (float(t), name)
    end
    issorted(word; by=first) || throw(ArgumentError("The events must be sorted by time."))
    return word
end

# Check that all the events of the timed word `word` trigger some transition of `H` (an unknown name is most likely a
# typo; a known event with no enabled transition at its time is ignored during the simulation, by design).
function check_events(H, word)
    isempty(word) && return nothing
    alphabet = event_alphabet(H)
    isempty(alphabet) && throw(ArgumentError("Events are given, but no transition of the hybrid system is triggered " *
                                             "by an event (set the event names by H.ext[:events])."))
    unknown = unique(name for (_, name) in word if !(name in alphabet))
    isempty(unknown) || throw(ArgumentError("Unknown event(s) $(join(repr.(unknown), ", ")); the events of the " *
                                            "hybrid system are $(join(repr.(alphabet), ", "))."))
    return nothing
end
