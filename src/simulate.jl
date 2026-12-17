# The main simulation loop: flow within a mode, decide when and which transition to take, apply the reset map, repeat.

"""
    simulate(H, q0, x0, tspan; kwargs...)

Simulate a single execution (run) of the hybrid automaton `H` (a `HybridSystem` from HybridSystems.jl) from the initial
mode `q0` and the initial continuous state `x0`, on the time interval `tspan = (t_start, t_final)` (or `(0, tspan)` if
`tspan` is a number). Returns a [`HybridSolution`](@ref).

Within a mode, the state evolves according to the dynamics of the mode until the state is about to leave the
invariant of the mode, or until the final time. When and which transition is taken is decided by `transition_timing`
and `transition_choice`, which together resolve the nondeterminism of the automaton (its execution semantics).

# Inputs
If the systems in the modes (or the reset maps) have inputs (`ẋ = f(x, u)`), the input is given by a single function
`input(q, x, t)` of the mode `q`, the state `x` and the time `t` for the whole automaton. It covers a state feedback
(possibly different in each mode), an open-loop input signal `u(t)`, and their combinations. At a jump, a reset map
with inputs is applied to the state and the input `input(q, x, t)` in the source mode just before the jump. The input
is a vector (a scalar is converted to a vector with a single element). The input constraints of the systems (and of
the reset maps) are not enforced, but checked at the time steps of the solver (and at the jumps); a violation is
reported by a warning. A discontinuous input signal should be accompanied by the times of the discontinuities given
to the solver as `tstops` (or `d_discontinuities`), for the accuracy of the solution.

# Events
Transitions may be triggered by external events (e.g. pressing a button). The name of the event triggering a
transition is given by `H.ext[:events]` (see [`event_name`](@ref)), and the events by the keyword argument `events`, a
timed word: a vector of pairs `(time, event)` sorted by time, e.g. `[(1.0, :press), (2.5, :press)]`, or one vector of
times per event, e.g. `(press=[1.0, 2.5], reset=[3.0])`. At the time of an event, a transition triggered by it is taken
if its guard holds (if several do, `transition_choice` decides); `transition_timing` applies only to the autonomous
transitions. An event that triggers no transition (none with this event leaves the current mode, or their guards are
false) is ignored, but recorded in the solution (see [`ignored_events`](@ref)). Further rules:
- each event triggers at most one jump (a transition taken by an event does not trigger another one at the same time),
- simultaneous events are processed in their order in `events`, each in the mode current at that moment,
- if an autonomous transition and an event occur at the same time, the autonomous transition is taken first, and the
  event is processed in the mode it leads to,
- events before the initial time are not processed, nor are events at or after the final time (no transition is taken
  at the final time), and these are not recorded,
- the times of the events are given to the solver as stops (`tstops`), hence the states at these times are exact.

# Keyword arguments
- `input=nothing`: the input function `input(q, x, t)` (see above), needed only for systems with inputs,
- `events=nothing`: the external events (see above), needed only for transitions triggered by events,
- `transition_timing=Earliest()`: when to take a transition (see [`AbstractTransitionTiming`](@ref)),
- `transition_choice=FirstTransition()`: which transition to take if several are enabled
  (see [`AbstractTransitionChoice`](@ref)),
- `maxjumps=1000`: the maximum number of jumps,
- `tol=1e-8`: the tolerance of the membership in the (polyhedral) invariants and guards: a state outside such a set at
  the distance at most `tol⋅max(1, ‖x‖)` from its boundary is considered inside (absolute for small states, relative
  for large ones),
- `interp_points=10`: the number of sample points within each step of the ODE solver used to detect the times at which
  the transitions are enabled,
- `verbose=true`: whether to warn if the simulation is blocked or reaches `maxjumps`, or if the input violates the
  input constraints,
- `alg=Tsit5()`: the ODE solver (any solver for SciMLBase.jl),
- `abstol=1e-10`, `reltol=1e-10`, and any other keyword arguments: options of the ODE solver.

# Termination
The simulation stops (see [`Termination`](@ref))
- at the final time (no transition is taken at the final time itself),
- if it is blocked: the state is about to leave the invariant, but no outgoing transition is enabled,
- after `maxjumps` jumps (which may indicate Zeno behavior).

# Examples
```julia
sol = simulate(H, 1, [18.0], 30.0)                                     # deterministic, as soon as enabled
sol = simulate(H, 1, [18.0], 30.0; transition_timing=Latest())         # as late as possible
sol = simulate(H, 1, [18.0], 30.0; transition_timing=RandomTime(Xoshiro(1)), transition_choice=RandomTransition())
sol = simulate(H, 1, [0.0, 0.0], 10.0; input=(q, x, t) -> q == 1 ? -x[1] : sin(t))   # with inputs
sol = simulate(H, 1, [0.0], 10.0; events=[(1.0, :press), (2.5, :press), (6.0, :press)])     # with events
```
"""
function simulate(H, q0, x0, tspan; input=nothing, events=nothing,
                  transition_timing::AbstractTransitionTiming=Earliest(), transition_choice::AbstractTransitionChoice=FirstTransition(), maxjumps::Integer=1000, tol=1e-8,
                  interp_points::Integer=10, verbose::Bool=true, alg=Tsit5(), abstol=1e-10, reltol=1e-10,
                  solver_kwargs...)
    t_start, t_final = tspan isa Real ? (zero(float(tspan)), float(tspan)) : float.(promote(tspan...))
    t_start <= t_final || throw(ArgumentError("The final time must not precede the initial time, got $tspan."))
    q0 in states(H) || throw(ArgumentError("The initial mode $q0 is not a mode of the hybrid system."))
    check_event_names(H)
    word = timed_word(events)
    check_events(H, word)

    q, x, t = q0, float.(collect(x0)), t_start
    segments, jumps = Segment[], Jump[]
    ignored = IgnoredEvent[]
    k = something(findfirst(event -> first(event) >= t_start, word), length(word) + 1)   # the next pending event
    termination = Termination.FinalTime
    violation = nothing                                   # The first violation of the input constraints found.
    while true
        sys = mode(H, q)
        isinside(x, invariant_set(sys); tol) || throw(DomainError(x, isempty(jumps) ?
            "The initial state is not in the invariant of the initial mode $q." :
            "The state after the jump at t = $t is not in the invariant of the mode $q."))

        # Flow until the state is about to leave the invariant (forced) or until the final time. The times of the
        # pending events are stops of the solver, so that the states at these times are exact.
        mode_input = isnothing(input) ? nothing : let q = q; (x, t) -> input(q, x, t) end
        kwargs = with_event_stops(solver_kwargs, word, k, t, t_final)
        sol, forced = flow(sys, x, (t, t_final); input=mode_input, alg, tol, abstol, reltol, kwargs...)
        t_end = sol.t[end]

        # When to take an autonomous transition (if at all): `nothing` means staying in the mode until the end of the
        # flow.
        autonomous = autonomous_transitions(H, q)
        windows = enabling_windows(H, q, sol, (t, t_end); tol, interp_points, candidates=autonomous)
        τ = transition_time(transition_timing, windows, forced)
        if !isnothing(τ) && τ >= t_final                  # No transitions at the final time itself.
            τ = nothing
        end

        # The first effective event (one enabling a transition) before τ, or before the end of the flow. An event at
        # the time τ itself is processed after the autonomous transition, in the new mode. The events before the
        # effective one are ignored (and recorded).
        event, enabled = nothing, nothing
        while k <= length(word)
            t_event, name = word[k]
            (t_event >= t_final || t_event > t_end || (!isnothing(τ) && t_event >= τ)) && break
            x_event = state_at(sol, t_event)
            enabled = enabled_transitions(H, q, x_event; tol, candidates=event_transitions(H, q, name))
            if isempty(enabled)
                push!(ignored, IgnoredEvent(t_event, name, q, x_event))
                k += 1
            else
                τ, event = t_event, name
                break
            end
        end

        push!(segments, Segment(q, (t, something(τ, t_end)), sol, input))
        if isnothing(violation)
            violation = input_violation(sys, last(segments); tol)
        end
        if isnothing(τ)
            termination = forced && t_end < t_final ? Termination.Blocked : Termination.FinalTime
            break
        end
        if length(jumps) == maxjumps
            termination = Termination.MaxJumps
            break
        end

        # Which transition to take, and the jump.
        x_before = state_at(sol, τ)
        if isnothing(event)
            enabled = enabled_transitions(H, q, x_before; tol, candidates=autonomous)
            isempty(enabled) && error("No transition is enabled at the chosen time t = $τ in the mode $q. This " *
                                      "should not happen; please report it.")
        else
            k += 1                                        # The event is consumed by the jump.
        end
        transition = choose_transition(transition_choice, enabled)
        reset = resetmap(H, transition)
        u = hasinputs(reset) && !isnothing(input) ? input_vector(input(q, x_before, τ)) : nothing
        U = input_constraint_set(reset)
        if isnothing(violation) && !isnothing(U) && !isnothing(u) && !isinside(u, U; tol)
            violation = (τ, "the reset map of the transition from the mode $q", u)
        end
        x_after = apply_reset(H, transition, x_before, u)
        q_next = target(H, transition)
        push!(jumps, Jump(τ, transition, q, q_next, x_before, x_after, event))
        q, x, t = q_next, x_after, τ
    end

    if verbose && termination == Termination.Blocked
        @warn "The simulation is blocked: the state is about to leave the invariant of the mode $q at " *
              "t = $(last(segments).tspan[2]), but no outgoing transition is enabled."
    elseif verbose && termination == Termination.MaxJumps
        @warn "The simulation reached the maximum number of jumps ($maxjumps) at t = $t; the execution may be Zeno."
    end
    if verbose && !isnothing(violation)
        τ, where, u = violation
        @warn "The input u = $u at t = $τ violates the input constraints of $where (the first violation found; the " *
              "inputs are checked at the time steps of the solver and at the jumps)."
    end
    return HybridSolution(narrow(segments), narrow(jumps), termination, narrow(ignored))
end

# The solver options with the times of the pending events (from the `k`-th one on) within `(t, t_final)` added to the
# stops of the solver (`tstops`, merged with those given by the user, if any).
function with_event_stops(solver_kwargs, word, k, t, t_final)
    event_stops = [t_event for (t_event, _) in @view(word[k:end]) if t < t_event < t_final]
    isempty(event_stops) && return solver_kwargs
    user_stops = haskey(solver_kwargs, :tstops) ? collect(solver_kwargs[:tstops]) : Float64[]
    return (; solver_kwargs..., tstops=sort!(vcat(user_stops, event_stops)))
end

# The vector with the narrowest common element type of its elements (the vector itself if empty).
narrow(v) = isempty(v) ? v : identity.(v)

# The first violation of the input constraints of the system `sys` (if it has any) along the segment, checked at the
# time steps of the solver: `(t, description, u)`, or `nothing` if there is none.
function input_violation(sys, segment::Segment; tol)
    U = input_constraint_set(sys)
    (isnothing(U) || isnothing(segment.input)) && return nothing
    inside = membership(U; tol)
    for (t, u) in zip(times(segment), input_values(segment))
        inside(u) || return (t, "the mode $(segment.mode)", u)
    end
    return nothing
end
