# The main simulation loop: flow within a mode, decide when and which transition to take, apply the reset map, repeat.

"""
    simulate(H, q0, x0, tspan; kwargs...)

Simulate a single execution (run) of the hybrid automaton `H` (a `HybridSystem` from HybridSystems.jl) from the initial
mode `q0` and the initial continuous state `x0`, on the time interval `tspan = (t_start, t_final)` (or `(0, tspan)` if
`tspan` is a number). Returns a [`HybridSolution`](@ref).

Within a mode, the state evolves according to the dynamics of the mode until the state is about to leave the
invariant of the mode, or until the final time. When and which transition is taken is decided by `transition_timing`
and `transition_choice`, which together resolve the nondeterminism of the automaton (its execution semantics).

# Keyword arguments
- `transition_timing=Earliest()`: when to take a transition (see [`AbstractTransitionTiming`](@ref)),
- `transition_choice=FirstTransition()`: which transition to take if several are enabled
  (see [`AbstractTransitionChoice`](@ref)),
- `maxjumps=1000`: the maximum number of jumps,
- `tol=1e-8`: the tolerance of the membership in the (polyhedral) invariants and guards: a state outside such a set at
  the distance at most `tol⋅max(1, ‖x‖)` from its boundary is considered inside (absolute for small states, relative
  for large ones),
- `interp_points=10`: the number of sample points within each step of the ODE solver used to detect the times at which
  the transitions are enabled,
- `verbose=true`: whether to warn if the simulation is blocked or reaches `maxjumps`,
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
```
"""
function simulate(H, q0, x0, tspan; transition_timing::AbstractTransitionTiming=Earliest(),
                  transition_choice::AbstractTransitionChoice=FirstTransition(), maxjumps::Integer=1000, tol=1e-8,
                  interp_points::Integer=10, verbose::Bool=true, alg=Tsit5(), abstol=1e-10, reltol=1e-10,
                  solver_kwargs...)
    t_start, t_final = tspan isa Real ? (zero(float(tspan)), float(tspan)) : float.(promote(tspan...))
    t_start <= t_final || throw(ArgumentError("The final time must not precede the initial time, got $tspan."))
    q0 in states(H) || throw(ArgumentError("The initial mode $q0 is not a mode of the hybrid system."))

    q, x, t = q0, float.(collect(x0)), t_start
    segments, jumps = Segment[], Jump[]
    termination = Termination.FinalTime
    while true
        sys = mode(H, q)
        isinside(x, invariant_set(sys); tol) || throw(DomainError(x, isempty(jumps) ?
            "The initial state is not in the invariant of the initial mode $q." :
            "The state after the jump at t = $t is not in the invariant of the mode $q."))

        # Flow until the state is about to leave the invariant (forced) or until the final time.
        sol, forced = flow(sys, x, (t, t_final); alg, tol, abstol, reltol, solver_kwargs...)
        t_end = sol.t[end]

        # When to take a transition (if at all): `nothing` means staying in the mode until the end of the flow.
        windows = enabling_windows(H, q, sol, (t, t_end); tol, interp_points)
        τ = transition_time(transition_timing, windows, forced)
        if !isnothing(τ) && τ >= t_final                  # No transitions at the final time itself.
            τ = nothing
        end

        if isnothing(τ)
            push!(segments, Segment(q, (t, t_end), sol))
            termination = forced && t_end < t_final ? Termination.Blocked : Termination.FinalTime
            break
        end
        push!(segments, Segment(q, (t, τ), sol))
        if length(jumps) == maxjumps
            termination = Termination.MaxJumps
            break
        end

        # Which transition to take, and the jump.
        x_before = state_at(sol, τ)
        enabled = enabled_transitions(H, q, x_before; tol)
        isempty(enabled) && error("No transition is enabled at the chosen time t = $τ in the mode $q. This should not " *
                                  "happen; please report it.")
        transition = choose_transition(transition_choice, enabled)
        x_after = apply_reset(H, transition, x_before)
        q_next = target(H, transition)
        push!(jumps, Jump(τ, transition, q, q_next, x_before, x_after))
        q, x, t = q_next, x_after, τ
    end

    if verbose && termination == Termination.Blocked
        @warn "The simulation is blocked: the state is about to leave the invariant of the mode $q at " *
              "t = $(last(segments).tspan[2]), but no outgoing transition is enabled."
    elseif verbose && termination == Termination.MaxJumps
        @warn "The simulation reached the maximum number of jumps ($maxjumps) at t = $t; the execution may be Zeno."
    end
    return HybridSolution(narrow(segments), narrow(jumps), termination)
end

# The vector with the narrowest common element type of its elements (the vector itself if empty).
narrow(v) = isempty(v) ? v : identity.(v)
