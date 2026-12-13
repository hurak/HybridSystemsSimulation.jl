# Continuous evolution within a single mode: integration of the ODE (SciMLBase.jl) until the state is about to
# leave the invariant or the final time is reached.

"""
    flow(sys, x0, tspan; input=nothing, alg=Tsit5(), tol=1e-8, solver_kwargs...)

Integrate the dynamics of the mode given by the system `sys` from the state `x0` on the time interval
`tspan = (t_start, t_final)`, until the state is about to leave the invariant of the mode, or until `t_final`. If the
system has inputs, `input(x, t)` gives the input (see [`vectorfield`](@ref)).

Returns `(sol, forced)`, where `sol` is the solution returned by the solver (SciMLBase.jl), and `forced` tells whether
the integration stopped because the state was leaving the invariant (as opposed to reaching `t_final`).

The invariant must be polyhedral. Leaving it is detected as a zero crossing of `b - aᵀx + ‖a‖⋅tol⋅max(1, ‖x‖)` for
any of its halfspaces `aᵀx ≤ b`, that is, when the state is outside at the distance `tol⋅max(1, ‖x‖)` (see
[`allowance`](@ref)). Hence the state at the end is still inside the invariant up to the tolerance used by
[`isinside`](@ref), and a state starting at the boundary (or outside by less than the tolerance) and moving out is
detected too.

Any ODE solver for SciMLBase.jl can be given as `alg`; `solver_kwargs` (e.g. `abstol`, `reltol`) are passed to `solve`.
"""
function flow(sys, x0, tspan; input=nothing, alg=Tsit5(), tol=1e-8, solver_kwargs...)
    f = vectorfield(sys, input)
    hs = halfspaces(invariant_set(sys))
    isinside(x0, invariant_set(sys); tol) ||
        throw(DomainError(x0, "The initial state at t = $(tspan[1]) is not in the invariant of the mode."))

    problem = ODEProblem((x, p, t) -> f(x, t), x0, tspan)
    callback = isempty(hs) ? nothing : leaving_invariant_callback(hs, f, tol)
    sol = solve(problem, alg; callback, solver_kwargs...)

    sol.retcode == ReturnCode.Terminated && return sol, true
    SciMLBase.successful_retcode(sol) && return sol, false
    error("The ODE solver failed with the return code $(sol.retcode) at t = $(sol.t[end]).")
end

# A callback terminating the integration when the state leaves the polyhedron given by the halfspaces `hs`. The
# callback is triggered by zero crossings in both directions; only those in which the state moves out terminate.
#
# How `affect!` learns which events fired depends on the version of DiffEqBase.jl (an indirect dependency): older
# versions pass the index of the event, newer ones (e.g. 7.23) a vector with a nonzero entry (the crossing direction)
# for each event that fired. Both are accepted; the direction is decided from the vector field in either case.
function leaving_invariant_callback(hs, f, tol)
    norms = [norm(h.a) for h in hs]
    condition(out, x, _, _) = (margins!(out, hs, x); out .+= norms .* allowance(tol, x))
    moving_out(i, integrator) = dot(hs[i].a, f(integrator.u, integrator.t)) > 0
    affect!(integrator, i::Integer) = moving_out(i, integrator) && terminate!(integrator)
    function affect!(integrator, events::AbstractVector)
        any(i -> !iszero(events[i]) && moving_out(i, integrator), eachindex(events)) && terminate!(integrator)
    end
    return VectorContinuousCallback(condition, affect!, length(hs))
end
