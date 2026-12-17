# Times along a flow segment at which some outgoing transition is enabled (the state lies in its guard).
#
# The enabling windows of a guard are found in two steps:
#
# 1. Bracketing: the membership of the state in the guard is tested at sample times, which are the time steps of the
#    ODE solver with `interp_points - 1` additional points within each step (evaluated by the interpolation provided by
#    the solver). The sampling hence adapts to the dynamics, as in the event detection of SciMLBase.jl.
# 2. Refinement: each change of the membership between two consecutive sample times is located by bisection, down to
#    the floating-point resolution of time.
#
# The endpoints of the windows are always times at which the guard holds (up to the tolerance `tol`), hence a time
# chosen from a window can be used for a transition. Windows shorter than the spacing of the sample times can be missed
# (as in any event detection based on sampling).

"""
    enabled_transitions(H, q, x; tol=1e-8, candidates=out_transitions(H, q))

The outgoing transitions of the mode `q` of the hybrid system `H` whose guards contain the state `x` (up to the
tolerance `tol`), sorted by their labels (the symbols given to `add_transition!`, see `symbol` in HybridSystems.jl).
Transitions with equal labels keep the order given by `out_transitions`. Only the `candidates` are considered (e.g. the
autonomous transitions, or those triggered by a given event).
"""
function enabled_transitions(H, q, x; tol=1e-8, candidates=out_transitions(H, q))
    enabled = [tr for tr in candidates if isinside(x, guard_set(H, tr); tol)]
    return sort!(enabled; by=tr -> symbol(H, tr))         # The default sorting algorithm is stable.
end

"""
    enabling_windows(H, q, sol, tspan; tol=1e-8, interp_points=10, candidates=out_transitions(H, q))

The time intervals within `tspan = (t_start, t_stop)` during which some outgoing transition of the mode `q` of the
hybrid system `H` is enabled along the solution `sol` (as returned by the ODE solver), as a sorted vector of disjoint
intervals `(a, b)`, possibly degenerate (`a == b`). Only the `candidates` are considered (e.g. the autonomous
transitions).
"""
function enabling_windows(H, q, sol, tspan; tol=1e-8, interp_points=10, candidates=out_transitions(H, q))
    ts = sample_times(sol, tspan, interp_points)
    xs = [state_at(sol, t) for t in ts]
    windows = reduce(vcat, (windows_in(membership(guard_set(H, tr); tol), sol, ts, xs) for tr in candidates);
                     init=Tuple{eltype(ts), eltype(ts)}[])
    return merge_windows(windows)
end

# The time steps of the solver within `tspan` (and its endpoints), each step subdivided into `interp_points` parts.
function sample_times(sol, (t_start, t_stop), interp_points)
    steps = [t_start; filter(t -> t_start < t < t_stop, sol.t); t_stop]
    ts = [steps[1]]
    for k in 1:(length(steps) - 1)
        a, b = steps[k], steps[k + 1]
        append!(ts, a + (b - a) * j / interp_points for j in 1:interp_points)
        ts[end] = b                                       # exactly, regardless of rounding
    end
    return ts
end

# The windows (within the sample times `ts`) during which the predicate `isin` holds for the state given by `sol`;
# `xs` are the states at the sample times.
function windows_in(isin, sol, ts, xs)
    inside = isin.(xs)
    windows = Tuple{eltype(ts), eltype(ts)}[]
    k = 1
    while k <= length(ts)
        if !inside[k]
            k += 1
            continue
        end
        j = k                                             # A run of sample times inside: ts[k], …, ts[j].
        while j < length(ts) && inside[j + 1]
            j += 1
        end
        a = k == 1 ? ts[1] : boundary(isin, sol, ts[k], ts[k - 1])
        b = j == length(ts) ? ts[end] : boundary(isin, sol, ts[j], ts[j + 1])
        push!(windows, (a, b))
        k = j + 1
    end
    return windows
end

# Bisection between a time `t_in` at which the predicate holds and a time `t_out` at which it does not (in either
# order); returns the time closest to the change at which the predicate still holds.
function boundary(isin, sol, t_in, t_out)
    while true
        t_mid = (t_in + t_out) / 2
        (t_mid == t_in || t_mid == t_out) && return t_in
        isin(state_at(sol, t_mid)) ? (t_in = t_mid) : (t_out = t_mid)
    end
end

# The union of the windows as a sorted vector of disjoint windows.
function merge_windows(windows)
    isempty(windows) && return windows
    sorted = sort(windows)
    merged = [first(sorted)]
    for (a, b) in Iterators.drop(sorted, 1)
        a_last, b_last = merged[end]
        if a <= b_last
            merged[end] = (a_last, max(b, b_last))
        else
            push!(merged, (a, b))
        end
    end
    return merged
end
