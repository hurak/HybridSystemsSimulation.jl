# Set-related helpers (based on LazySets.jl): membership in invariants and guards with a numerical tolerance,
# access to the guard set of a transition.

"""
    invariant_set(sys)

The invariant of a mode given by the (continuous-time) system `sys`: its state constraint set, or the whole state space
if the system is unconstrained.
"""
invariant_set(sys) = isconstrained(sys) ? stateset(sys) : Universe(statedim(sys))

"""
    guard_set(H, transition)

The guard of a transition of the hybrid system `H`: the state constraint set of its reset map, or the whole state space
if the reset map is unconstrained.

Unlike `guard` from HybridSystems.jl, this also accepts unconstrained reset maps (such as `IdentityMap`).
"""
guard_set(H, transition) = guard_set(resetmap(H, transition))
guard_set(map::AbstractMap) = hasmethod(stateset, Tuple{typeof(map)}) ? stateset(map) : Universe(statedim(map))

"""
    isinside(x, X; tol=1e-8)

Test whether the state `x` lies in the set `X`. For polyhedral sets, a violation of the constraints by at most `tol` is
tolerated (to accept states at the boundary affected by numerical errors). Other sets are tested by `∈` from
LazySets.jl (which applies its own default tolerance).
"""
isinside(x, X; tol=1e-8) = membership(X; tol)(x)

"""
    membership(X; tol=1e-8)

A function `x -> isinside(x, X; tol)`. For polyhedral sets, the halfspaces are computed only once, which makes repeated
membership tests (e.g. along a trajectory) cheaper.
"""
function membership(X; tol=1e-8)
    ispolyhedral(X) || return x -> x ∈ X
    hs = constraints_list(X)
    return x -> all(dot(h.a, x) <= h.b + tol for h in hs)
end

"""
    halfspaces(X)

The list of halfspaces `aᵀx ≤ b` defining the polyhedral set `X`. Non-polyhedral sets are not supported (the time at
which the state leaves the invariant is detected as a zero crossing of `b - aᵀx`).
"""
function halfspaces(X)
    ispolyhedral(X) || throw(ArgumentError("Only polyhedral invariants are supported, got a set of type $(typeof(X))."))
    return constraints_list(X)
end

"""
    margins!(out, halfspaces, x)

Fill `out` with the margins `b - aᵀx` of the state `x` with respect to the `halfspaces` (positive inside, zero at the
boundary, negative outside).
"""
function margins!(out, halfspaces, x)
    for (i, h) in enumerate(halfspaces)
        out[i] = h.b - dot(h.a, x)
    end
    return out
end
