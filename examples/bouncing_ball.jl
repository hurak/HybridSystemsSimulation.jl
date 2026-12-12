# The bouncing ball: a hybrid automaton with a single mode and a single transition (a self-loop), whose reset map
# reverses and damps the velocity at each impact. Its executions are Zeno: the impacts accumulate at a finite time.
#
# Run from the root of the package:
#     julia --project=examples -e 'using Pkg; Pkg.instantiate()'     # once
#     julia --project=examples examples/bouncing_ball.jl

using HybridSystemsSimulation
using HybridSystems, MathematicalSystems, LazySets
using Plots

# ---------------------------------------------------------------------------------------------------------------------
# Definition of the hybrid automaton (bouncing ball)
# ---------------------------------------------------------------------------------------------------------------------

# The state x = (h, v): the height and the (vertical) velocity of the ball.
function bouncing_ball_automaton(; g=9.81, e=0.8)        # e: the coefficient of restitution
    automaton = GraphAutomaton(1)                       # A single mode (flight) ...
    add_transition!(automaton, 1, 1, 1)                 # ... and a single transition (impact) back to it.

    # Flow h' = v, v' = -g, with the invariant h ≥ 0 (the ball is above the ground).
    flight = ConstrainedAffineContinuousSystem([0.0 1.0; 0.0 0.0], [0.0, -g], HalfSpace([-1.0, 0.0], 0.0))

    # Guard h ≤ 0 and v ≤ 0 (the ball hits the ground while falling), reset (h, v) ↦ (h, -e v). The condition v ≤ 0
    # matters: right after the impact the ball is still on the ground (h = 0), but with v > 0 the guard does not hold,
    # so the ball takes off. With the guard h ≤ 0 only, the transition would stay enabled after the impact, and the
    # ball would "bounce" again and again at the same time instant (with the velocity flipping its sign each time),
    # until the maximum number of jumps is reached.
    guard = HPolyhedron([HalfSpace([1.0, 0.0], 0.0), HalfSpace([0.0, 1.0], 0.0)])
    impact = ConstrainedLinearMap([1.0 0.0; 0.0 -e], guard)

    return HybridSystem(automaton, [flight], [impact], [AutonomousSwitching()])
end

g, e = 9.81, 0.8
H = bouncing_ball_automaton(; g, e)

# ---------------------------------------------------------------------------------------------------------------------
# A single execution: dropped from the height 1 m at rest
# ---------------------------------------------------------------------------------------------------------------------

sol = simulate(H, 1, [1.0, 0.0], 3.0)
println(sol)

# The first impact at t₁ = √(2h₀/g) with the velocity -√(2gh₀); each flight then lasts e times the previous one.
t1 = sqrt(2 / g)
println("First impact: t = ", first(jump_times(sol)), " (analytically ", t1, ")")
first_jump = first(jumps(sol))
println("Velocity before and after the first impact: ", first_jump.state_before[2], " → ", first_jump.state_after[2])

p1 = plot(sol; idxs=1, title="Height", legend=false)
plot!(p1; xguide="Time (s)", yguide="h (m)")
p2 = plot(sol; idxs=2, title="Velocity (jumps at the impacts)", legend=false)
plot!(p2; xguide="Time (s)", yguide="v (m/s)")
p3 = plot(sol; idxs=(1, 2), title="Phase portrait", legend=false)
plot!(p3; xguide="h (m)", yguide="v (m/s)")

# ---------------------------------------------------------------------------------------------------------------------
# Zeno behavior: infinitely many impacts before the finite time t₁ (1 + 2e / (1 - e))
# ---------------------------------------------------------------------------------------------------------------------

t_zeno = t1 * (1 + 2e / (1 - e))
sol_zeno = simulate(H, 1, [1.0, 0.0], 10.0; maxjumps=200, verbose=false)
println(sol_zeno)
println("Termination: ", termination(sol_zeno), "; the last of the ", length(jumps(sol_zeno)), " jumps at t = ",
        last(jump_times(sol_zeno)), " (Zeno time ", t_zeno, ")")

fig = plot(p1, p2, p3; layout=(3, 1), size=(600, 800))
isinteractive() ? display(fig) : savefig(fig, joinpath(@__DIR__, "bouncing_ball.png"))
