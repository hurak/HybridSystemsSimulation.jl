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

# The state x = (x₁, x₂): the height and the (vertical) velocity of the ball.
function bouncing_ball_automaton(; g=9.81, γ=0.9)       # γ: the coefficient of restitution
    automaton = GraphAutomaton(1)                       # A single mode (flight) ...
    add_transition!(automaton, 1, 1, 1)                 # ... and a single transition (impact) back to it.

    # Flow x₁' = x₂, x₂' = -g, with the invariant x₁ ≥ 0 (the ball is above the table).
    flight = ConstrainedAffineContinuousSystem([0.0 1.0; 0.0 0.0], [0.0, -g], HalfSpace([-1.0, 0.0], 0.0))

    # Guard x₁ ≤ 0 and x₂ ≤ 0 (the ball hits the table while falling), reset (x₁, x₂) ↦ (x₁, -γx₂). The condition x₂ ≤ 0
    # matters: right after the impact the ball is still on the table (x₁ = 0), but with x₂ > 0 the guard does not hold,
    # so the ball takes off. With the guard x₁ ≤ 0 only, the transition would stay enabled after the impact, and the
    # ball would "bounce" again and again at the same time instant (with the velocity flipping its sign each time),
    # until the maximum number of jumps is reached.
    guard = HPolyhedron([HalfSpace([1.0, 0.0], 0.0), HalfSpace([0.0, 1.0], 0.0)])
    impact = ConstrainedLinearMap([1.0 0.0; 0.0 -γ], guard)

    return HybridSystem(automaton, [flight], [impact], [AutonomousSwitching()])
end

g, γ = 9.81, 0.9
H = bouncing_ball_automaton(; g, γ)

# ---------------------------------------------------------------------------------------------------------------------
# A single execution: dropped from the height 10 m at rest
# ---------------------------------------------------------------------------------------------------------------------

x0 = [10.0, 0.0]
sol = simulate(H, 1, x0, 20.0)
println(sol)

# The first impact at t₁ = √(2x₁(0)/g) with the velocity -√(2g x₁(0)); each flight then lasts γ times the previous one.
t1 = sqrt(2 * x0[1] / g)
println("First impact: t = ", first(jump_times(sol)), " (analytically ", t1, ")")
first_jump = first(jumps(sol))
println("Velocity before and after the first impact: ", first_jump.state_before[2], " → ", first_jump.state_after[2])

p1 = plot(sol; idxs=1, title="Height", legend=false)
plot!(p1; xlabel="Time (s)", ylabel="x₁ (m)")
p2 = plot(sol; idxs=2, title="Velocity (jumps at the impacts)", legend=false)
plot!(p2; xlabel="Time (s)", ylabel="x₂ (m/s)")
p3 = plot(sol; idxs=(1, 2), title="Phase portrait", legend=false)
plot!(p3; xlabel="x₁ (m)", ylabel="x₂ (m/s)")

# ---------------------------------------------------------------------------------------------------------------------
# Zeno behavior: infinitely many impacts before the finite time t₁ (1 + 2γ / (1 - γ))
# ---------------------------------------------------------------------------------------------------------------------

t_zeno = t1 * (1 + 2γ / (1 - γ))
sol_zeno = simulate(H, 1, x0, 40.0; maxjumps=100, verbose=false)
println(sol_zeno)
println("Termination: ", termination(sol_zeno), "; the last of the ", length(jumps(sol_zeno)), " jumps at t = ",
        last(jump_times(sol_zeno)), " (Zeno time ", t_zeno, ")")

fig = plot(p1, p2, p3; layout=(3, 1), size=(600, 800))
isinteractive() ? display(fig) : savefig(fig, joinpath(@__DIR__, "bouncing_ball.png"))
