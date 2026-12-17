# A button-controlled LED: a single button switches the LED between three modes (off, dim, bright). Pressing the button
# switches the LED from off to dim; pressing it again within 2 time units switches it to bright, later it switches it
# off; pressing it in bright switches it off. A clock x measures the time since the LED was switched on. All transitions
# are triggered by an external event, the press of the button.
#
# Run from the root of the package:
#     julia --project=examples -e 'using Pkg; Pkg.instantiate()'     # once
#     julia --project=examples examples/button_LED.jl

using HybridSystemsSimulation
using HybridSystems, MathematicalSystems, LazySets
using Plots

# ---------------------------------------------------------------------------------------------------------------------
# Definition of the hybrid automaton (button-controlled LED)
# ---------------------------------------------------------------------------------------------------------------------

# The state x: the time since the LED was switched on (a clock). Modes: 1 = off, 2 = dim, 3 = bright.
function button_LED_automaton(; T=2.0)
    # Flows ẋ = 1 and invariants x ≥ 0 (the same in all modes).
    clock = ConstrainedAffineContinuousSystem(zeros(1, 1), [1.0], HalfSpace([-1.0], 0.0))

    # Transitions, all triggered by pressing the button. The labels (symbols) order the transitions from dim: at x = T,
    # both guards hold (the sets are closed), and FirstTransition() takes the one with the lower label (to bright).
    automaton = GraphAutomaton(3)
    add_transition!(automaton, 1, 2, 1)     # off → dim, x⁺ = 0
    add_transition!(automaton, 2, 3, 2)     # dim → bright, if x ≤ T
    add_transition!(automaton, 2, 1, 3)     # dim → off, if x > T (here x ≥ T)
    add_transition!(automaton, 3, 1, 4)     # bright → off
    resets = [ConstrainedLinearMap(zeros(1, 1), Universe(1)),             # x⁺ = 0
              ConstrainedIdentityMap(1, HalfSpace([1.0], T)),             # x ≤ T
              ConstrainedIdentityMap(1, HalfSpace([-1.0], -T)),           # x ≥ T
              ConstrainedIdentityMap(1, Universe(1))]

    H = HybridSystem(automaton, [clock, clock, clock], resets, fill(ControlledSwitching(), 4))
    H.ext[:events] = [:press, :press, :press, :press]
    return H
end

H = button_LED_automaton()

# ---------------------------------------------------------------------------------------------------------------------
# A single execution for a sequence of presses
# ---------------------------------------------------------------------------------------------------------------------

presses = [1.0, 2.0, 4.0, 5.0, 8.0, 9.0, 11.0]
sol = simulate(H, 1, [0.0], 12.0; events=(press=presses,))
println(sol)

mode_labels = ["off", "dim", "bright"]
println("Modes: ", join(mode_labels[visited_modes(sol)], " → "))

p1 = plot(sol; mode_labels, lw=2, title="Clock (time since switched on)", legend=:topleft)
hline!(p1, [2.0]; color=:black, linestyle=:dot, label="T")
plot!(p1; xlabel="t", ylabel="x")
p2 = plot(; title="Brightness", legend=false, yticks=(0:2, mode_labels), ylims=(-0.3, 2.3), xlabel="t")
for segment in segments(sol)
    plot!(p2, collect(segment.tspan), fill(segment.mode - 1, 2); lw=3, color=segment.mode)
end
vline!(p2, presses; color=:gray, linestyle=:dot)

fig = plot(p1, p2; layout=(2, 1), size=(600, 600))
isinteractive() ? display(fig) : savefig(fig, joinpath(@__DIR__, "button_LED.png"))
