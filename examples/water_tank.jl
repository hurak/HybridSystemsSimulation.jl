# A water tank with one inflow and two outflows – one at the bottom, the other at the height h_m. The outflow through
# the middle outlet starts or stops when the water level crosses h_m, which is modelled by a hybrid automaton with two
# modes (high: h ≥ h_m, low: h ≤ h_m). The inflow is an input (a piecewise constant signal).
#
# Run from the root of the package:
#     julia --project=examples -e 'using Pkg; Pkg.instantiate()'     # once
#     julia --project=examples examples/water_tank.jl

using HybridSystemsSimulation
using HybridSystems, MathematicalSystems, LazySets
using Plots

# ---------------------------------------------------------------------------------------------------------------------
# Definition of the hybrid automaton (water tank)
# ---------------------------------------------------------------------------------------------------------------------

# The state x = h (the water level, m), the input u = Q_in (the inflow, m³/s). Modes: 1 = high, 2 = low.
# A: the cross-section of the tank (m²), a_b, a_m: the cross-sections of the bottom and the middle outlets (m²).
function water_tank_automaton(; A=1.0, a_b=0.01, a_m=0.01, h_m=0.5, g=9.81)
    # Torricelli's law; the arguments of the square roots are kept nonnegative, as the state may lie outside the
    # invariant by the tolerance of the simulation.
    Q_bottom(h) = a_b * sqrt(2g * max(h, 0.0))
    Q_middle(h) = a_m * sqrt(2g * max(h - h_m, 0.0))
    f_high(x, u) = [(u[1] - Q_middle(x[1]) - Q_bottom(x[1])) / A]
    f_low(x, u) = [(u[1] - Q_bottom(x[1])) / A]

    above = HalfSpace([-1.0], -h_m)                       # h ≥ h_m
    below = HalfSpace([1.0], h_m)                         # h ≤ h_m
    U = HalfSpace([-1.0], 0.0)                            # Q_in ≥ 0
    high = ConstrainedBlackBoxControlContinuousSystem(f_high, 1, 1, above, U)
    low = ConstrainedBlackBoxControlContinuousSystem(f_low, 1, 1, below, U)

    automaton = GraphAutomaton(2)
    add_transition!(automaton, 1, 2, 1)                   # high → low: the level drops to h_m
    add_transition!(automaton, 2, 1, 2)                   # low → high: the level rises to h_m
    resets = [ConstrainedIdentityMap(1, below), ConstrainedIdentityMap(1, above)]

    return HybridSystem(automaton, [high, low], resets, [AutonomousSwitching()])
end

H = water_tank_automaton()

# ---------------------------------------------------------------------------------------------------------------------
# A single execution: a low inflow, then a high one
# ---------------------------------------------------------------------------------------------------------------------

Q_in(t) = t < 150 ? 0.02 : 0.05
sol = simulate(H, 1, [1.0], 300.0; input=(q, x, t) -> Q_in(t), transition_timing=Latest(), tstops=[150.0])
println(sol)
println("Jumps at t = ", round.(jump_times(sol); digits=2), " s; final level: ", round(final_state(sol)[1]; digits=3),
        " m")

mode_labels = ["high", "low"]
p1 = plot(sol; idxs=1, mode_labels, title="Water level")
hline!(p1, [0.5]; color=:black, linestyle=:dot, label="h_m")
plot!(p1; xlabel="t (s)", ylabel="h (m)")
p2 = plot(sol; variable=:input, mode_labels, title="Inflow", legend=:topleft)
plot!(p2; xlabel="t (s)", ylabel="Q_in (m³/s)")

fig = plot(p1, p2; layout=(2, 1), size=(600, 600))
isinteractive() ? display(fig) : savefig(fig, joinpath(@__DIR__, "water_tank.png"))
