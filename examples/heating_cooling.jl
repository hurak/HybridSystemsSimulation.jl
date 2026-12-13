# Heating and cooling of a room with two persons (the example heatcool from the Hybrid Toolbox for Matlab by A. Bemporad):
# the temperatures T1 and T2 felt by two persons in the room (#1, say, the boss, and #2, the assistant) are controlled
# by a heater and an air conditioner (cooler), switched on and off by a logic based on the comfort of both persons:
#
# - if #1 is cold, the heater is on; if #1 is hot, the cooler is on,
# - if #2 is cold, the heater is on, unless #1 is hot; if #2 is hot, the cooler is on, unless #1 is cold,
# - otherwise, both the heater and the cooler are off.
#
# The logic is memoryless (no hysteresis): the actuators are given by the current temperatures. The state space is thus
# partitioned into five polyhedral regions, each a location of the automaton; there are only three distinct dynamics
# (heater on, cooler on, both off), but the regions where the heater (or the cooler) is on are not convex. The ambient
# temperature T_amb is an input (an exogenous signal).
#
# Run from the root of the package:
#     julia --project=examples -e 'using Pkg; Pkg.instantiate()'     # once
#     julia --project=examples examples/heating_cooling.jl

using HybridSystemsSimulation
using HybridSystems, MathematicalSystems, LazySets
using Plots

# ---------------------------------------------------------------------------------------------------------------------
# Definition of the hybrid automaton
# ---------------------------------------------------------------------------------------------------------------------

# The state x = (T1, T2), the input u = T_amb. Locations: 1 = HEAT1 (#1 cold), 2 = HEAT2 (#2 cold, #1 not hot),
# 3 = OFF, 4 = COOL1 (#1 hot), 5 = COOL2 (#2 hot, #1 not cold).
function heating_cooling_automaton(; α1=1.0, α2=0.5, k1=0.8, k2=0.4, T1_hot=30.0, T1_cold=15.0, T2_hot=35.0,
                                   T2_cold=10.0, U_h=2.0, U_c=2.0)
    T1_below(T) = HalfSpace([1.0, 0.0], T)                # T1 ≤ T
    T1_above(T) = HalfSpace([-1.0, 0.0], -T)              # T1 ≥ T
    T2_below(T) = HalfSpace([0.0, 1.0], T)                # T2 ≤ T
    T2_above(T) = HalfSpace([0.0, -1.0], -T)              # T2 ≥ T
    regions = [HPolyhedron([T1_below(T1_cold)]),                                                     # HEAT1
               HPolyhedron([T1_above(T1_cold), T1_below(T1_hot), T2_below(T2_cold)]),                # HEAT2
               HPolyhedron([T1_above(T1_cold), T1_below(T1_hot), T2_above(T2_cold), T2_below(T2_hot)]),  # OFF
               HPolyhedron([T1_above(T1_hot)]),                                                      # COOL1
               HPolyhedron([T1_above(T1_cold), T1_below(T1_hot), T2_above(T2_hot)])]                 # COOL2

    # Flows Ṫi = -αi (Ti - T_amb) + ki (u_hot - u_cold), with the invariants given by the regions.
    A = [-α1 0.0; 0.0 -α2]
    B = reshape([α1, α2], 2, 1)
    heat_flow = [U_h, U_h, 0.0, -U_c, -U_c]               # u_hot - u_cold in the locations
    modes = [ConstrainedAffineControlContinuousSystem(A, B, [k1, k2] * p, X, Universe(1))
             for (p, X) in zip(heat_flow, regions)]

    # Transitions between the adjacent regions; the guard is the region of the target, no reset.
    automaton = GraphAutomaton(5)
    adjacent = [(1, 2), (1, 3), (1, 5), (2, 1), (2, 3), (2, 4), (3, 1), (3, 2), (3, 4), (3, 5), (4, 2), (4, 3), (4, 5),
                (5, 1), (5, 3), (5, 4)]
    for (label, (source, target)) in enumerate(adjacent)
        add_transition!(automaton, source, target, label)
    end
    resets = [ConstrainedIdentityMap(2, regions[target]) for (_, target) in adjacent]

    return HybridSystem(automaton, modes, resets, [AutonomousSwitching()])
end

H = heating_cooling_automaton()

# ---------------------------------------------------------------------------------------------------------------------
# A single execution for a piecewise constant ambient temperature
# ---------------------------------------------------------------------------------------------------------------------

# The values of T_amb avoid the narrow bands in which the memoryless logic leads to chattering (see the documentation).
T_amb(t) = t < 5 ? 25.0 : t < 15 ? -5.0 : t < 25 ? 25.0 : t < 35 ? 50.0 : 18.0
switch_times = [5.0, 15.0, 25.0, 35.0]

# The semantics Latest(): stay in a location as long as the state is in its region (see the documentation).
sol = simulate(H, 3, [30.0, 20.0], 45.0; input=(q, x, t) -> T_amb(t), transition_timing=Latest(),
               tstops=switch_times)
println(sol)

mode_labels = ["HEAT1", "HEAT2", "OFF", "COOL1", "COOL2"]
println("Visited locations: ", join(mode_labels[visited_modes(sol)], " → "))

ts = range(0, 45; length=1001)
p1 = plot(sol; idxs=1, mode_labels, show_jumps=false, title="Temperature of #1 (the boss)", legend=:outerright)
plot!(p1, ts, T_amb.(ts); color=:gray, linestyle=:dash, label="T_amb")
hline!(p1, [15, 30]; color=:black, linestyle=:dot, label="T1_cold, T1_hot")
plot!(p1; xlabel="t", ylabel="T1 (°C)")
p2 = plot(sol; idxs=2, mode_labels, show_jumps=false, title="Temperature of #2 (the assistant)", legend=:outerright)
plot!(p2, ts, T_amb.(ts); color=:gray, linestyle=:dash, label="T_amb")
hline!(p2, [10, 35]; color=:black, linestyle=:dot, label="T2_cold, T2_hot")
plot!(p2; xlabel="t", ylabel="T2 (°C)")
p3 = plot(sol; idxs=(1, 2), mode_labels, title="State trajectory and the regions", legend=:outerright)
vline!(p3, [15, 30]; color=:black, linestyle=:dot, label="")
plot!(p3, [15, 30], [10, 10]; color=:black, linestyle=:dot, label="")
plot!(p3, [15, 30], [35, 35]; color=:black, linestyle=:dot, label="")
plot!(p3; xlabel="T1 (°C)", ylabel="T2 (°C)", xlims=(-5, 50), ylims=(-5, 50))

fig = plot(p1, p2, p3; layout=(3, 1), size=(800, 1000))
isinteractive() ? display(fig) : savefig(fig, joinpath(@__DIR__, "heating_cooling.png"))
