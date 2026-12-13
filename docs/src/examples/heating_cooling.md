```@meta
CurrentModule = HybridSystemsSimulation
```

# Heating and cooling of a room

This example is taken from the [Hybrid Toolbox for Matlab](https://cse.lab.imtlucca.it/~bemporad/hybrid/toolbox/) by A. Bemporad (the demo `heatcool`). Two persons share a room: person #1 (say, the boss) and person #2 (the assistant). The temperatures ``T_1`` and ``T_2`` they feel are controlled by a heater and an air conditioner (a cooler), switched on and off by a logic that takes the comfort of both persons into account. Compared to the previous examples, the switching logic leads to regions of the state space that are not convex, the input is an exogenous signal (the ambient/outside temperature) rather than a controller, and the natural execution semantics is not the default one.

## The model

The temperatures at the two places inside the room evolve according to

```math
\begin{aligned}
\dot T_1 &= -\alpha_1 (T_1 - T_\mathrm{amb}) + k_1 (u_\mathrm{hot} - u_\mathrm{cold}),\\
\dot T_2 &= -\alpha_2 (T_2 - T_\mathrm{amb}) + k_2 (u_\mathrm{hot} - u_\mathrm{cold}),
\end{aligned}
```

where ``T_\mathrm{amb}`` is the ambient temperature (the input), and ``u_\mathrm{hot} \in \{0, U_\mathrm{H}\}`` and ``u_\mathrm{cold} \in \{0, U_\mathrm{C}\}`` are the heat flows from the heater and to the cooler. The parameters are ``\alpha_1 = 1``, ``\alpha_2 = 0.5``, ``k_1 = 0.8``, ``k_2 = 0.4``, ``U_\mathrm{H} = U_\mathrm{C} = 2``. The temperature at the place of the person #2 hence reacts more slowly than the one at the place of the person #1, both to the ambient temperature and to the heater and the cooler.

The switching logic is as follows:

- if #1 is cold (``T_1 < T_{1,\mathrm{cold}} = 15``), the heater is on; if #1 is hot (``T_1 > T_{1,\mathrm{hot}} = 30``), the cooler is on,
- if #2 is cold (``T_2 < T_{2,\mathrm{cold}} = 10``), the heater is on, unless #1 is hot; if #2 is hot (``T_2 > T_{2,\mathrm{hot}} = 35``), the cooler is on, unless #1 is cold,
- otherwise, both the heater and the cooler are off.

There are three combinations of the actuators: the heater on (``u_\mathrm{hot} = U_\mathrm{H}``, ``u_\mathrm{cold} = 0``), the cooler on (``u_\mathrm{hot} = 0``, ``u_\mathrm{cold} = U_\mathrm{C}``), and both off. Both on is not just pointless, it is excluded by the logic itself (as long as ``T_{i,\mathrm{cold}} < T_{i,\mathrm{hot}}``). If #1 is cold, the cooler cannot be on: #1 is not hot, and the cooler for #2 is overruled. If #1 is hot, the heater is off for the symmetric reason. Otherwise, the heater and the cooler follow #2, who cannot be both cold and hot.

## Five locations for three modes

The logic is memoryless: the heater and the cooler are given by the current temperatures, without any hysteresis. The state space is hence partitioned into regions, in each of which the actuators are fixed. The region where the heater is on, ``\{T_1 \leq 15\} \cup \{T_2 \leq 10,\ T_1 \leq 30\}``, is not convex, and neither is the region where the cooler is on. The invariants in this package are convex polyhedra (see the [TODO](https://github.com/hurak/HybridSystemsSimulation.jl/blob/main/TODO.md) list), hence each of these two regions is split into two polyhedra. The result is five locations of the automaton, with only three distinct dynamics:

| Location | Region (the invariant) | Actuators |
|:---------|:-----------------------|:----------|
| 1 = HEAT1 (#1 cold) | ``T_1 \leq 15`` | heater on |
| 2 = HEAT2 (#2 cold, #1 not hot) | ``15 \leq T_1 \leq 30``, ``T_2 \leq 10`` | heater on |
| 3 = OFF | ``15 \leq T_1 \leq 30``, ``10 \leq T_2 \leq 35`` | both off |
| 4 = COOL1 (#1 hot) | ``T_1 \geq 30`` | cooler on |
| 5 = COOL2 (#2 hot, #1 not cold) | ``15 \leq T_1 \leq 30``, ``T_2 \geq 35`` | cooler on |

These are exactly the five polyhedral regions of the piecewise affine (PWA) model obtained by the Hybrid Toolbox. A transition connects each pair of adjacent regions, in both directions (sixteen transitions in total). The guard of a transition is the region of its target, and there is no reset.

## The execution semantics: Latest

A location should be kept as long as the state stays in its region, and left only when the state is about to leave it. This is the semantics [`Latest`](@ref): a transition is taken only when the state is about to leave the invariant. The default semantics [`Earliest`](@ref) does not work here, because the regions are closed sets sharing their boundaries. Just after a transition from OFF to HEAT1 at ``T_1 = 15``, the state lies in the guard of the transition back to OFF, which is taken immediately, and so on: the execution gets stuck at a single time instant (a Zeno execution, stopped after `maxjumps` jumps). The thermostat (see [Thermostat](@ref)) avoids this by a hysteresis, which this logic does not have.

## Implementation

The dynamics in each location is affine with an input, ``\dot{\bm x} = A\bm x + B u + \bm c``, with ``\bm x = (T_1, T_2)``, ``u = T_\mathrm{amb}``, ``A = \operatorname{diag}(-\alpha_1, -\alpha_2)``, ``B = (\alpha_1, \alpha_2)``, and ``\bm c = (k_1, k_2)(u_\mathrm{hot} - u_\mathrm{cold})``. The room temperature is not constrained:

```@example heating_cooling
using HybridSystemsSimulation
using HybridSystems, MathematicalSystems, LazySets
using Plots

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
nothing # hide
```

## A single execution

The ambient temperature is a piecewise constant signal: mild, then freezing, mild again, then very hot, and finally cool. The extreme values are needed because the heater and the cooler are weak: in the steady state they shift ``T_1`` by only ``k_1 U_\mathrm{H} / \alpha_1 = 1.6`` degrees from the room temperature (and ``T_2`` by ``0.8``). The times of the jumps of the input are given to the solver as `tstops` (see [`simulate`](@ref)). The initial state ``(30, 20)`` lies in OFF (#1 is just not hot):

```@example heating_cooling
T_amb(t) = t < 5 ? 25.0 : t < 15 ? -5.0 : t < 25 ? 25.0 : t < 35 ? 50.0 : 18.0
switch_times = [5.0, 15.0, 25.0, 35.0]

sol = simulate(H, 3, [30.0, 20.0], 45.0; input=(q, x, t) -> T_amb(t), transition_timing=Latest(),
               tstops=switch_times)
mode_labels = ["HEAT1", "HEAT2", "OFF", "COOL1", "COOL2"]
join(mode_labels[visited_modes(sol)], " → ")
```

All five locations are visited. The short visits to HEAT2 and COOL2 come from the different time constants of the thermal dynamics at the two places: when the freezing room warms up, #1 is soon not cold any more, but #2 still is, hence the heater stays on (and vice versa when the hot room cools down). They are best seen in the phase plane:

```@example heating_cooling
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
plot(p1, p2, p3; layout=(3, 1), size=(800, 1000))
```

## Chattering

The values of the ambient temperature above were chosen with care. A memoryless switching logic can chatter. Consider ``T_\mathrm{amb} = 14``: in OFF, ``T_1`` decreases towards ``14``, below the threshold ``15``. In HEAT1, ``T_1`` increases towards ``14 + 1.6 = 15.6``, above the threshold. Both vector fields thus point towards the boundary ``T_1 = 15``, and the state is trapped there, switching infinitely often in a finite time: a Zeno execution, called a sliding mode. The simulation stops after `maxjumps` jumps:

```@example heating_cooling
sol_chattering = simulate(H, 3, [20.0, 20.0], 10.0; input=(q, x, t) -> 14.0, transition_timing=Latest())
termination(sol_chattering), last(jump_times(sol_chattering))
```

The same happens near the other thresholds, for ``T_\mathrm{amb}`` in the bands ``(13.4, 15)``, ``(30, 31.6)``, ``(8.4, 10)`` and ``(35, 36.6)`` (and when the boundary between HEAT2 and COOL1, or between HEAT1 and COOL2, is reached with ``T_\mathrm{amb}`` in ``(28.4, 31.6)`` or ``(13.4, 16.6)``). In the original example, the model is in discrete time (a mixed logical dynamical model), hence the chattering there is just switching at every sampling instant. In continuous time, a model of such a sliding motion (in the sense of Filippov) would replace the jumps by an averaged dynamics on the boundary; alternatively, the logic can be given a hysteresis, as in the [Thermostat](@ref).

The script [`examples/heating_cooling.jl`](https://github.com/hurak/HybridSystemsSimulation.jl/blob/main/examples/heating_cooling.jl) contains the same code.
