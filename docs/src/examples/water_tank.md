```@meta
CurrentModule = HybridSystemsSimulation
```

# Water tank

We consider a water tank with one inflow and two outflows – one at the bottom, the other at some nonzero height ``h_\mathrm{m}``. The water level ``h`` is the continuous state variable.

![Water tank](../figures/water_tank.svg)

## The model

The model expresses that the change of the volume ``V = Ah`` of the water (``A`` is the cross-section of the tank) is given by the difference between the inflow and the outflows:

```math
\dot V =
\begin{cases}
Q_\mathrm{in} - Q_\mathrm{out,middle} - Q_\mathrm{out,bottom}, & h > h_\mathrm{m},\\
Q_\mathrm{in} - Q_\mathrm{out,bottom}, & h \leq h_\mathrm{m}.
\end{cases}
```

The outflows are given by Torricelli's law: the outflow velocity is ``\sqrt{2gh}``, where ``h`` is the height of the water level above the outlet, hence

```math
Q_\mathrm{out,bottom} = a_\mathrm{b}\sqrt{2gh}, \qquad Q_\mathrm{out,middle} = a_\mathrm{m}\sqrt{2g(h - h_\mathrm{m})},
```

where ``a_\mathrm{b}`` and ``a_\mathrm{m}`` are the cross-sections of the outlets (in the figure below, they are absorbed into the square roots).

Things change when the water level crosses (in either direction) the height ``h_\mathrm{m}``. This can be modelled by a hybrid automaton with two modes, `high` and `low`:

![Hybrid automaton for the water tank](../figures/water_tank_automaton.svg)

One lesson to learn from this example is that a transition from one mode to another is not necessarily due to some (computer-controlled) switch. Instead, it is our modelling choice. It is an approximation that assumes a negligible diameter of the middle pipe, which is justifiable given the volume of the tank. In fact, the vector field is even continuous at ``h = h_\mathrm{m}`` (the middle outflow vanishes there), so the two modes could be merged into a single ODE with ``\sqrt{2g\max(h - h_\mathrm{m}, 0)}``. The hybrid model makes the structure explicit: which outlets are active.

## The execution semantics

The guards and the invariants partition the state space into two regions sharing the boundary ``h = h_\mathrm{m}``. In the figure, the guard ``h > h_\mathrm{m}`` is a strict inequality, which keeps the guards disjoint. Numerically, however, the sets are closed (given by nonstrict inequalities, up to a tolerance, see [Tolerances](@ref)), hence the guards ``h \geq h_\mathrm{m}`` and ``h \leq h_\mathrm{m}`` share the boundary. With the default semantics [`Earliest`](@ref), just after the transition from `low` to `high` at ``h = h_\mathrm{m}``, the guard of the transition back is satisfied too, and it is taken immediately, again and again: the execution gets stuck at a single time instant (it stops after `maxjumps` jumps). The appropriate semantics is [`Latest`](@ref): stay in a mode as long as the state is in its invariant, and take a transition only when the state is about to leave it. The same issue appears in [Heating and cooling of a room](@ref).

## Implementation

The dynamics is nonlinear – the systems in the modes are called (a bit confusingly) black-box in [MathematicalSystems.jl](https://github.com/JuliaReach/MathematicalSystems.jl). The inflow ``Q_\mathrm{in}`` is an input of the systems (with the constraint ``Q_\mathrm{in} \geq 0``), so that it can change in time. The parameters are the cross-section of the tank ``A = 1\,\mathrm{m}^2``, the cross-sections of the outlets ``a_\mathrm{b} = a_\mathrm{m} = 0.01\,\mathrm{m}^2`` (a diameter of about 11 cm), and the height of the middle outlet ``h_\mathrm{m} = 0.5\,\mathrm{m}``:

```@example water_tank
using HybridSystemsSimulation
using HybridSystems, MathematicalSystems, LazySets
using Plots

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
nothing # hide
```

The max in the square roots is not a part of the model: within the invariants the arguments are nonnegative anyway. It only protects the evaluation of the vector field at states that lie outside the invariant within the tolerance of the simulation.

## A single execution

The tank is initially filled to ``h = 1\,\mathrm{m}`` (in the mode `high`, as in the figure). The inflow is ``0.02\,\mathrm{m}^3/\mathrm{s}`` for the first 150 s, and then it increases to ``0.05\,\mathrm{m}^3/\mathrm{s}``. The input is given to [`simulate`](@ref) as a function of the mode, the state and the time (here only of the time), and the time of its jump is given to the solver as `tstops`:

```@example water_tank
Q_in(t) = t < 150 ? 0.02 : 0.05
sol = simulate(H, 1, [1.0], 300.0; input=(q, x, t) -> Q_in(t), transition_timing=Latest(), tstops=[150.0])
```

```@example water_tank
mode_labels = ["high", "low"]
p1 = plot(sol; idxs=1, mode_labels, title="Water level")
hline!(p1, [0.5]; color=:black, linestyle=:dot, label="h_m")
plot!(p1; xlabel="t (s)", ylabel="h (m)")
p2 = plot(sol; variable=:input, mode_labels, title="Inflow", legend=:topleft)
plot!(p2; xlabel="t (s)", ylabel="Q_in (m³/s)")
plot(p1, p2; layout=(2, 1), size=(600, 600))
```

With the low inflow, the water drains through both outlets until the level drops to ``h_\mathrm{m}`` (at about 14 s). Below it, only the bottom outlet is active, and the level settles where the inflow balances the bottom outflow, ``h = Q_\mathrm{in}^2/(2g a_\mathrm{b}^2) \approx 0.20\,\mathrm{m}``. The high inflow exceeds the bottom outflow at ``h_\mathrm{m}``, hence the level rises above ``h_\mathrm{m}`` again, and the middle outlet takes part of the inflow:

```@example water_tank
final_state(sol)
```

Without the middle outlet, the level would settle at ``Q_\mathrm{in}^2/(2g a_\mathrm{b}^2) \approx 1.27\,\mathrm{m}``; the middle outlet thus works as an overflow, keeping the level a bit above ``h_\mathrm{m}``.

The script [`examples/water_tank.jl`](https://github.com/hurak/HybridSystemsSimulation.jl/blob/main/examples/water_tank.jl) contains the same code.
