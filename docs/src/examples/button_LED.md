```@meta
CurrentModule = HybridSystemsSimulation
```

# Button-controlled LED

A single button controls an LED with three modes: `off`, `dim` and `bright`. Pressing the button switches the LED from `off` to `dim`. Pressing it again within 2 seconds switches it to `bright`; pressing it later switches it `off`. Pressing it in `bright` switches it `off`. To tell "within 2 seconds" from "later", the automaton has a clock ``x``, reset to zero when the LED is switched on.

Unlike the [Thermostat](@ref), whose transitions are triggered by the temperature reaching a threshold, all transitions of this automaton are triggered by an external event: the press of the button. The guards only decide which transition a press triggers (and whether it triggers any).

![Hybrid automaton for a button-controlled LED](../figures/button_controlled_LED.svg)

## The hybrid automaton

The components of the hybrid automaton are

```math
\mathcal{Q} = \{\mathrm{off}, \mathrm{dim}, \mathrm{bright}\},\quad \mathcal{Q}_0 = \{\mathrm{off}\},
```

```math
\mathcal{X} = \mathbb{R}, \quad \mathcal{X}_0 = \{0\},
```

```math
\mathcal{I}(\mathrm{off}) = \mathcal{I}(\mathrm{dim}) = \mathcal{I}(\mathrm{bright}) = \{x\in\mathbb R \mid x \geq 0\},
```

```math
f(q, x) = 1 \quad \text{for all modes } q,
```

and the set of events (the alphabet) has a single element, ``\mathcal{A} = \{\mathrm{press}\}``. The transitions are labelled by the events:

```math
\begin{aligned}
\mathcal{E} &= \{(\mathrm{off},\mathrm{press},\mathrm{dim}),(\mathrm{dim},\mathrm{press},\mathrm{off}),\\
&\qquad (\mathrm{dim},\mathrm{press},\mathrm{bright}),(\mathrm{bright},\mathrm{press},\mathrm{off})\},
\end{aligned}
```

with the guards

```math
\begin{aligned}
\mathcal{G}((\mathrm{off},\mathrm{press},\mathrm{dim})) &= \mathcal X, \\
\mathcal{G}((\mathrm{dim},\mathrm{press},\mathrm{off})) &= \{x \in \mathcal X \mid x>2\},\\
\mathcal{G}((\mathrm{dim},\mathrm{press},\mathrm{bright})) &= \{x \in \mathcal X \mid x\leq 2\},\\
\mathcal{G}((\mathrm{bright},\mathrm{press},\mathrm{off})) &= \mathcal X,
\end{aligned}
```

and the reset maps

```math
r((\mathrm{off},\mathrm{press},\mathrm{dim}),x) = 0,
```

that is, ``x^+ = 0`` when the LED is switched on, and ``r((\cdot, \cdot, \cdot),x)=x``, that is, ``x^+ = x``, for all other transitions.

The clock runs in all modes, although it is only needed in `dim`. It is never forced to stop: the invariants ``x \geq 0`` hold forever. Without the presses, the automaton would stay in its mode forever.

## Implementation

The flow and the invariant are the same in all modes. All four transitions are triggered by the same event `:press`, given by the event names in `H.ext[:events]` (see [External events](@ref)). The transitions must still have different labels (the fourth argument of `add_transition!`), as the labels index the reset maps and the guards in HybridSystems.jl.

The guards ``x > 2`` and ``x \leq 2`` from `dim` are complementary. Numerically, however, the sets are closed (given by nonstrict inequalities), hence both guards hold at ``x = 2``, and a press at that moment enables both transitions. The default [`FirstTransition`](@ref) then takes the one with the lower label: labelling the transition to `bright` by 2 and the one to `off` by 3 gives the precedence to `bright`, as in the strict inequality ``x > 2`` of the guard to `off`.

```@example button_LED
using HybridSystemsSimulation
using HybridSystems, MathematicalSystems, LazySets
using Plots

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
nothing # hide
```

## A single execution

The button is pressed at the following times, given to [`simulate`](@ref) as one vector of times for the event `:press`:

```@example button_LED
presses = [1.0, 2.0, 4.0, 5.0, 8.0, 9.0, 11.0]
sol = simulate(H, 1, [0.0], 12.0; events=(press=presses,))
mode_labels = ["off", "dim", "bright"]
join(mode_labels[visited_modes(sol)], " → ")
```

The first press switches the LED on (`dim`), the second one, 1 s later, to `bright`, and the third one `off`. After the next press at ``t = 5``, the LED stays in `dim` for 3 s, hence the press at ``t = 8`` switches it `off`. The last press at ``t = 11`` comes exactly 2 s after the LED was switched on at ``t = 9``, where both guards from `dim` hold, and the LED goes to `bright` (see above). Each jump records the event that triggered it, and occurs exactly at the time of the press (the times of the events are stops of the ODE solver):

```@example button_LED
[(jump.time, jump.event, mode_labels[jump.source], mode_labels[jump.target]) for jump in jumps(sol)]
```

The guards from each mode cover the whole state space, hence every press triggers a transition, and no event is ignored:

```@example button_LED
ignored_events(sol)
```

The clock, with the presses marked, and the brightness (the mode):

```@example button_LED
p1 = plot(sol; mode_labels, lw=2, title="Clock (time since switched on)", legend=:topleft)
hline!(p1, [2.0]; color=:black, linestyle=:dot, label="T")
plot!(p1; xlabel="t", ylabel="x")
p2 = plot(; title="Brightness", legend=false, yticks=(0:2, mode_labels), ylims=(-0.3, 2.3), xlabel="t")
for segment in segments(sol)
    plot!(p2, collect(segment.tspan), fill(segment.mode - 1, 2); lw=3, color=segment.mode)
end
vline!(p2, presses; color=:gray, linestyle=:dot)
plot(p1, p2; layout=(2, 1), size=(600, 600))
```

The script [`examples/button_LED.jl`](https://github.com/hurak/HybridSystemsSimulation.jl/blob/main/examples/button_LED.jl) contains the same code.
