```@meta
CurrentModule = HybridSystemsSimulation
```

# Thermostat

The thermostat is the "hello world" example of a hybrid automaton. It is a device that turns some heater `on` or `off` based on the sensed temperature. The goal is to keep the temperature around, say, 18 °C.

## The hybrid automaton

Naturally, the discrete states (modes) are `on` and `off`. Initially, the heater is `off`:

```math
\mathcal Q = \{\text{on}, \text{off}\}, \quad \mathcal Q_0 = \{\text{off}\}.
```

The only continuous state variable is the temperature ``x``. The initial temperature is not quite certain, say, it is known to be in the interval ``[18, 22]``:

```math
\mathcal X = \mathbb R, \quad \mathcal X_0 = \{x \mid 18 \leq x \leq 22\}.
```

In the two modes, the evolution of the temperature is modelled by two different ODEs, say

```math
f_\text{off}(x) = -0.1x, \quad f_\text{on}(x) = -0.1x + 5.
```

The control logic of the thermostat is captured by the invariants ``\mathcal I`` and the guards ``\mathcal G``. If we just set 18 °C as the threshold, the heater would be switching on and off all the time. We need to introduce some hysteresis. Say, keeping the temperature within the interval ``(18 \pm 2)`` °C is acceptable. Then we can set

```math
\mathcal I(\text{off}) = \{x \mid x > 16\}, \quad \mathcal I(\text{on}) = \{x \mid x < 20\},
```

```math
\mathcal G(\text{off}, \text{on}) = \{x \mid x \leq 16\}, \quad \mathcal G(\text{on}, \text{off}) = \{x \mid x \geq 20\}.
```

The guards are complementary to the invariants of the corresponding modes, which is a common choice to make the model deterministic. Finally, the temperature does not jump, hence the reset maps are identities, ``r(x) = x``.

![Hybrid automaton for a thermostat](../figures/thermostat_automaton.png)

!!! note "Strict and nonstrict inequalities"
    Numerically, the invariants are represented as closed sets (``x \geq 16`` and ``x \leq 20``), and the membership in them is tested with a small tolerance. With the guards complementary to the invariants, the transition is taken (up to the tolerance) exactly when the temperature reaches the threshold, as intended by the model with the strict inequalities.

## Implementation

The automaton is defined using [HybridSystems.jl](https://github.com/blegat/HybridSystems.jl), with the dynamics in the modes and the reset maps given by [MathematicalSystems.jl](https://github.com/JuliaReach/MathematicalSystems.jl) and the sets by [LazySets.jl](https://github.com/JuliaReach/LazySets.jl). The thresholds of the guards are parameters of the function, which we use below to create a nondeterministic version of the automaton:

```@example thermostat
using HybridSystemsSimulation
using HybridSystems, MathematicalSystems, LazySets
using Random, Plots

function thermostat_automaton(; T_on_max=20.0, T_off_min=16.0, T_guard_on2off=20.0, T_guard_off2on=16.0)
    automaton = GraphAutomaton(2)                       # Modes: 1 = on, 2 = off
    add_transition!(automaton, 1, 2, 1)                 # Transition 1: on -> off
    add_transition!(automaton, 2, 1, 2)                 # Transition 2: off -> on

    # Flows and invariants. A halfspace {x | a'x ≤ b} is given as HalfSpace(a, b).
    mode_on = @system(x' = -0.1*x + 5.0, x ∈ HalfSpace([1.0], T_on_max), dim=1)     # x ≤ T_on_max
    mode_off = @system(x' = -0.1*x, x ∈ HalfSpace([-1.0], -T_off_min), dim=1)        # x ≥ T_off_min
    modes = [mode_on, mode_off]

    # Guards (and identity reset maps)
    on2off = ConstrainedIdentityMap(1, HalfSpace([-1.0], -T_guard_on2off))           # x ≥ T_guard_on2off
    off2on = ConstrainedIdentityMap(1, HalfSpace([1.0], T_guard_off2on))             # x ≤ T_guard_off2on

    return HybridSystem(automaton, modes, [on2off, off2on], [AutonomousSwitching()])
end
nothing # hide
```

## Simulation of the deterministic thermostat

The response to the initial temperature 22 °C in the mode `off` (mode 2):

```@example thermostat
H = thermostat_automaton()
sol = simulate(H, 2, [22.0], 30.0)
```

The temperature first drops to 16 °C, and from then on it oscillates between 16 and 20 °C, with the heater switching at the times

```@example thermostat
jump_times(sol)
```

```@example thermostat
plot(sol; lw=2, xlabel="Time (s)", ylabel="Temperature (°C)")
```

## Nondeterministic thermostat

The framework of hybrid automata also allows the invariants and the guards to overlap. For example, with the same invariants as above, but with the guards

```math
\mathcal G(\text{off}, \text{on}) = \{x \mid x \leq 17\}, \quad \mathcal G(\text{on}, \text{off}) = \{x \mid x \geq 19\}.
```

![Hybrid automaton for a thermostat with overlapping invariant and guard sets, which introduces nondeterminism into the model](../figures/thermostat_automaton_nondeterministic.png)

This clearly introduces *nondeterminism* – the response of the system is not uniquely determined. Consider the case when the system is in the mode `off` and the temperature is 16.5 °C. The system can either stay in the mode `off` or switch to the mode `on`. It does not seem a good idea to *program* a thermostat in this way, but it may be useful to have this modelling choice in other situations to represent uncertainty.

One way to handle the nondeterminism in simulations is to decide randomly when to switch, using [`RandomTime`](@ref): the switching time is chosen uniformly from the times at which the guard holds. The responses to a few random initial temperatures from the interval ``[18, 22]``:

```@example thermostat
Hnd = thermostat_automaton(T_guard_on2off=19.0, T_guard_off2on=17.0)
rng = Xoshiro(1234)                                     # A seeded random number generator: reproducible runs
p = plot()
for k in 1:10
    x0 = 18.0 + 4.0 * rand(rng)                         # Initial temperature from [18, 22]
    run = simulate(Hnd, 2, [x0], 30.0; transition_timing=RandomTime(rng))
    k == 1 ? plot!(p, run) : plot!(p, run; label="")    # Legend entries only for the first run
end
hline!(p, [16, 17, 19, 20]; color=:black, ls=:dot, label="")
plot!(p; xlabel="Time (s)", ylabel="Temperature (°C)")  # After the runs (their recipes set default axis labels)
```

Alternatively, the overlapping of the guard and the invariant can be resolved deterministically. With [`Earliest`](@ref) (the default), a transition is taken as soon as it is enabled (this is how the Stateflow simulator works too); with [`Latest`](@ref), only when the state is about to leave the invariant. For the current thermostat automaton, the former keeps the temperature between the thresholds of the guards (17 and 19 °C), the latter between the boundaries of the invariants (16 and 20 °C):

```@example thermostat
p = plot(simulate(Hnd, 2, [22.0], 30.0; transition_timing=Earliest()); lw=2)
hline!(p, [16, 17, 19, 20]; color=:black, ls=:dot, label="")
plot!(p; xlabel="Time (s)", ylabel="Temperature (°C)", title="Earliest")
```

```@example thermostat
p = plot(simulate(Hnd, 2, [22.0], 30.0; transition_timing=Latest()); lw=2)
hline!(p, [16, 17, 19, 20]; color=:black, ls=:dot, label="")
plot!(p; xlabel="Time (s)", ylabel="Temperature (°C)", title="Latest")
```

The complete code is also available as the script [`examples/thermostat.jl`](https://github.com/hurak/HybridSystemsSimulation.jl/blob/main/examples/thermostat.jl).

*The figures of the automata are taken from the course [Hybrid systems](https://hurak.github.io/hys/) at the Czech Technical University in Prague.*
