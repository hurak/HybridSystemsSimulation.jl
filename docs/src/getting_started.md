```@meta
CurrentModule = HybridSystemsSimulation
```

# Getting started

## Installation

The package is not yet registered. Install it from GitHub, together with the packages needed to define hybrid automata (and Plots.jl for plotting):

```julia
using Pkg
Pkg.add(url="https://github.com/hurak/HybridSystemsSimulation.jl")
Pkg.add(["HybridSystems", "MathematicalSystems", "LazySets", "Plots"])
```

## Defining a hybrid automaton

A hybrid automaton is defined as a `HybridSystem` from [HybridSystems.jl](https://github.com/blegat/HybridSystems.jl), which consists of

- an **automaton** – the graph of the modes (discrete states, locations) and the transitions between them. For a `GraphAutomaton`, the modes are numbered `1, 2, …`, and each transition is added by `add_transition!(automaton, source, target, label)`. The labels are integers; they are used as priorities by [`FirstTransition`](@ref);
- the **dynamics** and the **invariants** – each mode has its dynamics, the flow `ẋ = f_q(x)` of the continuous state within the mode, and its invariant, the set of states in which the automaton can stay in the mode. In HybridSystems.jl, both are given by a single continuous-time system from [MathematicalSystems.jl](https://github.com/JuliaReach/MathematicalSystems.jl) per mode: the system gives the dynamics, and its state constraint set is the invariant. Supported are linear (`ẋ = Ax`), affine (`ẋ = Ax + c`) and nonlinear – called (a bit confusingly) black-box in that package – (`ẋ = f(x)`) systems, with or without state constraints (an unconstrained system has the whole state space as its invariant), and the same types of systems with inputs (`ẋ = Ax + Bu`, `ẋ = Ax + Bu + c`, `ẋ = f(x, u)`, see [Inputs](@ref)). The invariants must be polyhedral;
- the **guard sets** and the **reset maps** – each transition has a guard, the set of states in which the transition can be taken, and a reset map, which gives the state after the jump, `x⁺ = r(x)`. In HybridSystems.jl, both are given by a single map from MathematicalSystems.jl per transition (in the order in which the transitions were added): the map is the reset, and its state constraint set is the guard. Guards can be any sets from [LazySets.jl](https://github.com/JuliaReach/LazySets.jl), not only polyhedral ones. If the state does not change at the jump (no reset), the map is the identity constrained to the guard, `ConstrainedIdentityMap(n, G)`; an unconstrained map (such as `IdentityMap`) has a guard that always holds;
- the switchings – `AutonomousSwitching()` for the autonomous automata considered here.

### From the textbook definition to the implementation

In textbooks (and in the [lecture notes](https://hurak.github.io/hys) from which this package originates), an autonomous hybrid automaton is defined as a tuple ``\mathcal{H} = \{\mathcal Q, \mathcal Q_0, \mathcal X, \mathcal X_0, f, \mathcal I, \mathcal E, \mathcal G, \mathcal R\}``. Its components map to the implementation as follows:

| Component | Meaning | In HybridSystems.jl and this package |
|:-- |:-- |:-- |
| ``\mathcal Q`` | modes (discrete states, locations) | the nodes `1, 2, …` of the `GraphAutomaton` |
| ``\mathcal Q_0``, ``\mathcal X_0`` | initial modes and continuous states | a single initial mode `q0` and state `x0` given to [`simulate`](@ref) (a single execution) |
| ``\mathcal X`` | continuous state space | ``\mathbb R^n``, with ``n`` the state dimension of the systems |
| ``f`` | dynamics (vector field) of each mode | the dynamics of the system of the mode |
| ``\mathcal I`` | invariant (domain) of each mode | the state constraint set of the system of the mode |
| ``\mathcal E`` | transitions (edges of the graph) | the transitions added by `add_transition!` |
| ``\mathcal G`` | guard of each transition | the state constraint set of the reset map of the transition |
| ``\mathcal R`` | reset of each transition | the reset map of the transition |

The pairing of the dynamics with the invariant, and of the reset with the guard, follows from how MathematicalSystems.jl represents systems and maps with constraints: a constrained system is defined only on its state constraint set, and a constrained map only on its constraint set. This fits the meaning of the components well: the dynamics of a mode applies only within its invariant, and the reset of a transition is applied only to states in its guard. The pairing is thus a matter of the data structures, not a difference from the textbook definition.

For example, a thermostat with the modes `on` (heating) and `off` (cooling) keeping the temperature between 16 and 20 °C (see the [Thermostat](@ref) example for more):

```@example getting_started
using HybridSystemsSimulation
using HybridSystems, MathematicalSystems, LazySets

automaton = GraphAutomaton(2)                           # Modes: 1 = on, 2 = off
add_transition!(automaton, 1, 2, 1)                     # Transition 1: on -> off
add_transition!(automaton, 2, 1, 2)                     # Transition 2: off -> on

# Flows and invariants. A halfspace {x | a'x ≤ b} is given as HalfSpace(a, b).
mode_on = @system(x' = -0.1*x + 5.0, x ∈ HalfSpace([1.0], 20.0), dim=1)    # x ≤ 20
mode_off = @system(x' = -0.1*x, x ∈ HalfSpace([-1.0], -16.0), dim=1)       # x ≥ 16

# Guards (and identity reset maps)
on2off = ConstrainedIdentityMap(1, HalfSpace([-1.0], -20.0))               # x ≥ 20
off2on = ConstrainedIdentityMap(1, HalfSpace([1.0], 16.0))                 # x ≤ 16

H = HybridSystem(automaton, [mode_on, mode_off], [on2off, off2on], [AutonomousSwitching()])
nothing # hide
```

## Simulating

[`simulate`](@ref) computes a single execution from an initial mode and an initial continuous state on a given time interval (a number `tf` stands for `(0, tf)`):

```@example getting_started
sol = simulate(H, 2, [22.0], 30.0)                      # From the mode 2 (off) at 22 °C, for 30 s
```

## Working with the solution

The result is a [`HybridSolution`](@ref). It can be evaluated at any time `t`; at the time of a jump, the state after the jump is returned. At the hybrid time `(t, j)`, that is, at the time `t` after exactly `j` jumps, the state before and after a jump can be distinguished:

```@example getting_started
sol(10.0), sol(first(jump_times(sol)), 0), sol(first(jump_times(sol)), 1)
```

Further information is available through accessor functions:

```@example getting_started
visited_modes(sol)
```

```@example getting_started
jump_times(sol)
```

```@example getting_started
final_mode(sol), final_state(sol), termination(sol)
```

The individual [`Segment`](@ref)s (one per visited mode) and [`Jump`](@ref)s are available by [`segments`](@ref) and [`jumps`](@ref). Each jump records the time, the transition, the modes before and after it, and the states before and after the reset:

```@example getting_started
first(jumps(sol))
```

The simulation stops at the final time, or earlier if it is blocked (the state is about to leave the invariant, but no transition is enabled) or after the maximum number of jumps `maxjumps` (which may indicate Zeno behavior, see the [Bouncing ball](@ref) example). The reason is given by [`termination`](@ref) (see [`Termination`](@ref)); in the latter two cases, a warning is also issued (unless `verbose=false`).

## Resolving the nondeterminism

The invariant of a mode tells how long the automaton *can* stay in the mode, the guard of a transition when the transition *can* be taken. If the guards are complementary to the invariants (as in the thermostat above), the automaton is deterministic: a transition is enabled exactly when the state is about to leave the invariant. If they overlap, a transition can be taken at various times, and several transitions can be enabled at the same time. Two keyword arguments of [`simulate`](@ref) decide what happens then:

| Keyword argument | Decides | Options |
|:-- |:-- |:-- |
| `transition_timing` | when to take a transition | [`Earliest()`](@ref Earliest) (default): as soon as one is enabled (eager or urgent semantics, as in Stateflow); [`Latest()`](@ref Latest): as late as possible, when the state is about to leave the invariant (lazy semantics); [`RandomTime(rng)`](@ref RandomTime): at a random time when one is enabled |
| `transition_choice` | which transition, if several are enabled | [`FirstTransition()`](@ref FirstTransition) (default): the one with the lowest label; [`RandomTransition(rng)`](@ref RandomTransition): a random one |

With the defaults, simulations are deterministic. With `RandomTime` and `RandomTransition`, passing a random number generator with a seed (such as `Xoshiro(1234)` from the Random standard library) makes them reproducible. The [Thermostat](@ref) example compares the options.

## Inputs

The systems in the modes can have inputs, `ẋ = f_q(x, u)`, for instance a control input. The input is then given to [`simulate`](@ref) by the keyword argument `input`, a single function `input(q, x, t)` of the mode `q`, the state `x` and the time `t` for the whole automaton. This covers a state feedback (possibly different in each mode), an open-loop input signal `u(t)`, and their combinations. The input is a vector (a scalar is converted to a vector with a single element).

For example, the thermostat above with the heating power as the input `u`, which fluctuates around 5 when the heating is on, and is 0 when it is off:

```@example getting_started
U = Interval(0.0, 10.0)                                 # admissible inputs (the heating power)
mode_on = ConstrainedLinearControlContinuousSystem([-0.1;;], [1.0;;], HalfSpace([1.0], 20.0), U)
mode_off = ConstrainedLinearControlContinuousSystem([-0.1;;], [1.0;;], HalfSpace([-1.0], -16.0), U)
H_u = HybridSystem(automaton, [mode_on, mode_off], [on2off, off2on], [AutonomousSwitching()])

heating_power(q, x, t) = q == 1 ? 5.0 + sin(t) : 0.0
sol_u = simulate(H_u, 2, [22.0], 30.0; input=heating_power)
```

The input at a given time is returned by [`input_value`](@ref), and it is plotted with `variable=:input` (see below):

```@example getting_started
input_value(sol_u, 10.0)
```

The input constraints (the set ``U`` of the systems with input constraints) are not enforced by the simulation, but checked at the time steps of the solver; a violation is reported by a warning. If the reset maps have inputs (such as `ConstrainedLinearControlMap`), they are applied to the state and the input just before the jump. A discontinuous input signal should be accompanied by the times of its discontinuities passed to the solver (the keyword argument `tstops`), for the accuracy of the solution. The [Pendulum swing-up](@ref) example shows a hybrid controller.

## External events

Besides the (continuous) inputs `u` entering the dynamics, a hybrid automaton can have inputs of another kind: external *events*, such as pressing a button. They are discrete inputs – each is given by a name and the time at which it occurs – and they trigger transitions. In the textbook definition, the transitions are labelled by the events – also *symbols* – from some set (an alphabet) ``\Sigma``, e.g. ``(\mathrm{off}, \mathrm{press}, \mathrm{dim}) \in \mathcal{E}``; a transition is taken when its event occurs and its guard holds.

The transitions triggered by events are declared by their event names, given by the vector `H.ext[:events]` (the extension field of the `HybridSystem`), indexed like the reset maps (by the labels of the transitions given to `add_transition!`), with `nothing` for the transitions triggered by their guards only (the autonomous ones, as all transitions so far). The labels of the transitions themselves cannot serve as event names: in HybridSystems.jl they index the reset maps (and the guards), hence transitions with the same event but different guards or resets need different labels.

For example, the thermostat above with a button `toggle` overriding the automatic control: pressing it switches the heating off at any temperature, and on if the temperature is not above 20 °C (the invariant of the mode `on`):

```@example getting_started
automaton_e = GraphAutomaton(2)
add_transition!(automaton_e, 1, 2, 1)                   # Transition 1: on -> off (autonomous)
add_transition!(automaton_e, 2, 1, 2)                   # Transition 2: off -> on (autonomous)
add_transition!(automaton_e, 1, 2, 3)                   # Transition 3: on -> off by the button
add_transition!(automaton_e, 2, 1, 4)                   # Transition 4: off -> on by the button
toggle_off = ConstrainedIdentityMap(1, Universe(1))                        # any x
toggle_on = ConstrainedIdentityMap(1, HalfSpace([1.0], 20.0))              # x ≤ 20
H_e = HybridSystem(automaton_e, [mode(H, 1), mode(H, 2)], [on2off, off2on, toggle_off, toggle_on],  # modes of H
                   [AutonomousSwitching(), AutonomousSwitching(), ControlledSwitching(), ControlledSwitching()])
H_e.ext[:events] = [nothing, nothing, :toggle, :toggle]
nothing # hide
```

(The `switchings` describe the nature of the transitions for the readers of the model; the simulation uses only the event names.) The events are given to [`simulate`](@ref) by the keyword argument `events` as a *timed word*, a vector of pairs `(time, event)` sorted by time, or as one vector of times per event, e.g. `(toggle=[0.5, 1.5, 12.0, 20.0],)`:

```@example getting_started
sol_e = simulate(H_e, 2, [22.0], 30.0; events=[(0.5, :toggle), (1.5, :toggle), (12.0, :toggle), (20.0, :toggle)])
```

Each jump records the event that triggered it (`nothing` for the autonomous ones):

```@example getting_started
[(jump.time, jump.event) for jump in jumps(sol_e)][1:4]
```

The press at ``t = 0.5`` came when the temperature was still above 20 °C, so the guard of the transition was false. Such an event is ignored, as by the real system (a press of a button that does nothing), but it is recorded, which helps when studying an execution:

```@example getting_started
ignored_events(sol_e)
```

The rules:

- At the time of an event, a transition triggered by it is taken if its guard holds; if several are enabled, `transition_choice` decides. The `transition_timing` applies only to the autonomous transitions. An event that triggers no transition is ignored (and recorded).
- Each event triggers at most one jump. Simultaneous events are processed one by one in their order in `events`, each in the mode current at that moment.
- If an autonomous transition and an event occur at the same time, the autonomous transition is taken first, and the event is then processed in the mode it leads to.
- Events before the initial time, and at or after the final time, are not processed.
- The times of the events are given to the solver as stops (`tstops`), hence the jumps occur exactly at these times.

In the plots, the events are marked (see below). A complete example is the [Button-controlled LED](@ref), whose transitions are all triggered by events.

## Plotting

With [Plots.jl](https://github.com/JuliaPlots/Plots.jl) loaded, a solution can be plotted by `plot` (and added to an existing plot by `plot!`). The segments are colored by the mode, the jumps are shown as dashed gray lines:

```@example getting_started
using Plots
plot(sol; lw=2, xlabel="Time (s)", ylabel="Temperature (°C)")
```

For states with several components, `idxs` selects the components to plot against time (`idxs=[1, 3]`), or two components for a phase portrait (`idxs=(1, 2)`); see the [Bouncing ball](@ref) example and the section Plotting in the documentation of [`HybridSolution`](@ref).

The input (of a simulation with an input, see [Inputs](@ref)) is plotted with `variable=:input`:

```@example getting_started
plot(sol_u; variable=:input, lw=2, xlabel="Time (s)", ylabel="Heating power")
```

The external events (of a simulation with events, see [External events](@ref)) are marked by filled markers at the jumps they triggered, and by hollow gray ones where they were ignored (each event name by its own marker shape; `show_events=false` hides them):

```@example getting_started
plot(sol_e; lw=2, mode_labels=["on", "off"], xlabel="Time (s)", ylabel="Temperature (°C)", legend=:topright)
```

## Solver options

The flows within the modes are computed by an ODE solver for [SciMLBase.jl](https://github.com/SciML/SciMLBase.jl), by default `Tsit5()` with the tolerances `abstol=1e-10` and `reltol=1e-10`. Another solver can be passed as `alg` (for example, `Rodas5P()` from OrdinaryDiffEq.jl for stiff dynamics), and any other keyword arguments of [`simulate`](@ref) are passed to the solver.

## How the simulation works

Starting in the initial mode with the initial continuous state, [`simulate`](@ref) repeats the following steps:

1. **Check** that the state lies in the invariant of the current mode.
2. **Flow:** integrate the dynamics of the mode until the state is about to leave the invariant, or until the final time. Leaving the invariant is detected as a zero crossing of a constraint of the (polyhedral) invariant by the event detection of the ODE solver.
3. **Find the enabling windows:** the time intervals during which the guard of some outgoing transition holds. The membership of the state in the guards is tested at the time steps of the solver (and several points in between, evaluated by the interpolation provided by the solver); the times at which the membership changes are then located by bisection.
4. **When:** decide the time of the transition from the enabling windows according to `transition_timing`, or stay in the mode until the end of the flow. If the state is forced to leave the invariant and no transition is enabled, the simulation is blocked.
5. **Which:** out of the transitions enabled at that time, choose one according to `transition_choice`.
6. **Jump:** apply the reset map of the transition to the state, and continue from step 1 in the target mode.

No transition is taken at the final time itself. The membership of the state in the invariants and guards is tested with a small tolerance, see [Tolerances](@ref). Enabling windows shorter than the spacing of the sample times (`interp_points=10` points per step of the solver) can be missed, as in any event detection based on sampling.

## Tolerances

The simulation computes the states only approximately, and the boundaries of the invariants and guards are where it matters most. The flow is stopped by the event detection of the ODE solver only near the boundary of the invariant, slightly inside or slightly outside, and the guards of the outgoing transitions are then tested at that state. Typically, the guard of a transition is the complement of the invariant (as in the [Thermostat](@ref) example), so it contains the boundary of the invariant, but not the states slightly inside. Tested exactly, such a guard could fail at the state where the flow stopped, and the simulation would be blocked, although the model is not.

Therefore, the membership in the invariants and guards is tested with the tolerance `tol` (a keyword argument of [`simulate`](@ref), `1e-8` by default). A polyhedral set is considered to contain also the states outside it at the distance at most

```math
\mathrm{tol}\cdot\max(1, \|x\|)
```

from (any of) its bounding hyperplanes. That is, a state ``x`` satisfies a constraint ``a^\top x \leq b`` if ``a^\top x - b \leq \mathrm{tol}\cdot\|a\|\cdot\max(1, \|x\|)``. The flow is stopped when the state leaves the invariant by this distance (not when it reaches the boundary). The state at the end of the flow is thus within the tolerance in the invariant, and since it is outside the invariant or at its boundary, it is also within the tolerance in a guard that is the complement of the invariant.

Some consequences:

- **Closed sets.** The invariants and guards are effectively closed (and slightly enlarged), even if the model is formulated with strict inequalities. For instance, in the [Bouncing ball](@ref) example the ball penetrates the table by a tiny distance before it bounces.
- **Relative for large states.** The tolerance is absolute for states smaller than 1 and relative for larger ones. The numerical errors grow with the magnitude of the state, and so does the uncertainty of the time at which the boundary is crossed: an absolute tolerance would be too small for large states. In the [Switching between stable modes](@ref) example, the state grows to ``\|x\| \approx 4\cdot 10^{7}`` at ``t = 1``, and an absolute tolerance of ``10^{-8}`` would block the simulation falsely. With the relative tolerance, it runs to ``\|x\| \approx 10^{24}`` and beyond.
- **Independent of the scaling of the constraints.** The tolerance is a distance in the state space, so the constraints ``x_1 \leq 1`` and ``1000x_1 \leq 1000`` are treated the same.
- **Units.** The distance mixes the components of the state, so it is meaningful only if the components are of comparable magnitudes (or scaled to be).
- **Non-polyhedral sets** (such as `Ball2` from LazySets.jl), which can only be used as guards, are tested by `∈` from LazySets.jl with its own default tolerance; `tol` does not apply to them.

The tolerance `tol` is distinct from the tolerances `abstol` and `reltol` of the ODE solver (see [Solver options](@ref)), which control the accuracy of the flow itself. The solver tolerances should be tighter than `tol`, otherwise the errors of the flow, rather than `tol`, decide whether a state at the boundary is inside. With the default values (`abstol=1e-10`, `reltol=1e-10` and `tol=1e-8`), this is the case.
