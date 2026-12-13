```@meta
CurrentModule = HybridSystemsSimulation
```

# Bouncing ball

A ball is falling from some initial nonzero height above the table. After hitting the table, it bounces back, losing a portion of its energy (the deformation is not perfectly elastic). Unlike the [Thermostat](@ref), this example features a nontrivial (non-identity) reset map, and its executions are Zeno.

![Bouncing ball](../figures/bouncing_ball.svg)

## The hybrid automaton

With the height ``x_1`` and the velocity ``x_2`` of the ball as the state variables, the state equation during the free fall is

```math
\dot{\bm x}(t) = \begin{bmatrix} x_2(t) \\ -g \end{bmatrix},
```

while the initial state is ``\bm x(0) = \begin{bmatrix} 10 & 0 \end{bmatrix}^\top``.

But how can we model what happens during and after the collision? A high-fidelity model would be complicated, involving partial differential equations to model the deformation of the ball and the table. These complexities can be avoided with a simpler model assuming that immediately after the collision the sign of the velocity abruptly (discontinuously) changes, and at the same time the ball loses a portion of its energy.

When modelling this using a hybrid automaton, it turns out that we only need a single mode. The crucial feature of the model is then the nontrivial reset map of the single transition (a self-loop):

![Hybrid automaton for the bouncing ball](../figures/bouncing_ball_automaton.svg)

For completeness, here are the individual components of the hybrid automaton:

```math
\mathcal{Q} = \{q\}, \quad \mathcal{Q}_0 = \{q\}, \quad \mathcal{X} = \mathbb R^2, \quad \mathcal{X}_0 = \left\{\begin{bmatrix} 10 \\ 0 \end{bmatrix}\right\},
```

```math
f(\bm x) = \begin{bmatrix} x_2 \\ -g \end{bmatrix}, \quad \mathcal{I}(q) = \{\bm x \in \mathbb R^2 \mid x_1 > 0 \lor (x_1 = 0 \land x_2 \geq 0)\},
```

```math
\mathcal{E} = \{(q, q)\}, \quad \mathcal{G}(q, q) = \{\bm x \in \mathbb R^2 \mid x_1 = 0 \land x_2 < 0\}, \quad r((q, q), \bm x) = \begin{bmatrix} x_1 \\ -\gamma x_2 \end{bmatrix},
```

where ``\gamma`` is the coefficient of restitution (e.g., ``\gamma = 0.9``).

!!! note "The invariant and the guard in the numerical model"
    The invariant ``\mathcal I(q)`` above is not closed: the ball must leave the mode as soon as it touches the table while falling, without penetrating it. Numerically, sets are defined by nonstrict inequalities, hence the implementation below uses the closure ``x_1 \geq 0`` as the invariant, and the guard ``x_1 \leq 0 \land x_2 \leq 0``. Leaving the invariant is then detected when the ball penetrates the table by a tiny distance (the tolerance `tol⋅max(1, ‖x‖)`, with `tol` ``10^{-8}`` by default), which is negligible.

    The condition on the velocity in the guard matters: right after the impact, the ball is still on the table (``x_1 = 0``), but with ``x_2 > 0`` the guard does not hold, so the ball takes off. With the guard ``x_1 \leq 0`` only, the transition would remain enabled after the impact, and the ball would "bounce" again and again at the same time instant, with the velocity flipping its sign each time.

## Implementation

```@example bouncing_ball
using HybridSystemsSimulation
using HybridSystems, MathematicalSystems, LazySets
using Plots

function bouncing_ball_automaton(; g=9.81, γ=0.9)       # γ: the coefficient of restitution
    automaton = GraphAutomaton(1)                       # A single mode ...
    add_transition!(automaton, 1, 1, 1)                 # ... and a single transition (a self-loop).

    # Flow x₁' = x₂, x₂' = -g, with the invariant x₁ ≥ 0 (as a halfspace -x₁ ≤ 0).
    flight = ConstrainedAffineContinuousSystem([0.0 1.0; 0.0 0.0], [0.0, -g], HalfSpace([-1.0, 0.0], 0.0))

    # Guard x₁ ≤ 0 ∧ x₂ ≤ 0, reset (x₁, x₂) ↦ (x₁, -γx₂).
    guard = HPolyhedron([HalfSpace([1.0, 0.0], 0.0), HalfSpace([0.0, 1.0], 0.0)])
    impact = ConstrainedLinearMap([1.0 0.0; 0.0 -γ], guard)

    return HybridSystem(automaton, [flight], [impact], [AutonomousSwitching()])
end
nothing # hide
```

## Simulation

```@example bouncing_ball
g, γ = 9.81, 0.9
H = bouncing_ball_automaton(; g, γ)
sol = simulate(H, 1, [10.0, 0.0], 20.0)
```

Each jump records the states before and after the reset. At the first impact, the velocity changes from ``-\sqrt{2 g x_1(0)}`` to ``\gamma \sqrt{2 g x_1(0)}``:

```@example bouncing_ball
first_impact = first(jumps(sol))
first_impact.time, first_impact.state_before, first_impact.state_after
```

The height and the velocity of the ball (plotted separately by selecting the components by `idxs`); the jumps of the velocity at the impacts are shown by the dashed lines:

```@example bouncing_ball
p1 = plot(sol; idxs=1, legend=false)
plot!(p1; xlabel="Time (s)", ylabel="Height (m)")
p2 = plot(sol; idxs=2, legend=false)
plot!(p2; xlabel="Time (s)", ylabel="Velocity (m/s)")
plot(p1, p2; layout=(2, 1), size=(600, 500))
```

The phase portrait (the velocity against the height) is obtained with `idxs=(1, 2)`:

```@example bouncing_ball
plot(sol; idxs=(1, 2), legend=false, xlabel="Height (m)", ylabel="Velocity (m/s)")
```

## Zeno behavior

The first impact occurs at ``t_1 = \sqrt{2x_1(0)/g}``. After each impact, the velocity is ``\gamma`` times smaller, and so is the duration of the following flight. The impacts thus accumulate at the finite *Zeno time*

```math
t_\infty = t_1 + 2t_1\gamma + 2t_1\gamma^2 + \cdots = t_1\left(1 + \frac{2\gamma}{1-\gamma}\right).
```

An execution of the model cannot be continued beyond ``t_\infty``: infinitely many jumps would be needed to get there. In simulations, this shows as an ever-growing number of jumps within ever-shorter time intervals; the simulation then stops after the maximum number of jumps `maxjumps` with the reason [`Termination.MaxJumps`](@ref Termination) (and a warning, which we suppress here by `verbose=false`):

```@example bouncing_ball
t1 = sqrt(2 * 10.0 / g)
t_zeno = t1 * (1 + 2γ / (1 - γ))
sol_zeno = simulate(H, 1, [10.0, 0.0], 40.0; maxjumps=100, verbose=false)
termination(sol_zeno), last(jump_times(sol_zeno)), t_zeno
```

The complete code is also available as the script [`examples/bouncing_ball.jl`](https://github.com/hurak/HybridSystemsSimulation.jl/blob/main/examples/bouncing_ball.jl).

*The figures are taken from the course [Hybrid systems](https://hurak.github.io/hys/) at the Czech Technical University in Prague.*
