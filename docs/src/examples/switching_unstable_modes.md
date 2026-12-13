```@meta
CurrentModule = HybridSystemsSimulation
```

# Switching between unstable modes

Can the individual dynamics be unstable while the hybrid automaton is stable? This question we also answer by means of an example. Consider the following hybrid automaton:

![Hybrid automaton that is stable thanks to switching even though the two modes are unstable](../figures/switching_between_unstable.png)

The matrices that parameterize the linear state equations ``\dot{\bm x} = A_q \bm x`` of the two modes are given by

```math
A_1 =
\begin{bmatrix}
1 & -100\\ 10 & 1
\end{bmatrix}, \quad
A_2 =
\begin{bmatrix}
1 & 10\\ -100 & 1
\end{bmatrix}.
```

By examining the eigenvalues of the two matrices:

```@example switching_unstable
using LinearAlgebra

A1 = [1.0 -100.0; 10.0 1.0]
A2 = [1.0 10.0; -100.0 1.0]
eigvals(A1), eigvals(A2)
```

we can conclude that both modes are unstable.

## Implementation

```@example switching_unstable
using HybridSystemsSimulation
using HybridSystems, MathematicalSystems, LazySets
using Plots

automaton = GraphAutomaton(2)
add_transition!(automaton, 1, 2, 1)                     # Transition 1: mode 1 -> mode 2
add_transition!(automaton, 2, 1, 2)                     # Transition 2: mode 2 -> mode 1

# Dynamics and invariants. A halfspace {x | a'x ≤ b} is given as HalfSpace(a, b).
mode1 = ConstrainedLinearContinuousSystem(A1, HalfSpace([-1.0, -1.0], 0.0))     # x₂ ≥ -x₁
mode2 = ConstrainedLinearContinuousSystem(A2, HalfSpace([0.0, -1.0], 0.0))      # x₂ ≥ 0

# Guards (and identity reset maps)
guard12 = ConstrainedIdentityMap(2, HalfSpace([1.0, 1.0], 0.0))                 # x₂ ≤ -x₁
guard21 = ConstrainedIdentityMap(2, HalfSpace([0.0, 1.0], 0.0))                 # x₂ ≤ 0

H = HybridSystem(automaton, [mode1, mode2], [guard12, guard21], [AutonomousSwitching()])
nothing # hide
```

## Simulation

The response to the initial state ``\bm x(0) = \begin{bmatrix} 1 & 1 \end{bmatrix}^\top`` in the mode 1:

```@example switching_unstable
x0 = [1.0, 1.0]
sol = simulate(H, 1, x0, 2.0)
```

As we can see in the state plane, the hybrid automaton is stable thanks to the switching between the two modes.

```@example switching_unstable
x1min, x1max = extrema(x[1] for segment in segments(sol) for x in state_values(segment))
p = plot(sol; idxs=(1, 2), lw=2)
plot!(p, [x1min, 0.0], -1.0 .* [x1min, 0.0]; color=:black, ls=:dash, label="switching 1 → 2: x₂ = -x₁")
plot!(p, [0.0, x1max], [0.0, 0.0]; color=:gray, ls=:dash, label="switching 2 → 1: x₂ = 0")
scatter!(p, [x0[1]], [x0[2]]; color=:black, label="initial state")
plot!(p; xlabel="x₁", ylabel="x₂", size=(600, 600), legend=:topleft)
```

The state converges to the origin:

```@example switching_unstable
norm(final_state(sol))
```

The lesson learnt from this and the previous example ([Switching between stable modes](@ref)) is that when it comes to stability, hybrid systems can be rather non-intuitive. We need a systematic and rigorous framework for formulating and solving problems related to stability of hybrid systems.

The complete code is also available as the script [`examples/switching_unstable_modes.jl`](https://github.com/hurak/HybridSystemsSimulation.jl/blob/main/examples/switching_unstable_modes.jl).

*The figure of the automaton is taken from the course [Hybrid systems](https://hurak.github.io/hys/) at the Czech Technical University in Prague.*
