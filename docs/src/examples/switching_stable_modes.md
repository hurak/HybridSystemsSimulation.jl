```@meta
CurrentModule = HybridSystemsSimulation
```

# Switching between stable modes

Is stability of the individual dynamics enough for the stability of a hybrid automaton? We answer this question by considering the following hybrid automaton with two modes:

![Hybrid automaton that is unstable due to switching even though the two modes are stable](../figures/switching_between_stable.svg)

The dynamics of the two modes are given by linear state equations ``\dot{\bm x} = A_q \bm x`` with the matrices

```math
A_1 =
\begin{bmatrix}
-1 & -100\\ 10 & -1
\end{bmatrix}, \quad
A_2 =
\begin{bmatrix}
-1 & 10\\ -100 & -1
\end{bmatrix}.
```

We can examine the eigenvalues of the two matrices:

```@example switching_stable
using LinearAlgebra

A1 = [-1.0 -100.0; 10.0 -1.0]
A2 = [-1.0 10.0; -100.0 -1.0]
eigvals(A1), eigvals(A2)
```

Both matrices have only eigenvalues with negative real parts, which means that both modes are stable.

## Implementation

The invariants and the guards are halfplanes bounded by lines through the origin; each guard is complementary to the invariant of its source mode (numerically, all of them are closed halfplanes):

```@example switching_stable
using HybridSystemsSimulation
using HybridSystems, MathematicalSystems, LazySets
using Plots

automaton = GraphAutomaton(2)
add_transition!(automaton, 1, 2, 1)                     # Transition 1: mode 1 -> mode 2
add_transition!(automaton, 2, 1, 2)                     # Transition 2: mode 2 -> mode 1

# Dynamics and invariants. A halfspace {x | a'x ≤ b} is given as HalfSpace(a, b).
mode1 = ConstrainedLinearContinuousSystem(A1, HalfSpace([-0.2, -1.0], 0.0))     # x₂ ≥ -0.2x₁
mode2 = ConstrainedLinearContinuousSystem(A2, HalfSpace([5.0, -1.0], 0.0))      # x₂ ≥ 5x₁

# Guards (and identity reset maps)
guard12 = ConstrainedIdentityMap(2, HalfSpace([0.2, 1.0], 0.0))                 # x₂ ≤ -0.2x₁
guard21 = ConstrainedIdentityMap(2, HalfSpace([-5.0, 1.0], 0.0))                # x₂ ≤ 5x₁

H = HybridSystem(automaton, [mode1, mode2], [guard12, guard21], [AutonomousSwitching()])
nothing # hide
```

## Simulation

The response to the initial state ``\bm x(0) = \begin{bmatrix} 1 & 0 \end{bmatrix}^\top`` in the mode 1:

```@example switching_stable
x0 = [1.0, 0.0]
sol = simulate(H, 1, x0, 0.3)
```

As we can see in the state plane, the hybrid automaton is unstable due to the switching between the two modes. The trajectories of each mode are slowly shrinking spirals close to ellipses elongated along one of the axes (along ``x_1`` for the mode 1, along ``x_2`` for the mode 2, with the ratio of the semi-axes ``\sqrt{10}``). The switching lines are placed so that each mode is active only while its trajectory moves from the short semi-axis towards the long one, hence the state grows in both modes, much faster than the slow contraction.

```@example switching_stable
x1min, x1max = extrema(x[1] for segment in segments(sol) for x in state_values(segment))
p = plot(sol; idxs=(1, 2), lw=2)
plot!(p, [x1min, 0.0], -0.2 .* [x1min, 0.0]; color=:black, ls=:dash, label="switching 1 → 2: x₂ = -0.2x₁")
plot!(p, [0.0, x1max], 5.0 .* [0.0, x1max]; color=:gray, ls=:dash, label="switching 2 → 1: x₂ = 5x₁")
scatter!(p, [x0[1]], [x0[2]]; color=:black, label="initial state")
plot!(p; xlabel="x₁", ylabel="x₂", size=(600, 600))
```

The norm of the state grows by a factor of about 2.5 with each switch:

```@example switching_stable
[norm(j.state_before) for j in jumps(sol)]
```

The complete code is also available as the script [`examples/switching_stable_modes.jl`](https://github.com/hurak/HybridSystemsSimulation.jl/blob/main/examples/switching_stable_modes.jl). For the opposite situation, see [Switching between unstable modes](@ref).

*The figure of the automaton is taken from the course [Hybrid systems](https://hurak.github.io/hys/) at the Czech Technical University in Prague.*
