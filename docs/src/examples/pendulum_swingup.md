```@meta
CurrentModule = HybridSystemsSimulation
```

# Pendulum swing-up

A classical example of a hybrid controller: swinging up a pendulum from the bottom and catching (stabilizing) it in the upright position. No single smooth controller does both tasks well, hence two controllers are used – an energy-based swing-up controller and a linear balancing controller – and the switching between them is governed by a hybrid automaton (this configuration is also referred to as *supervisory control* by some). 

![Hybrid controller that switches between two smooth controllers – a global one (here based on energy shaping) and a local (here linear) one](../figures/local_global_controllers.svg)

Compared to the previous examples, the dynamics in the modes has an input (the torque), which is given to [`simulate`](@ref) as a function of the mode, the state and the time.

## The model of the pendulum

The state variables are the angle ``\theta`` measured from the upright position and the angular velocity ``\omega``. In dimensionless time (with ``g/\ell = 1``), the dynamics is

```math
\dot\theta = \omega, \quad \dot\omega = \sin\theta + u,
```

where the input ``u`` is the torque applied by a motor at the pivot, relative to the maximal torque of the gravity ``mg\ell``. The motor is weak, ``|u| \leq u_\mathrm{max} = 0.25``, hence the pendulum cannot be lifted directly; it must be swung up.

## The controllers

**Swing-up.** The (normalized) energy of the pendulum is ``E = \frac{1}{2}\omega^2 + \cos\theta``; in the upright position at rest ``E = 1``, at the bottom at rest ``E = -1``. Its rate of change is ``\dot E = \omega u``, hence the controller

```math
u = \operatorname{sat}\big(k\,(1 - E)\,\omega\big)
```

with ``k > 0`` (and the saturation at ``\pm u_\mathrm{max}``) increases the energy until it reaches that of the upright position. The pendulum then approaches the upright position along the homoclinic orbit.

**Balancing.** Around the upright position, the linearization ``\ddot\theta = \theta + u`` is stabilized by the state feedback ``u = -K\bm x`` with ``K = (1.5, 1)``, giving the closed-loop characteristic polynomial ``s^2 + s + 0.5``. Again, the input is saturated.

## The hybrid automaton

The automaton has two modes, the swing-up (mode 1) and the balancing (mode 2), with the same dynamics but different inputs:

- **Catch** (mode 1 → mode 2): as soon as the state enters the catch region ``|\theta| \leq 0.1``, ``|\omega| \leq 0.2``, the balancing controller takes over. The invariant of the balancing mode is ``|\theta| \leq 0.5``.
- **Wrapping of the angle** (mode 1 → mode 1): during the swing-up, the angle is kept in ``[-\pi, \pi]`` by self-loops with the reset maps ``\theta^+ = \theta \mp 2\pi`` when the pendulum passes through the bottom. The guards include the direction of the motion (``\theta \geq \pi \land \omega \geq 0`` and ``\theta \leq -\pi \land \omega \leq 0``), otherwise the state just after one wrapping would enable the other one, giving a Zeno execution.

The angle wrapping is another instance of the modelling trick from the [Rimless wheel](@ref): a discrete (topological) feature of the state space is captured by jumps.

!!! note "Input constraints"
    The input constraint ``|u| \leq u_\mathrm{max}`` is part of the systems in the modes (the set ``U``). It is not enforced by the simulation: the controller must respect it (here by the saturation). The simulation only checks it at the time steps of the solver and warns if it is violated.

## Implementation

The dynamics is nonlinear, hence it is given by a nonlinear system with an input – called (a bit confusingly) black-box in [MathematicalSystems.jl](https://github.com/JuliaReach/MathematicalSystems.jl) – with the state constraint set (the invariant) and the input constraint set:

```@example pendulum_swingup
using HybridSystemsSimulation
using HybridSystems, MathematicalSystems, LazySets
using LinearAlgebra
using Plots

function pendulum_automaton(; u_max=0.25, catch_region=Hyperrectangle([0.0, 0.0], [0.1, 0.2]))
    f(x, u) = [x[2], sin(x[1]) + u[1]]
    U = Interval(-u_max, u_max)

    # Mode 1 (swing-up): the angle is kept in [-π, π] by wrapping it at the bottom. Mode 2 (balancing): |θ| ≤ 0.5.
    swingup = ConstrainedBlackBoxControlContinuousSystem(f, 2, 1, HPolyhedron([HalfSpace([1.0, 0.0], 1.0π),
                                                                              HalfSpace([-1.0, 0.0], 1.0π)]), U)
    balancing = ConstrainedBlackBoxControlContinuousSystem(f, 2, 1, HPolyhedron([HalfSpace([1.0, 0.0], 0.5),
                                                                                HalfSpace([-1.0, 0.0], 0.5)]), U)

    automaton = GraphAutomaton(2)
    add_transition!(automaton, 1, 2, 1)     # Catch: the state enters the catch region around the upright position.
    add_transition!(automaton, 1, 1, 2)     # Wrap the angle from π to -π (passing the bottom counterclockwise) ...
    add_transition!(automaton, 1, 1, 3)     # ... and from -π to π (clockwise).
    resets = [ConstrainedIdentityMap(2, catch_region),
              ConstrainedAffineMap(Matrix(1.0I, 2, 2), [-2π, 0.0],
                                   HPolyhedron([HalfSpace([-1.0, 0.0], -1.0π), HalfSpace([0.0, -1.0], 0.0)])),
              ConstrainedAffineMap(Matrix(1.0I, 2, 2), [2π, 0.0],
                                   HPolyhedron([HalfSpace([1.0, 0.0], -1.0π), HalfSpace([0.0, 1.0], 0.0)]))]
    return HybridSystem(automaton, [swingup, balancing], resets, [AutonomousSwitching()])
end

H = pendulum_automaton()
nothing # hide
```

The controller is a single function of the mode `q`, the state `x` and the time `t` (unused here), for the whole automaton:

```@example pendulum_swingup
energy(x) = x[2]^2 / 2 + cos(x[1])

function controller(q, x, t; u_max=0.25, k=1.0, K=[1.5, 1.0])
    u = q == 1 ? k * (1 - energy(x)) * x[2] : -dot(K, x)
    return clamp(u, -u_max, u_max)
end
nothing # hide
```

## Simulation

Starting slightly off the bottom, at rest:

```@example pendulum_swingup
sol = simulate(H, 1, [π - 0.1, 0.0], 25.0; input=controller)
```

The pendulum swings three times, passing through the bottom four times (the wrapping of the angle), before it is caught with the energy close to that of the upright position:

```@example pendulum_swingup
jumps(sol)
```

```@example pendulum_swingup
energy(jumps(sol)[end].state_before)
```

The phase portrait shows the energy pumping (the jumps of the wrapping are not shown):

```@example pendulum_swingup
plot(sol; idxs=(1, 2), show_jumps=false, lw=2, xlabel="θ (rad)", ylabel="ω (rad per unit time)")
```

The state and the input as functions of time; the input is plotted with `variable=:input`:

```@example pendulum_swingup
p1 = plot(sol; labels=["θ" "ω"], lw=2)
plot!(p1; xlabel="Dimensionless time", ylabel="θ (rad), ω (rad per unit time)")
p2 = plot(sol; variable=:input, lw=2)
plot!(p2; xlabel="Dimensionless time", ylabel="u")
plot(p1, p2; layout=(2, 1), size=(600, 600))
```

The swing-up controller saturates most of the time (bang-bang like), and the input jumps at the catch, where the controllers switch. The input at a given time is also available by [`input_value`](@ref):

```@example pendulum_swingup
input_value(sol, 20.0)
```

The complete code is also available as the script [`examples/pendulum_swingup.jl`](https://github.com/hurak/HybridSystemsSimulation.jl/blob/main/examples/pendulum_swingup.jl).
