```@meta
CurrentModule = HybridSystemsSimulation
```

# Rimless wheel

A simple mechanical model that is occasionally used in the walking robot community is the rimless wheel rolling down a declined plane. Compared to the [Bouncing ball](@ref), both the dynamics and the reset map are nonlinear here, and the state is extended by a discrete-valued (integer) variable.

![Rimless wheel](../figures/rimless_wheel.svg)

## The hybrid automaton

The wheel has six spokes and no rim. It rotates about the tip of the spoke touching the ground (the stance spoke), like an inverted pendulum. The state variables are the angle ``\theta`` of the stance spoke (measured from the normal to the slope), the angular velocity ``\omega``, and the index ``s \in \{0, 1, \ldots, 5\}`` of the stance spoke. With the slope ``\alpha``, the dynamics (in dimensionless time, with ``g/\ell = 1``, where ``\ell`` is the length of the spokes) is

```math
\dot\theta = \omega, \quad \dot\omega = \sin(\theta + \alpha).
```

When the angle reaches ``\pi/6`` (half of the angle between two neighboring spokes), the next spoke hits the ground and becomes the stance spoke: its angle is ``-\pi/6``, and the angular velocity drops to ``\gamma\omega`` due to the impact (for the mass concentrated in the hub, the conservation of the angular momentum about the new contact point gives ``\gamma = \cos(\pi/3) = 0.5``).

The index of the stance spoke can be represented by six modes ``s = 0, 1, \ldots, 5`` connected in a cycle, all of them with the same dynamics, invariant, guard and reset of ``\theta`` and ``\omega``. Alternatively, we do not represent the discrete state graphically as a node in the graph but rather as another – extending – state variable ``s \in \{0, 1, \ldots, 5\}`` within a single location:

![Alternative hybrid automaton for a rimless wheel](../figures/rimless_wheel_automaton_single_location.svg)

The reset map then increments the index modulo 6, ``s^+ = (s+1) \,\%\, 6``, while ``s`` stays constant during the flow (``\dot s = 0``).

!!! note "The invariant and the guard in the numerical model"
    As in the other examples, the invariant is numerically represented by the closed set ``\theta \leq \pi/6``, with the transition taken as soon as the angle reaches ``\pi/6`` (up to a small tolerance). The index ``s`` is stored as a floating-point component of the state vector (with the exact integer values ``0, 1, \ldots, 5``, as it only changes by the reset map).

## Implementation

The dynamics and the reset map are nonlinear, hence they are given by a nonlinear system and a nonlinear map – called (a bit confusingly) black-box in [MathematicalSystems.jl](https://github.com/JuliaReach/MathematicalSystems.jl), although their structure is fully known – with the state ``\bm x = (\theta, \omega, s)``:

```@example rimless_wheel
using HybridSystemsSimulation
using HybridSystems, MathematicalSystems, LazySets
using Plots

function rimless_wheel_automaton(; α=0.2, γ=cos(π / 3), n=6)     # α: the slope, γ: ω⁺/ω at the impact, n: spokes
    automaton = GraphAutomaton(1)                       # A single mode ...
    add_transition!(automaton, 1, 1, 1)                 # ... and a single transition: the next spoke hits the ground.

    # Flow θ' = ω, ω' = sin(θ + α), s' = 0, with the invariant θ ≤ π/n.
    roll = ConstrainedBlackBoxContinuousSystem(x -> [x[2], sin(x[1] + α), 0.0], 3, HalfSpace([1.0, 0.0, 0.0], π / n))

    # Guard θ ≥ π/n, reset (θ, ω, s) ↦ (-π/n, γω, (s + 1) mod n): the next spoke becomes the stance spoke.
    impact = ConstrainedBlackBoxMap(3, 3, x -> [-π / n, γ * x[2], mod(x[3] + 1, n)], HalfSpace([-1.0, 0.0, 0.0], -π / n))

    return HybridSystem(automaton, [roll], [impact], [AutonomousSwitching()])
end
nothing # hide
```

## Simulation

The wheel starts at rest, with the stance spoke ``s = 0`` perpendicular to the slope (``\theta(0) = 0``), on the slope ``\alpha = 0.2`` rad:

```@example rimless_wheel
α, γ = 0.2, cos(π / 3)
H = rimless_wheel_automaton(; α, γ)
sol = simulate(H, 1, [0.0, 0.0, 0.0], 30.0)
```

The angle of the stance spoke and the angular velocity, with the jumps at the impacts:

```@example rimless_wheel
p1 = plot(sol; idxs=1, legend=false)
plot!(p1; xlabel="Dimensionless time", ylabel="θ (rad)")
p2 = plot(sol; idxs=2, legend=false)
plot!(p2; xlabel="Dimensionless time", ylabel="ω (rad per unit time)")
plot(p1, p2; layout=(2, 1), size=(600, 500))
```

The index of the stance spoke cycles through ``0, 1, \ldots, 5``:

```@example rimless_wheel
plot(sol; idxs=3, legend=false, xlabel="Dimensionless time", ylabel="s")
```

## Steady rolling

After a few steps, the wheel settles into steady rolling: the motion between the impacts repeats, which shows as a limit cycle in the phase portrait (the dashed lines are the jumps):

```@example rimless_wheel
plot(sol; idxs=(1, 2), legend=false, xlabel="θ (rad)", ylabel="ω (rad per unit time)")
```

The steady rolling can also be found analytically. During one step (from ``\theta = -\pi/6`` to ``\pi/6``), the energy balance gives the increase of ``\omega^2`` by ``2\int_{-\pi/6}^{\pi/6} \sin(\theta + \alpha)\,\mathrm d\theta = 2\sin\alpha``, while the impact multiplies ``\omega^2`` by ``\gamma^2``. In the steady rolling, the angular velocity just before the impacts is therefore

```math
\omega^* = \sqrt{\frac{2\sin\alpha}{1 - \gamma^2}},
```

to which the simulated values converge:

```@example rimless_wheel
ω_star = sqrt(2 * sin(α) / (1 - γ^2))
[j.state_before[2] for j in jumps(sol)], ω_star
```

The complete code is also available as the script [`examples/rimless_wheel.jl`](https://github.com/hurak/HybridSystemsSimulation.jl/blob/main/examples/rimless_wheel.jl).

*The figures are taken from the course [Hybrid systems](https://hurak.github.io/hys/) at the Czech Technical University in Prague.*
