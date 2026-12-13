```@meta
CurrentModule = HybridSystemsSimulation
```

# DC-DC boost converter

The enabling mechanism for a DC-DC converter is switching. Although the switching is realized with a semiconductor switch, for simplicity of the exposition we represent it with a manual switch in the figure below. Compared to the previous examples, the automaton has three modes, and two transitions leave one of them.

![DC-DC boost converter](../figures/dc_dc_boost_converter_circuit.svg)

The switch introduces two modes of operation. But the (ideal) diode introduces a mode transition too. The state variables are the inductor current ``i_\mathrm{L}`` and the capacitor voltage ``v_\mathrm{C}``.

## The modes

### The switch closed (CLOSED)

The original circuits splits into two as in the schematics below.

![DC-DC boost converter: the switch closed](../figures/dc_dc_boost_converter_mode_CLOSED.svg)

The state equation is then
```math
\begin{bmatrix}
\frac{\mathrm{d}i_\mathrm{L}}{\mathrm{d}t}\\
\frac{\mathrm{d}v_\mathrm{C}}{\mathrm{d}t}
\end{bmatrix}
=
\begin{bmatrix}
-\frac{R_\mathrm{L}}{L} & 0\\
0 & -\frac{1}{C(R+R_\mathrm{C})}
\end{bmatrix}
\begin{bmatrix}
i_\mathrm{L}\\
v_\mathrm{C}
\end{bmatrix}
+
\begin{bmatrix}
\frac{1}{L}\\
0
\end{bmatrix}
v_0
```

### The switch open, continuous conduction mode (CCM)

With the switch open, the corresponding circuit is in the schematics below.

![DC-DC boost converter: continuous conduction mode (CCM)](../figures/dc_dc_boost_converter_mode_CCM.svg)

The state equation is
```math
\begin{bmatrix}
\frac{\mathrm{d}i_\mathrm{L}}{\mathrm{d}t}\\
\frac{\mathrm{d}v_\mathrm{C}}{\mathrm{d}t}
\end{bmatrix}
=
\begin{bmatrix}
-\frac{R_\mathrm{L}+ \frac{RR_\mathrm{C}}{R+R_\mathrm{C}}}{L} & -\frac{R}{L(R+R_\mathrm{C})}\\
\frac{R}{C(R+R_\mathrm{C})} & -\frac{1}{C(R+R_\mathrm{C})}
\end{bmatrix}
\begin{bmatrix}
i_\mathrm{L}\\
v_\mathrm{C}
\end{bmatrix}
+
\begin{bmatrix}
\frac{1}{L}\\
0
\end{bmatrix}
v_0
```

### The switch open, discontinuous conduction mode (DCM)

When the switch is open and the inductor current drops to zero, the diode blocks it from becoming negative, and the current stays zero. The capacitor discharges through the load:

![DC-DC boost converter: discontinuous conduction mode (DCM)](../figures/dc_dc_boost_converter_mode_DCM.svg)

The state equation is
```math
\begin{bmatrix}
\frac{\mathrm{d}i_\mathrm{L}}{\mathrm{d}t}\\
\frac{\mathrm{d}v_\mathrm{C}}{\mathrm{d}t}
\end{bmatrix}
=
\begin{bmatrix}
0 & 0\\
0 & -\frac{1}{C(R+R_\mathrm{C})}
\end{bmatrix}
\begin{bmatrix}
i_\mathrm{L}\\
v_\mathrm{C}
\end{bmatrix}
+
\begin{bmatrix}
0\\
0
\end{bmatrix}
v_0
```

## The hybrid automaton

![Hybrid automaton for a DC-DC boost converter](../figures/dc_dc_boost_converter_automaton.svg)

From the mode CCM, two transitions lead out: if the switch is closed, the automaton goes to the mode CLOSED; if the inductor current drops to zero before that, it goes to the mode DCM.

### Who operates the switch?

The transitions "switch open" and "switch closed" are triggered by events external to the automaton above. In a converter, the switch is operated by a pulse-width modulation (PWM): it is closed at the beginning of each switching period ``T`` and opened after the time ``DT``, where ``D \in (0, 1)`` is the duty cycle. Here we take a fixed duty cycle (no feedback control of the output voltage). Similarly as in the [Rimless wheel](@ref) example, we capture this by extending the state, now by a timer ``\tau`` measuring the time since the beginning of the switching period, ``\dot\tau = 1``, in all three modes. The events then become guards and invariants:

| Transition | Guard | Reset |
|:-- |:-- |:-- |
| CLOSED → CCM (the switch opened) | ``\tau \geq DT`` | – |
| CCM → CLOSED (the switch closed) | ``\tau \geq T`` | ``\tau^+ = 0`` |
| CCM → DCM (the current dropped to zero) | ``i_\mathrm{L} \leq 0`` | ``i_\mathrm{L}^+ = 0`` |
| DCM → CLOSED (the switch closed) | ``\tau \geq T`` | ``\tau^+ = 0`` |

and the invariants are ``i_\mathrm{L} \geq 0 \land \tau \leq DT`` (CLOSED), ``i_\mathrm{L} \geq 0 \land \tau \leq T`` (CCM), and ``i_\mathrm{L} = 0 \land \tau \leq T`` (DCM).

!!! note "The invariants and the guards in the numerical model"
    The strict inequality ``i_\mathrm{L} > 0`` in the invariant of the mode CCM is replaced by its closure ``i_\mathrm{L} \geq 0`` (as in the other examples), and the transition to DCM is taken as soon as the current reaches zero (up to a small tolerance). The reset ``i_\mathrm{L}^+ = 0`` sets the current exactly to zero, removing the small numerical error at the moment of the transition, so that the invariant ``i_\mathrm{L} = 0`` of the mode DCM holds (the current then stays zero, since its derivative is zero in DCM).

!!! note "Units"
    The time is measured in microseconds (hence the inductance in µH and the capacitance in µF, while the currents are in amperes and the voltages in volts). The components of the state ``(i_\mathrm{L}, v_\mathrm{C}, \tau)`` are then of comparable magnitudes, which matters for the tolerance of the membership in the invariants and guards (see [Tolerances](@ref)). With the time in seconds, the timer would be of the order of ``10^{-5}``, much less than the tolerance relative to the voltage of ``15\,\mathrm{V}``.

## Implementation

The values of the components are those of a small converter: ``v_0 = 5\,\mathrm{V}``, ``L = 20\,\mathrm{µH}`` with ``R_\mathrm{L} = 0.1\,\Omega``, ``C = 47\,\mathrm{µF}`` with ``R_\mathrm{C} = 0.05\,\Omega`` (the equivalent series resistance), the load ``R = 50\,\Omega``, the switching frequency ``50\,\mathrm{kHz}`` (``T = 20\,\mathrm{µs}``) and the duty cycle ``D = 0.5``. The modes are affine systems (the constant ``1`` of ``\dot\tau = 1`` and the term with ``v_0`` give the affine term), and the resets are linear maps. The modes are numbered 1 = CLOSED, 2 = CCM, 3 = DCM:

```@example boost_converter
using HybridSystemsSimulation
using HybridSystems, MathematicalSystems, LazySets
using Plots

function boost_converter_automaton(; v0=5.0, L=20.0, R_L=0.1, C=47.0, R_C=0.05, R=50.0, T=20.0, D=0.5)
    # Flows (with τ' = 1) and invariants.
    Rs = R + R_C
    A_closed = [-R_L/L 0 0; 0 -1/(C*Rs) 0; 0 0 0]
    A_ccm = [-(R_L + R*R_C/Rs)/L -R/(L*Rs) 0; R/(C*Rs) -1/(C*Rs) 0; 0 0 0]
    A_dcm = [0 0 0; 0 -1/(C*Rs) 0; 0 0 0]
    closed = ConstrainedAffineContinuousSystem(A_closed, [v0/L, 0, 1],
                                               HPolyhedron([HalfSpace([-1.0, 0, 0], 0.0),       # i_L ≥ 0
                                                            HalfSpace([0.0, 0, 1], D*T)]))      # τ ≤ DT
    ccm = ConstrainedAffineContinuousSystem(A_ccm, [v0/L, 0, 1],
                                            HPolyhedron([HalfSpace([-1.0, 0, 0], 0.0),          # i_L ≥ 0
                                                         HalfSpace([0.0, 0, 1], T)]))           # τ ≤ T
    dcm = ConstrainedAffineContinuousSystem(A_dcm, [0.0, 0, 1],
                                            HPolyhedron([HalfSpace([-1.0, 0, 0], 0.0),          # i_L = 0
                                                         HalfSpace([1.0, 0, 0], 0.0),
                                                         HalfSpace([0.0, 0, 1], T)]))           # τ ≤ T

    # Transitions, guards and resets.
    automaton = GraphAutomaton(3)
    add_transition!(automaton, 1, 2, 1)     # CLOSED → CCM: the switch opened
    add_transition!(automaton, 2, 1, 2)     # CCM → CLOSED: the switch closed
    add_transition!(automaton, 2, 3, 3)     # CCM → DCM: the inductor current dropped to zero
    add_transition!(automaton, 3, 1, 4)     # DCM → CLOSED: the switch closed
    new_period = ConstrainedLinearMap([1.0 0 0; 0 1 0; 0 0 0], HalfSpace([0.0, 0, -1], -T))   # τ ≥ T, τ⁺ = 0
    resets = [ConstrainedIdentityMap(3, HalfSpace([0.0, 0, -1], -D*T)),                       # τ ≥ DT
              new_period,
              ConstrainedLinearMap([0.0 0 0; 0 1 0; 0 0 1], HalfSpace([1.0, 0, 0], 0.0)),     # i_L ≤ 0, i_L⁺ = 0
              new_period]

    return HybridSystem(automaton, [closed, ccm, dcm], resets, [AutonomousSwitching()])
end

v0, L, R, T, D = 5.0, 20.0, 50.0, 20.0, 0.5
H = boost_converter_automaton(; v0, L, R, T, D)
nothing # hide
```

## Simulation of the start-up

Starting in the mode CLOSED with zero current and voltage, for 600 µs (30 switching periods; each period has two or three jumps, hence the default limit on the number of jumps is raised):

```@example boost_converter
sol = simulate(H, 1, [0.0, 0.0, 0.0], 600.0; maxjumps=10_000)
```

The names of the modes are given to the plots by `mode_labels`:

```@example boost_converter
mode_labels = ["CLOSED", "CCM", "DCM"]
p1 = plot(sol; idxs=1, mode_labels, show_jumps=false, title="Inductor current")
plot!(p1; xlabel="t (µs)", ylabel="i_L (A)")
p2 = plot(sol; idxs=2, mode_labels, show_jumps=false, title="Capacitor voltage", legend=:bottomright)
plot!(p2; xlabel="t (µs)", ylabel="v_C (V)")
plot(p1, p2; layout=(2, 1), size=(600, 600))
```

During the start-up, while the capacitor voltage is low, the inductor current is large and never drops to zero: the converter alternates between the modes CLOSED and CCM. (While the capacitor voltage is below ``v_0``, the current even grows with the switch open.) Once the output voltage settles, the current drops to zero before the end of each period, and the converter goes through all three modes:

```@example boost_converter
plot(sol; idxs=1, mode_labels, xlims=(500, 600), ylims=(-0.2, 4.0), title="Inductor current in the steady state",
     xlabel="t (µs)", ylabel="i_L (A)")
```

The sequence of modes in the last few periods:

```@example boost_converter
visited_modes(sol)[end-8:end]
```

The steady-state output voltage is a nice check. In DCM, the voltage gain of an ideal (lossless) boost converter is ``M = \frac{1}{2}\left(1 + \sqrt{1 + 4D^2/K}\right)`` with ``K = 2L/(RT)``, which is higher than the gain ``1/(1-D)`` in CCM:

```@example boost_converter
K = 2L / (R * T)
(simulated = final_state(sol)[2], ideal_DCM = v0 * (1 + sqrt(1 + 4D^2 / K)) / 2, ideal_CCM = v0 / (1 - D))
```

The simulated voltage is slightly lower than the ideal one due to the losses in the resistances ``R_\mathrm{L}`` and ``R_\mathrm{C}``.

The complete code is also available as the script [`examples/boost_converter.jl`](https://github.com/hurak/HybridSystemsSimulation.jl/blob/main/examples/boost_converter.jl).
