# A DC-DC boost converter: a hybrid automaton with three modes (the switch closed, the switch open with the inductor
# current flowing through the diode – the continuous conduction mode CCM, and the switch open with the inductor current
# dropped to zero – the discontinuous conduction mode DCM). Two transitions leave the mode CCM: the switch is closed
# at the end of the switching period, or the current drops to zero before that. The switch is driven by a timer τ (a
# pulse-width modulation with a fixed duty cycle), which extends the state.
#
# Run from the root of the package:
#     julia --project=examples -e 'using Pkg; Pkg.instantiate()'     # once
#     julia --project=examples examples/boost_converter.jl

using HybridSystemsSimulation
using HybridSystems, MathematicalSystems, LazySets
using Plots

# ---------------------------------------------------------------------------------------------------------------------
# Definition of the hybrid automaton (boost converter)
# ---------------------------------------------------------------------------------------------------------------------

# The state x = (i_L, v_C, τ): the inductor current (A), the capacitor voltage (V), and the time since the beginning of
# the switching period (µs). The time is in microseconds, hence the inductance is in µH and the capacitance in µF (the
# components of the state are then of comparable magnitudes, which suits the tolerance of the simulation).
# Modes: 1 = CLOSED, 2 = CCM, 3 = DCM.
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

# ---------------------------------------------------------------------------------------------------------------------
# A single execution: the start-up from zero current and voltage
# ---------------------------------------------------------------------------------------------------------------------

sol = simulate(H, 1, [0.0, 0.0, 0.0], 600.0; maxjumps=10_000)
println(sol)

modes = visited_modes(sol)
first_dcm = jump_times(sol)[findfirst(==(3), modes) - 1]
println("Periods with the mode DCM: ", count(==(3), modes), " (the first one at t = ", round(first_dcm; digits=1), " µs)")

# In the steady state in DCM, the (ideal, lossless) voltage gain is M = (1 + √(1 + 4D²/K)) / 2 with K = 2L/(RT).
K = 2L / (R * T)
println("Output voltage: ", round(final_state(sol)[2]; digits=2), " V; ideal in DCM: ",
        round(v0 * (1 + sqrt(1 + 4D^2 / K)) / 2; digits=2), " V; ideal in CCM: ", v0 / (1 - D), " V")

mode_labels = ["CLOSED", "CCM", "DCM"]
p1 = plot(sol; idxs=1, mode_labels, show_jumps=false, title="Inductor current")
plot!(p1; xlabel="t (µs)", ylabel="i_L (A)")
p2 = plot(sol; idxs=2, mode_labels, show_jumps=false, title="Capacitor voltage", legend=:bottomright)
plot!(p2; xlabel="t (µs)", ylabel="v_C (V)")
p3 = plot(sol; idxs=1, mode_labels, xlims=(500, 600), ylims=(-0.2, 4.0), title="Inductor current in the steady state")
plot!(p3; xlabel="t (µs)", ylabel="i_L (A)")

fig = plot(p1, p2, p3; layout=(3, 1), size=(600, 900))
isinteractive() ? display(fig) : savefig(fig, joinpath(@__DIR__, "boost_converter.png"))
