# The thermostat: a deterministic and a nondeterministic version of a hybrid automaton with two modes, simulated by
# HybridSystemsSimulation.jl. The automaton is defined using HybridSystems.jl, MathematicalSystems.jl and LazySets.jl.
#
# Run from the root of the package:
#     julia --project=examples -e 'using Pkg; Pkg.instantiate()'     # once
#     julia --project=examples examples/thermostat.jl

using HybridSystemsSimulation
using HybridSystems, MathematicalSystems, LazySets
using Random, Plots

# ---------------------------------------------------------------------------------------------------------------------
# Definition of the hybrid automaton (thermostat)
# ---------------------------------------------------------------------------------------------------------------------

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

labels = (xlabel="Time (s)", ylabel="Temperature (°C)")

# ---------------------------------------------------------------------------------------------------------------------
# Deterministic thermostat (guards complementary to the invariants): a single execution
# ---------------------------------------------------------------------------------------------------------------------

H = thermostat_automaton()
sol = simulate(H, 2, [22.0], 30.0)                      # Start in mode 2 (off) at 22 °C.
println(sol)
println("Jump times: ", round.(jump_times(sol); digits=3))
p1 = plot(sol; lw=2, title="Deterministic thermostat", labels...)

# ---------------------------------------------------------------------------------------------------------------------
# Nondeterministic thermostat (guards overlapping with the invariants): an ensemble of executions
# ---------------------------------------------------------------------------------------------------------------------

Hnd = thermostat_automaton(T_guard_on2off=19.0, T_guard_off2on=17.0)
rng = Xoshiro(1234)
p2 = plot(; title="Nondeterministic thermostat (random runs)")
for k in 1:10
    x0 = 18.0 + 4.0 * rand(rng)                         # Initial temperature from [18, 22]
    run = simulate(Hnd, 2, [x0], 30.0; transition_timing=RandomTime(rng))
    k == 1 ? plot!(p2, run) : plot!(p2, run; label="")  # Legend entries only for the first run.
end
hline!(p2, [16, 17, 19, 20]; color=:black, ls=:dot, label="")
plot!(p2; labels...)                                    # After the runs (their recipes set default axis labels).

# For comparison, the two extreme ways to resolve the nondeterminism: transitions taken as soon as enabled, and as late
# as possible (only when the state is about to leave the invariant).
p3 = plot(simulate(Hnd, 2, [22.0], 30.0; transition_timing=Earliest()); lw=2, title="Earliest")
hline!(p3, [16, 17, 19, 20]; color=:black, ls=:dot, label="")
plot!(p3; labels...)
p4 = plot(simulate(Hnd, 2, [22.0], 30.0; transition_timing=Latest()); lw=2, title="Latest")
hline!(p4, [16, 17, 19, 20]; color=:black, ls=:dot, label="")
plot!(p4; labels...)

fig = plot(p1, p2, p3, p4; layout=(4, 1), size=(600, 1050))
isinteractive() ? display(fig) : savefig(fig, joinpath(@__DIR__, "thermostat.png"))
