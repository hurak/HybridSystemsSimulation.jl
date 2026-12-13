# Switching between two unstable modes can make the hybrid automaton stable. Both modes are given by unstable linear
# systems (with eigenvalues in the right half-plane), but the state-dependent switching between them makes the state
# converge to the origin.
#
# Run from the root of the package:
#     julia --project=examples -e 'using Pkg; Pkg.instantiate()'     # once
#     julia --project=examples examples/switching_unstable_modes.jl

using HybridSystemsSimulation
using HybridSystems, MathematicalSystems, LazySets
using LinearAlgebra, Plots

# ---------------------------------------------------------------------------------------------------------------------
# Definition of the hybrid automaton
# ---------------------------------------------------------------------------------------------------------------------

A1 = [1.0 -100.0; 10.0 1.0]
A2 = [1.0 10.0; -100.0 1.0]
println("Eigenvalues: ", eigvals(A1), " (mode 1), ", eigvals(A2), " (mode 2)")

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

# ---------------------------------------------------------------------------------------------------------------------
# Simulation: the trajectory in the state plane
# ---------------------------------------------------------------------------------------------------------------------

x0 = [1.0, 1.0]
sol = simulate(H, 1, x0, 2.0)
println(sol)
println("‖x(2)‖ = ", norm(final_state(sol)))

x1min, x1max = extrema(x[1] for segment in segments(sol) for x in state_values(segment))
fig = plot(sol; idxs=(1, 2), lw=2)
plot!(fig, [x1min, 0.0], -1.0 .* [x1min, 0.0]; color=:black, ls=:dash, label="switching 1 → 2: x₂ = -x₁")
plot!(fig, [0.0, x1max], [0.0, 0.0]; color=:gray, ls=:dash, label="switching 2 → 1: x₂ = 0")
scatter!(fig, [x0[1]], [x0[2]]; color=:black, label="initial state")
plot!(fig; xlabel="x₁", ylabel="x₂", title="Switching between unstable modes", size=(600, 600), legend=:topleft)
isinteractive() ? display(fig) : savefig(fig, joinpath(@__DIR__, "switching_unstable_modes.png"))
