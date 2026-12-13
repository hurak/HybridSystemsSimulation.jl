# The rimless wheel rolling down a slope: a hybrid automaton with a single mode, whose state is extended by the index s of
# the spoke touching the ground. The dynamics and the reset map are nonlinear here, given by the systems and maps that
# MathematicalSystems.jl calls (a bit confusingly) black-box.
#
# Run from the root of the package:
#     julia --project=examples -e 'using Pkg; Pkg.instantiate()'     # once
#     julia --project=examples examples/rimless_wheel.jl

using HybridSystemsSimulation
using HybridSystems, MathematicalSystems, LazySets
using Plots

# ---------------------------------------------------------------------------------------------------------------------
# Definition of the hybrid automaton (rimless wheel)
# ---------------------------------------------------------------------------------------------------------------------

# The state x = (θ, ω, s): the angle of the spoke touching the ground (the stance spoke), the angular velocity, and the
# index s ∈ {0, 1, …, 5} of the stance spoke (constant between the impacts). The dynamics is in dimensionless time
# (g/ℓ = 1, with ℓ the length of the spokes).
function rimless_wheel_automaton(; α=0.2, γ=cos(π / 3), n=6)     # α: the slope, γ: ω⁺/ω at the impact, n: spokes
    automaton = GraphAutomaton(1)                       # A single mode ...
    add_transition!(automaton, 1, 1, 1)                 # ... and a single transition: the next spoke hits the ground.

    # Flow θ' = ω, ω' = sin(θ + α), s' = 0, with the invariant θ ≤ π/n.
    roll = ConstrainedBlackBoxContinuousSystem(x -> [x[2], sin(x[1] + α), 0.0], 3, HalfSpace([1.0, 0.0, 0.0], π / n))

    # Guard θ ≥ π/n, reset (θ, ω, s) ↦ (-π/n, γω, (s + 1) mod n): the next spoke becomes the stance spoke.
    impact = ConstrainedBlackBoxMap(3, 3, x -> [-π / n, γ * x[2], mod(x[3] + 1, n)], HalfSpace([-1.0, 0.0, 0.0], -π / n))

    return HybridSystem(automaton, [roll], [impact], [AutonomousSwitching()])
end

α, γ = 0.2, cos(π / 3)
H = rimless_wheel_automaton(; α, γ)

# ---------------------------------------------------------------------------------------------------------------------
# A single execution: from the rest with the stance spoke 0 perpendicular to the slope
# ---------------------------------------------------------------------------------------------------------------------

sol = simulate(H, 1, [0.0, 0.0, 0.0], 30.0)
println(sol)

# The angular velocity just before the impacts converges to the steady rolling: from the energy balance of one step
# (ω² grows by 2 sin α between the impacts, and is multiplied by γ² at the impact), ω* = √(2 sin α / (1 - γ²)).
ω_star = sqrt(2 * sin(α) / (1 - γ^2))
println("Angular velocity before the impacts: ", round.([j.state_before[2] for j in jumps(sol)]; digits=4))
println("Steady rolling (analytically): ω* = ", ω_star)

p1 = plot(sol; idxs=1, title="Angle of the stance spoke", legend=false)
plot!(p1; xlabel="Dimensionless time", ylabel="θ (rad)")
p2 = plot(sol; idxs=2, title="Angular velocity", legend=false)
plot!(p2; xlabel="Dimensionless time", ylabel="ω (rad per unit time)")
p3 = plot(sol; idxs=3, title="Index of the stance spoke", legend=false)
plot!(p3; xlabel="Dimensionless time", ylabel="s")
p4 = plot(sol; idxs=(1, 2), title="Phase portrait", legend=false)
plot!(p4; xlabel="θ (rad)", ylabel="ω (rad per unit time)")

fig = plot(p1, p2, p3, p4; layout=(4, 1), size=(600, 1050))
isinteractive() ? display(fig) : savefig(fig, joinpath(@__DIR__, "rimless_wheel.png"))
