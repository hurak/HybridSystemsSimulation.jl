# Swinging up an inverted pendulum and catching it in the upright position: a hybrid controller switching between an
# energy-based swing-up controller and a linear balancing controller. The modes are nonlinear systems with an input
# (the torque), and the input is given to `simulate` as a function of the mode, the state and the time.
#
# Run from the root of the package:
#     julia --project=examples -e 'using Pkg; Pkg.instantiate()'     # once
#     julia --project=examples examples/pendulum_swingup.jl

using HybridSystemsSimulation
using HybridSystems, MathematicalSystems, LazySets
using LinearAlgebra
using Plots

# ---------------------------------------------------------------------------------------------------------------------
# Definition of the hybrid automaton (the pendulum with the two controllers)
# ---------------------------------------------------------------------------------------------------------------------

# The state x = (θ, ω): the angle measured from the upright position and the angular velocity. In dimensionless time
# (g/ℓ = 1), the dynamics is θ' = ω, ω' = sin θ + u, with the input u the torque relative to the maximal torque of
# gravity mgℓ. The motor is weak: |u| ≤ u_max < 1, hence the pendulum cannot be lifted directly.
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
    # The guards of the wrapping include the direction of the motion, otherwise the state after one wrapping would
    # immediately enable the other one (a Zeno execution).
    resets = [ConstrainedIdentityMap(2, catch_region),
              ConstrainedAffineMap(Matrix(1.0I, 2, 2), [-2π, 0.0],
                                   HPolyhedron([HalfSpace([-1.0, 0.0], -1.0π), HalfSpace([0.0, -1.0], 0.0)])),
              ConstrainedAffineMap(Matrix(1.0I, 2, 2), [2π, 0.0],
                                   HPolyhedron([HalfSpace([1.0, 0.0], -1.0π), HalfSpace([0.0, 1.0], 0.0)]))]
    return HybridSystem(automaton, [swingup, balancing], resets, [AutonomousSwitching()])
end

# The controller: a single function of the mode q, the state x and the time t. The swing-up controller pumps the energy
# E = ω²/2 + cos θ (E = 1 in the upright position at rest) since dE/dt = ωu; the balancing one is a linear state
# feedback for the linearization θ'' = θ + u. Both saturate at the limits of the motor.
energy(x) = x[2]^2 / 2 + cos(x[1])
function controller(q, x, t; u_max=0.25, k=1.0, K=[1.5, 1.0])
    u = q == 1 ? k * (1 - energy(x)) * x[2] : -dot(K, x)
    return clamp(u, -u_max, u_max)
end

H = pendulum_automaton()

# ---------------------------------------------------------------------------------------------------------------------
# A single execution: from a position slightly off the bottom, at rest
# ---------------------------------------------------------------------------------------------------------------------

sol = simulate(H, 1, [π - 0.1, 0.0], 25.0; input=controller)
println(sol)
println("Caught at t = ", jump_times(sol)[end], ", energy at the catch: ", energy(jumps(sol)[end].state_before))

p1 = plot(sol; idxs=(1, 2), show_jumps=false, title="Phase portrait")
plot!(p1; xlabel="θ (rad)", ylabel="ω (rad per unit time)")
p2 = plot(sol; title="State", labels=["θ" "ω"])
plot!(p2; xlabel="Dimensionless time", ylabel="θ (rad), ω (rad per unit time)")
p3 = plot(sol; variable=:input, title="Input (torque)")
plot!(p3; xlabel="Dimensionless time", ylabel="u")

fig = plot(p1, p2, p3; layout=(3, 1), size=(600, 900))
isinteractive() ? display(fig) : savefig(fig, joinpath(@__DIR__, "pendulum_swingup.png"))
