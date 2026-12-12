using HybridSystemsSimulation: vectorfield, apply_reset
using HybridSystems, MathematicalSystems, LazySets
using Test

@testset "Dynamics" begin
    A = [0.0 1.0; -1.0 0.0]
    c = [0.0, -9.81]
    X = HalfSpace([-1.0, 0.0], 0.0)
    x = [1.0, 2.0]

    @test vectorfield(LinearContinuousSystem(A))(x) == A * x
    @test vectorfield(ConstrainedLinearContinuousSystem(A, X))(x) == A * x
    @test vectorfield(AffineContinuousSystem(A, c))(x) == A * x + c
    @test vectorfield(ConstrainedAffineContinuousSystem(A, c, X))(x) == A * x + c
    @test vectorfield(BlackBoxContinuousSystem(x -> -x .^ 3, 2))(x) == -x .^ 3
    @test vectorfield(ConstrainedBlackBoxContinuousSystem(x -> -x .^ 3, 2, X))(x) == -x .^ 3
    @test vectorfield(@system(x' = -x, dim=1))([2.0]) == [-2.0]
    @test_throws ArgumentError vectorfield(LinearControlContinuousSystem(A, [0.0; 1.0;;]))

    # Bouncing ball: the reset map reverses and damps the velocity.
    automaton = GraphAutomaton(1)
    add_transition!(automaton, 1, 1, 1)
    sys = ConstrainedAffineContinuousSystem(A, c, X)
    reset = ConstrainedLinearMap([1.0 0.0; 0.0 -0.8], HalfSpace([1.0, 0.0], 0.0))
    H = HybridSystem(automaton, [sys], [reset], [AutonomousSwitching()])
    tr, = out_transitions(H, 1)
    @test apply_reset(H, tr, [0.0, -5.0]) ≈ [0.0, 4.0]
end
