using HybridSystemsSimulation: vectorfield, apply_reset, hasinputs, input_vector, input_constraint_set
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

    # Systems with inputs: the input (x, t) -> u substituted, giving (x, t) -> f(x, u).
    B = [0.0; 1.0;;]
    U = Interval(-1.0, 1.0)
    input(x, t) = [x[1] + t]
    u = input(x, 0.5)
    @test vectorfield(LinearControlContinuousSystem(A, B), input)(x, 0.5) == A * x + B * u
    @test vectorfield(ConstrainedLinearControlContinuousSystem(A, B, X, U), input)(x, 0.5) == A * x + B * u
    @test vectorfield(AffineControlContinuousSystem(A, B, c), input)(x, 0.5) == A * x + B * u + c
    @test vectorfield(ConstrainedAffineControlContinuousSystem(A, B, c, X, U), input)(x, 0.5) == A * x + B * u + c
    g(x, u) = [x[2], -x[1] + u[1]^2]
    @test vectorfield(BlackBoxControlContinuousSystem(g, 2, 1), input)(x, 0.5) == g(x, u)
    @test vectorfield(ConstrainedBlackBoxControlContinuousSystem(g, 2, 1, X, U), input)(x, 0.5) == g(x, u)
    @test vectorfield(LinearControlContinuousSystem(A, B), (x, t) -> t)(x, 0.5) == A * x + B * [0.5]   # scalar input
    @test vectorfield(LinearContinuousSystem(A), input)(x, 0.5) == A * x         # no inputs: the input is ignored
    @test vectorfield(LinearContinuousSystem(A), nothing)(x, 0.5) == A * x
    @test_throws ArgumentError vectorfield(LinearControlContinuousSystem(A, B), nothing)
    @test_throws ArgumentError vectorfield(DiscreteIdentitySystem(2), nothing)    # not supported

    @test hasinputs(LinearControlContinuousSystem(A, B)) && !hasinputs(LinearContinuousSystem(A))
    @test hasinputs(LinearControlMap(A, B)) && !hasinputs(IdentityMap(2)) && !hasinputs(42)
    @test input_vector(2.0) == [2.0] && input_vector([1.0, 2.0]) == [1.0, 2.0]
    @test_throws ArgumentError input_vector((1.0, 2.0))
    @test input_constraint_set(ConstrainedLinearControlContinuousSystem(A, B, X, U)) == U
    @test input_constraint_set(ConstrainedLinearControlMap(A, B, X, U)) == U
    @test isnothing(input_constraint_set(LinearControlContinuousSystem(A, B)))
    @test isnothing(input_constraint_set(ConstrainedLinearContinuousSystem(A, X)))

    # Bouncing ball: the reset map reverses and damps the velocity.
    automaton = GraphAutomaton(1)
    add_transition!(automaton, 1, 1, 1)
    sys = ConstrainedAffineContinuousSystem(A, c, X)
    reset = ConstrainedLinearMap([1.0 0.0; 0.0 -0.8], HalfSpace([1.0, 0.0], 0.0))
    H = HybridSystem(automaton, [sys], [reset], [AutonomousSwitching()])
    tr, = out_transitions(H, 1)
    @test apply_reset(H, tr, [0.0, -5.0]) ≈ [0.0, 4.0]

    # A reset map with inputs: x⁺ = x + Bu.
    reset = ConstrainedLinearControlMap([1.0 0.0; 0.0 1.0], B, HalfSpace([1.0, 0.0], 0.0), U)
    H = HybridSystem(automaton, [sys], [reset], [AutonomousSwitching()])
    tr, = out_transitions(H, 1)
    @test apply_reset(H, tr, [0.0, -5.0], 0.5) ≈ [0.0, -4.5]
    @test apply_reset(H, tr, [0.0, -5.0], [0.5]) ≈ [0.0, -4.5]
    @test_throws ArgumentError apply_reset(H, tr, [0.0, -5.0])
end
