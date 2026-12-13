using HybridSystemsSimulation
using HybridSystems, MathematicalSystems, LazySets
using Test

# A heater with the input power u: x' = -x + u. Mode 1 = on (x ≤ 2), mode 2 = off (x ≥ 1); the admissible inputs
# U = [0, 5] in both modes.
function heater()
    automaton = GraphAutomaton(2)
    add_transition!(automaton, 1, 2, 1)
    add_transition!(automaton, 2, 1, 2)
    U = Interval(0.0, 5.0)
    on = ConstrainedLinearControlContinuousSystem([-1.0;;], [1.0;;], HalfSpace([1.0], 2.0), U)
    off = ConstrainedLinearControlContinuousSystem([-1.0;;], [1.0;;], HalfSpace([-1.0], -1.0), U)
    resets = [ConstrainedIdentityMap(1, HalfSpace([-1.0], -2.0)), ConstrainedIdentityMap(1, HalfSpace([1.0], 1.0))]
    return HybridSystem(automaton, [on, off], resets, [AutonomousSwitching()])
end

# A mode-dependent input: full power when on, none when off.
power(q, x, t) = q == 1 ? 4.0 : 0.0

@testset "Inputs" begin
    @testset "Mode-dependent input" begin
        # On: x = 4 - 3 exp(-t) from 1 reaches 2 after log(3/2); off: x = 2 exp(-t) from 2 reaches 1 after log(2).
        t_on, t_off = log(3 / 2), log(2)
        sol = @test_logs simulate(heater(), 1, [1.0], 2.5; input=power)        # no warnings
        @test termination(sol) == Termination.FinalTime
        @test visited_modes(sol) == [1, 2, 1, 2, 1]
        @test jump_times(sol) ≈ cumsum([t_on, t_off, t_on, t_off]) atol = 1e-6

        @test input_value(sol, 0.1) == [4.0]
        @test input_value(sol, t_on + 0.1) == [0.0]
        τ = jump_times(sol)[1]
        @test input_value(sol, τ) == [0.0]                                     # after the jump
        @test input_value(sol, τ, 0) == [4.0]                                  # before the jump
        @test input_value(segments(sol)[1], 0.2) == [4.0]
        @test all(==([4.0]), input_values(segments(sol)[1]))
        @test length(input_values(segments(sol)[2])) == length(times(segments(sol)[2]))
    end

    @testset "Input depending on the state and time" begin
        # A proportional controller with a time-varying reference in a single mode without constraints.
        automaton = GraphAutomaton(1)
        H = HybridSystem(automaton, [LinearControlContinuousSystem([-1.0;;], [1.0;;])], [], [AutonomousSwitching()])
        reference(t) = 1 + sin(t)
        sol = simulate(H, 1, [0.0], 5.0; input=(q, x, t) -> 10 * (reference(t) - x[1]))
        @test isempty(jumps(sol))
        @test input_value(sol, 2.0) ≈ [10 * (reference(2.0) - sol(2.0)[1])]
        @test abs(sol(5.0)[1] - reference(5.0)) < 0.2                         # tracks the reference roughly
    end

    @testset "Violation of the input constraints" begin
        @test_logs (:warn, r"violates the input constraints of the mode 1") simulate(heater(), 1, [1.0], 2.5;
                                                                                    input=(q, x, t) -> 6.0 * (q == 1))
        @test_logs simulate(heater(), 1, [1.0], 2.5; input=(q, x, t) -> 6.0 * (q == 1), verbose=false)
    end

    @testset "Reset map with inputs" begin
        # x' = u with u = 1 in x ≤ 1; at x = 1 the reset x⁺ = -u sends the state to -1: jumps at t = 1, 3.
        automaton = GraphAutomaton(1)
        add_transition!(automaton, 1, 1, 1)
        mode = ConstrainedLinearControlContinuousSystem([0.0;;], [1.0;;], HalfSpace([1.0], 1.0), Interval(-1.0, 1.0))
        reset(U) = ConstrainedLinearControlMap([0.0;;], [-1.0;;], HalfSpace([-1.0], -1.0), U)
        H = HybridSystem(automaton, [mode], [reset(Interval(-1.0, 1.0))], [AutonomousSwitching()])
        sol = @test_logs simulate(H, 1, [0.0], 4.0; input=(q, x, t) -> 1.0)
        @test jump_times(sol) ≈ [1.0, 3.0] atol = 1e-6
        @test all(jump.state_after ≈ [-1.0] for jump in jumps(sol))

        H = HybridSystem(automaton, [mode], [reset(Interval(-0.5, 0.5))], [AutonomousSwitching()])
        @test_logs (:warn, r"input constraints of the reset map") simulate(H, 1, [0.0], 4.0; input=(q, x, t) -> 1.0)
    end

    @testset "Errors" begin
        @test_throws ArgumentError simulate(heater(), 1, [1.0], 1.0)           # the input is missing
        @test_throws ArgumentError simulate(heater(), 1, [1.0], 1.0; input=(q, x, t) -> (1.0, 2.0))
        sol = simulate(heater(), 1, [1.0], 1.0; input=power)
        thermostat_like = simulate(HybridSystem(GraphAutomaton(1), [LinearContinuousSystem([-1.0;;])], [],
                                                [AutonomousSwitching()]), 1, [1.0], 1.0)
        @test_throws ArgumentError input_value(thermostat_like, 0.5)           # no input given
        @test_throws DomainError input_value(sol, 2.0)
    end
end
