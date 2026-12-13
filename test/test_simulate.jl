using HybridSystemsSimulation
using HybridSystems, MathematicalSystems, LazySets
using Random
using LinearAlgebra: norm
using Test

# The thermostat: mode 1 = on (heating), mode 2 = off (cooling).
function thermostat(; T_on_max=20.0, T_off_min=16.0, T_on2off=20.0, T_off2on=16.0)
    automaton = GraphAutomaton(2)
    add_transition!(automaton, 1, 2, 1)
    add_transition!(automaton, 2, 1, 2)
    on = ConstrainedAffineContinuousSystem([-0.1;;], [5.0], HalfSpace([1.0], T_on_max))      # x ≤ T_on_max
    off = ConstrainedLinearContinuousSystem([-0.1;;], HalfSpace([-1.0], -T_off_min))         # x ≥ T_off_min
    resets = [ConstrainedIdentityMap(1, HalfSpace([-1.0], -T_on2off)),                       # x ≥ T_on2off
              ConstrainedIdentityMap(1, HalfSpace([1.0], T_off2on))]                         # x ≤ T_off2on
    return HybridSystem(automaton, [on, off], resets, [AutonomousSwitching()])
end

# Analytic times: cooling x' = -0.1x from a to b, heating x' = -0.1x + 5 from a to b.
cooling_time(a, b) = 10 * log(a / b)
heating_time(a, b) = 10 * log((50 - a) / (50 - b))

@testset "simulate" begin
    @testset "Deterministic thermostat" begin
        H = thermostat()
        t1 = cooling_time(22, 16)
        t2 = t1 + heating_time(16, 20)
        t3 = t2 + cooling_time(20, 16)
        for timing in (Earliest(), Latest(), RandomTime(Xoshiro(1)))     # all coincide for a deterministic automaton
            sol = simulate(H, 2, [22.0], 30.0; transition_timing=timing)
            @test termination(sol) == Termination.FinalTime
            @test visited_modes(sol)[1:4] == [2, 1, 2, 1]
            @test jump_times(sol)[1:3] ≈ [t1, t2, t3] atol = 1e-6
            @test all(16 - 1e-6 <= sol(t)[1] <= 20 + 1e-6 for t in 4:0.5:30)    # after the initial cooling from 22
            @test tspan(sol) == (0.0, 30.0)
        end
        sol = simulate(H, 2, [22.0], 30.0)
        τ = first(jump_times(sol))
        @test sol(τ, 0) ≈ [16.0] atol = 1e-6                           # before and after the (identity) reset
        @test sol(τ, 1) ≈ [16.0] atol = 1e-6
        @test [j.source => j.target for j in jumps(sol)][1:2] == [2 => 1, 1 => 2]
    end

    @testset "Nondeterministic thermostat" begin
        H = thermostat(T_on2off=19.0, T_off2on=17.0)
        # Earliest: switch at the guards (19, 17); latest: at the boundaries of the invariants (20, 16).
        sol = simulate(H, 2, [22.0], 30.0; transition_timing=Earliest())
        @test jump_times(sol)[1:2] ≈ cumsum([cooling_time(22, 17), heating_time(17, 19)]) atol = 1e-6
        sol = simulate(H, 2, [22.0], 30.0; transition_timing=Latest())
        @test jump_times(sol)[1:2] ≈ cumsum([cooling_time(22, 16), heating_time(16, 20)]) atol = 1e-6

        # Random: the jumps occur where the guards hold, and the runs are reproducible.
        sol = simulate(H, 2, [22.0], 30.0; transition_timing=RandomTime(Xoshiro(1)))
        for j in jumps(sol)
            @test j.source == 2 ? j.state_before[1] <= 17 + 1e-6 : j.state_before[1] >= 19 - 1e-6
        end
        @test all(16 - 1e-6 <= sol(t)[1] <= 20 + 1e-6 for t in 4:0.5:30)
        sol2 = simulate(H, 2, [22.0], 30.0; transition_timing=RandomTime(Xoshiro(1)))
        @test jump_times(sol2) == jump_times(sol)
    end

    @testset "Transition choice" begin
        # From mode 1, two transitions with the same guard: to mode 3 (label 1) and to mode 2 (label 2).
        motion = BlackBoxContinuousSystem(x -> [1.0], 1)
        automaton = GraphAutomaton(3)
        add_transition!(automaton, 1, 3, 1)
        add_transition!(automaton, 1, 2, 2)
        resets = [ConstrainedIdentityMap(1, HalfSpace([-1.0], -1.0)), ConstrainedIdentityMap(1, HalfSpace([-1.0], -1.0))]
        H = HybridSystem(automaton, [motion, motion, motion], resets, fill(AutonomousSwitching(), 2))
        sol = simulate(H, 1, [0.0], 2.0)
        @test visited_modes(sol) == [1, 3]
        @test jump_times(sol) ≈ [1.0] atol = 2e-8                      # the guard x ≥ 1 holds within tol = 1e-8
        rng = Xoshiro(1)
        targets = [final_mode(simulate(H, 1, [0.0], 2.0; transition_choice=RandomTransition(rng))) for _ in 1:50]
        @test Set(targets) == Set([2, 3])
    end

    @testset "Blocking" begin
        H = thermostat(T_on2off=25.0)              # the guard x ≥ 25 is never reached within x ≤ 20
        sol = @test_logs (:warn, r"blocked") simulate(H, 1, [18.0], 30.0)
        @test termination(sol) == Termination.Blocked
        @test isempty(jumps(sol))
        @test tspan(sol)[2] ≈ heating_time(18, 20) atol = 1e-6
        @test termination(simulate(H, 1, [18.0], 30.0; verbose=false)) == Termination.Blocked
    end

    @testset "Bouncing ball (Zeno)" begin
        # Height and velocity; the ball falls from 1 m, bounces with the coefficient of restitution 0.8.
        g, e = 9.81, 0.8
        automaton = GraphAutomaton(1)
        add_transition!(automaton, 1, 1, 1)
        flight = ConstrainedAffineContinuousSystem([0.0 1.0; 0.0 0.0], [0.0, -g], HalfSpace([-1.0, 0.0], 0.0))
        bounce = ConstrainedLinearMap([1.0 0.0; 0.0 -e], HPolyhedron([HalfSpace([1.0, 0.0], 0.0), HalfSpace([0.0, 1.0], 0.0)]))
        H = HybridSystem(automaton, [flight], [bounce], [AutonomousSwitching()])

        t1 = sqrt(2 / g)                           # the first impact; the flights then shrink by the factor e
        t_zeno = t1 * (1 + 2e / (1 - e))           # the Zeno time (the accumulation point of the impacts)
        sol = @test_logs (:warn, r"maximum number of jumps") simulate(H, 1, [1.0, 0.0], 10.0; maxjumps=20)
        @test termination(sol) == Termination.MaxJumps
        @test length(jumps(sol)) == 20
        @test jump_times(sol)[1] ≈ t1 atol = 1e-6
        @test jump_times(sol)[2] ≈ t1 + 2e * t1 atol = 1e-6
        @test all(<(t_zeno), jump_times(sol))
        @test jumps(sol)[1].state_after[2] ≈ e * sqrt(2g) atol = 1e-6
    end

    @testset "Large states: no false blocking" begin
        # Switching between two stable modes, with the state spiralling out (|x| ≈ 6e15 at t = 2). The guards are
        # complementary to the invariants, so a transition must be enabled whenever the state leaves an invariant,
        # even though the interpolated states differ from the saved ones by rounding errors and the event location is
        # only as precise as the time resolution allows (both far above an absolute tolerance for such large states).
        automaton = GraphAutomaton(2)
        add_transition!(automaton, 1, 2, 1)
        add_transition!(automaton, 2, 1, 2)
        modes = [ConstrainedLinearContinuousSystem([-1.0 -100.0; 10.0 -1.0], HalfSpace([-0.2, -1.0], 0.0)),
                 ConstrainedLinearContinuousSystem([-1.0 10.0; -100.0 -1.0], HalfSpace([5.0, -1.0], 0.0))]
        resets = [ConstrainedIdentityMap(2, HalfSpace([0.2, 1.0], 0.0)), ConstrainedIdentityMap(2, HalfSpace([-5.0, 1.0], 0.0))]
        H = HybridSystem(automaton, modes, resets, [AutonomousSwitching()])
        sol = simulate(H, 1, [1.0, 0.0], 2.0)
        @test termination(sol) == Termination.FinalTime
        @test length(jumps(sol)) >= 38
        @test norm(final_state(sol)) > 1e15
    end

    @testset "Arguments" begin
        H = thermostat()
        @test tspan(simulate(H, 2, [18.0], (5.0, 10.0))) == (5.0, 10.0)
        @test tspan(simulate(H, 2, (18,), 1)) == (0.0, 1.0)            # integers and tuples are converted
        @test_throws ArgumentError simulate(H, 3, [18.0], 1.0)          # not a mode
        @test_throws ArgumentError simulate(H, 2, [18.0], (1.0, 0.0))
        @test_throws DomainError simulate(H, 2, [10.0], 1.0)            # not in the invariant x ≥ 16
        sol = simulate(H, 2, [18.0], 0.0)                               # empty time interval
        @test length(sol) == 1 && final_state(sol) == [18.0]
    end
end
