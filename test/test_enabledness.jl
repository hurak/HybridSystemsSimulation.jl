using HybridSystemsSimulation: enabling_windows, enabled_transitions, flow, merge_windows, sample_times
using HybridSystemsSimulation: FirstTransition, choose_transition
using HybridSystems, MathematicalSystems, LazySets
using Test

# A hybrid system with the given modes and transitions `(source, target, guard)` (identity resets).
function hybrid_system(modes, transitions)
    automaton = GraphAutomaton(length(modes))
    for (k, (source, target, _)) in enumerate(transitions)
        add_transition!(automaton, source, target, k)
    end
    resets = [ConstrainedIdentityMap(statedim(first(modes)), guard) for (_, _, guard) in transitions]
    return HybridSystem(automaton, modes, resets, fill(AutonomousSwitching(), length(transitions)))
end

@testset "Enabledness" begin
    kw = (abstol=1e-12, reltol=1e-12)

    @testset "Thermostat" begin
        # Heating x' = -0.1x + 5 with x(0) = 18: x(t) = 50 - 32 exp(-0.1t) reaches θ at t = 10 log(32 / (50 - θ)).
        time_to(θ) = 10 * log(32 / (50 - θ))
        heating = ConstrainedAffineContinuousSystem([-0.1;;], [5.0], HalfSpace([1.0], 20.0))
        cooling = ConstrainedLinearContinuousSystem([-0.1;;], HalfSpace([-1.0], -16.0))
        sol, _ = flow(heating, [18.0], (0.0, 30.0); kw...)
        tspan = (sol.t[1], sol.t[end])

        # Deterministic: the guard x ≥ 20 coincides with the boundary of the invariant: an (almost) degenerate window.
        H = hybrid_system([heating, cooling], [(1, 2, HalfSpace([-1.0], -20.0)), (2, 1, HalfSpace([1.0], 16.0))])
        windows = enabling_windows(H, 1, sol, tspan)
        @test length(windows) == 1
        @test windows[1][1] ≈ time_to(20.0) atol = 1e-6
        @test windows[1][2] == tspan[2]

        # Nondeterministic: the guard x ≥ 19 overlaps the invariant x ≤ 20.
        H = hybrid_system([heating, cooling], [(1, 2, HalfSpace([-1.0], -19.0)), (2, 1, HalfSpace([1.0], 17.0))])
        windows = enabling_windows(H, 1, sol, tspan)
        @test length(windows) == 1
        @test windows[1][1] ≈ time_to(19.0) atol = 1e-7           # exact (up to tol⋅|x| / |x'|), not up to a grid step
        @test windows[1][2] == tspan[2]

        # The guard is not reached before the final time (x(0.2) ≈ 18.63).
        sol, _ = flow(heating, [18.0], (0.0, 0.2); kw...)
        @test isempty(enabling_windows(H, 1, sol, (0.0, 0.2)))
    end

    @testset "Several windows along an oscillation" begin
        # x1 = cos t, x2 = -sin t; the guard x1 ≥ 0.5 holds for t ∈ [0, π/3] ∪ [5π/3, 7π/3] ∪ [11π/3, 4π].
        rotation = LinearContinuousSystem([0.0 1.0; -1.0 0.0])
        H = hybrid_system([rotation], [(1, 1, HalfSpace([-1.0, 0.0], -0.5))])
        sol, _ = flow(rotation, [1.0, 0.0], (0.0, 4π); kw...)
        windows = enabling_windows(H, 1, sol, (0.0, 4π))
        expected = [(0.0, π / 3), (5π / 3, 7π / 3), (11π / 3, 4π)]
        @test length(windows) == 3
        @test all(isapprox(collect(w), collect(e); atol=1e-7) for (w, e) in zip(windows, expected))
    end

    @testset "Non-polyhedral guard" begin
        # Uniform motion x' = (1, 0) from (-2, 0) through the unit disc: the guard holds for t ∈ [1, 3].
        motion = BlackBoxContinuousSystem(x -> [1.0, 0.0], 2)
        H = hybrid_system([motion], [(1, 1, Ball2([0.0, 0.0], 1.0))])
        sol, _ = flow(motion, [-2.0, 0.0], (0.0, 5.0); kw...)
        windows = enabling_windows(H, 1, sol, (0.0, 5.0))
        @test length(windows) == 1
        @test collect(windows[1]) ≈ [1.0, 3.0] atol = 1e-7       # LazySets' own tolerance of `∈` for Ball2
    end

    @testset "Several transitions: union of the windows" begin
        # x' = 1 from 0: guards x ∈ [1, 2], x ∈ [1.5, 3] and x ≥ 4 give the windows [1, 3] and [4, 5].
        motion = BlackBoxContinuousSystem(x -> [1.0], 1)
        guards = [Interval(1.0, 2.0), Interval(1.5, 3.0), HalfSpace([-1.0], -4.0)]
        H = hybrid_system([motion, motion, motion], [(1, 2, guards[1]), (1, 3, guards[2]), (1, 1, guards[3])])
        sol, _ = flow(motion, [0.0], (0.0, 5.0); kw...)
        windows = enabling_windows(H, 1, sol, (0.0, 5.0))
        @test length(windows) == 2
        @test collect(windows[1]) ≈ [1.0, 3.0] atol = 5e-8       # boundaries within the tolerance tol⋅max(1, |x|)
        @test collect(windows[2]) ≈ [4.0, 5.0] atol = 5e-8

        to(targets...) = [tr for tr in out_transitions(H, 1) if target(H, tr) in targets]
        @test enabled_transitions(H, 1, [1.7]) == to(2, 3)
        @test enabled_transitions(H, 1, [2.5]) == to(3)
        @test isempty(enabled_transitions(H, 1, [3.5]))
        # Every endpoint of a window is a time at which some transition is enabled.
        @test all(!isempty(enabled_transitions(H, 1, sol(t))) for w in windows for t in w)
    end

    @testset "Enabled transitions sorted by labels" begin
        # Labels in the opposite order than the targets (by which `out_transitions` lists them for a GraphAutomaton).
        motion = BlackBoxContinuousSystem(x -> [1.0], 1)
        automaton = GraphAutomaton(3)
        add_transition!(automaton, 1, 3, 1)
        add_transition!(automaton, 1, 2, 2)
        resets = [ConstrainedIdentityMap(1, HalfSpace([1.0], 2.0)), ConstrainedIdentityMap(1, HalfSpace([1.0], 2.0))]
        H = HybridSystem(automaton, [motion, motion, motion], resets, fill(AutonomousSwitching(), 2))
        @test [target(H, tr) for tr in out_transitions(H, 1)] == [2, 3]
        enabled = enabled_transitions(H, 1, [0.0])
        @test [symbol(H, tr) for tr in enabled] == [1, 2]
        @test target(H, choose_transition(FirstTransition(), enabled)) == 3
    end

    @testset "Helpers" begin
        @test merge_windows([(3.0, 4.0), (1.0, 2.0), (1.5, 2.5), (4.0, 4.0)]) == [(1.0, 2.5), (3.0, 4.0)]
        @test merge_windows(Tuple{Float64, Float64}[]) == Tuple{Float64, Float64}[]
        sol, _ = flow(BlackBoxContinuousSystem(x -> [1.0], 1), [0.0], (0.0, 1.0))
        ts = sample_times(sol, (0.0, 1.0), 10)
        @test first(ts) == 0.0 && last(ts) == 1.0 && issorted(ts)
        @test length(ts) == 10 * (length(sol.t) - 1) + 1
    end
end
