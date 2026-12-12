using HybridSystemsSimulation
using HybridSystemsSimulation: transition_time, choose_transition
using Random
using Test

@testset "Transition timing" begin
    windows = [(1.0, 2.0), (3.0, 3.0), (4.0, 6.0)]

    @testset "Earliest" begin
        @test transition_time(Earliest(), windows, true) == 1.0
        @test transition_time(Earliest(), windows, false) == 1.0       # takes the transition even if not forced
        @test isnothing(transition_time(Earliest(), Tuple{Float64, Float64}[], true))
    end

    @testset "Latest" begin
        @test transition_time(Latest(), windows, true) == 6.0
        @test isnothing(transition_time(Latest(), windows, false))     # stays if not forced
        @test isnothing(transition_time(Latest(), Tuple{Float64, Float64}[], true))
    end

    @testset "RandomTime" begin
        @test_throws ArgumentError RandomTime(stay_probability=1.5)
        timing = RandomTime(Xoshiro(1))
        τs = [transition_time(timing, windows, true) for _ in 1:10_000]
        @test all(τ -> 1.0 <= τ <= 2.0 || 4.0 <= τ <= 6.0, τs)         # never the isolated instant 3.0
        @test isapprox(count(<=(2.0), τs) / length(τs), 1 / 3; atol=0.02)  # uniform in time: lengths 1 and 2

        # Only isolated instants: one of them is chosen.
        points = [(1.0, 1.0), (2.0, 2.0)]
        @test Set(transition_time(timing, points, true) for _ in 1:100) == Set([1.0, 2.0])

        # Staying when not forced.
        @test all(isnothing, transition_time(RandomTime(Xoshiro(1); stay_probability=1.0), windows, false) for _ in 1:100)
        @test !any(isnothing, transition_time(RandomTime(Xoshiro(1); stay_probability=0.0), windows, false) for _ in 1:100)
        @test all(!isnothing, transition_time(RandomTime(Xoshiro(1); stay_probability=1.0), windows, true) for _ in 1:100)
        timing_03 = RandomTime(Xoshiro(1); stay_probability=0.3)
        stays = count(isnothing, transition_time(timing_03, windows, false) for _ in 1:10_000)
        @test isapprox(stays / 10_000, 0.3; atol=0.02)

        # Reproducibility
        @test transition_time(RandomTime(Xoshiro(7)), windows, true) == transition_time(RandomTime(Xoshiro(7)), windows, true)
    end
end

@testset "Transition choice" begin
    @test choose_transition(FirstTransition(), [:b, :a, :c]) == :b
    choice = RandomTransition(Xoshiro(1))
    @test Set(choose_transition(choice, [:a, :b, :c]) for _ in 1:100) == Set([:a, :b, :c])
    @test choose_transition(RandomTransition(), [:a]) == :a
end
