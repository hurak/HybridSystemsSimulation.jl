using HybridSystemsSimulation
using SciMLBase: ODEProblem, solve
using OrdinaryDiffEqTsit5: Tsit5
using Test

@testset "HybridSolution" begin
    # Two segments of x' = -x and x' = 1 - x, with a jump (and a reset x ↦ x + 1) at t = 1.
    sol1 = solve(ODEProblem((x, p, t) -> -x, [1.0], (0.0, 2.0)), Tsit5(); abstol=1e-10, reltol=1e-10)
    x1 = sol1(1.0)
    sol2 = solve(ODEProblem((x, p, t) -> 1 .- x, x1 .+ 1, (1.0, 3.0)), Tsit5(); abstol=1e-10, reltol=1e-10)
    segs = [Segment(1, (0.0, 1.0), sol1), Segment(2, (1.0, 3.0), sol2)]
    js = [Jump(1.0, :tr12, 1, 2, x1, x1 .+ 1)]
    sol = HybridSolution(segs, js, Termination.FinalTime)

    @test sol(0.5) ≈ [exp(-0.5)]
    @test sol(1.0) ≈ x1 .+ 1                  # after the jump
    @test sol(1.0, 0) ≈ x1                    # hybrid time: before the jump
    @test sol(1.0, 1) ≈ x1 .+ 1
    @test sol(2.0) ≈ 1 .+ (x1 .+ 1 .- 1) .* exp(-1.0)
    @test_throws DomainError sol(3.5)
    @test_throws DomainError sol(-0.1)
    @test_throws DomainError sol(2.0, 0)      # t = 2 is not in the first segment
    @test_throws DomainError sol(0.5, 2)

    @test visited_modes(sol) == [1, 2]
    @test jump_times(sol) == [1.0]
    @test final_mode(sol) == 2
    @test final_state(sol) ≈ sol2(3.0)
    @test tspan(sol) == (0.0, 3.0)
    @test termination(sol) == Termination.FinalTime
    @test length(sol) == 2 && sol[end] === segs[2] && collect(sol) == segs

    # The first segment stops at t = 1 even though the solver integrated up to t = 2.
    @test first(times(segs[1])) == 0.0 && last(times(segs[1])) == 1.0
    @test all(t -> 0.0 <= t <= 1.0, times(segs[1]))
    @test state_values(segs[1]) ≈ sol1.(times(segs[1]))

    @test_throws ArgumentError HybridSolution(segs, Jump{Float64, Symbol, Int, Vector{Float64}}[], Termination.FinalTime)
    @test occursin("2 segment(s), 1 jump(s)", sprint(show, MIME"text/plain"(), sol))
    @test occursin("2 segment(s), 1 jump(s)", sprint(show, sol))                   # also in print/println
    @test sprint(show, js[1]) == "Jump at t = 1.0 from the mode 1 to the mode 2: $(x1) → $(x1 .+ 1)"
    @test sprint(show, segs[1]) == "Segment in the mode 1 on [0.0, 1.0]"

    @testset "Events" begin
        # An autonomous jump (constructed without an event) and one triggered by an event.
        @test isnothing(js[1].event)
        @test !occursin("event", sprint(show, js[1]))
        jump_press = Jump(1.0, :tr12, 1, 2, x1, x1 .+ 1, :press)
        @test jump_press.event == :press
        @test sprint(show, jump_press) ==
              "Jump at t = 1.0 from the mode 1 to the mode 2: $(x1) → $(x1 .+ 1) (event :press)"

        # No ignored events by default.
        @test isempty(ignored_events(sol))
        @test !occursin("ignored", sprint(show, sol))

        ignored = [IgnoredEvent(0.5, :press, 1, sol(0.5)), IgnoredEvent(2.5, :reset, 2, sol(2.5))]
        sol_events = HybridSolution(segs, [jump_press], Termination.FinalTime, ignored)
        @test ignored_events(sol_events) == ignored
        @test [e.time for e in ignored_events(sol_events)] == [0.5, 2.5]
        @test occursin("2 ignored event(s)", sprint(show, sol_events))
        @test sprint(show, ignored[1]) == "Event :press at t = 0.5 ignored in the mode 1 at the state $(sol(0.5))"
        @test only(jumps(sol_events)).event == :press
        @test_throws ArgumentError HybridSolution(segs, js, Termination.FinalTime, reverse(ignored))   # not sorted
    end
end
