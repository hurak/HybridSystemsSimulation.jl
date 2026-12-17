using HybridSystemsSimulation
using HybridSystemsSimulation: event_names, event_alphabet, check_event_names, timed_word, check_events
using HybridSystems, MathematicalSystems, LazySets
using Test

# The button-controlled LED: mode 1 = off, 2 = dim, 3 = bright; ẋ = 1, x ≥ 0 in all modes. All transitions are
# triggered by pressing the button: off → dim (x⁺ = 0), dim → off (x ≥ 2), dim → bright (x ≤ 2), bright → off.
function button_LED(; events=[:press, :press, :press, :press])
    automaton = GraphAutomaton(3)
    add_transition!(automaton, 1, 2, 1)
    add_transition!(automaton, 2, 3, 2)
    add_transition!(automaton, 2, 1, 3)
    add_transition!(automaton, 3, 1, 4)
    clock = ConstrainedAffineContinuousSystem(zeros(1, 1), [1.0], HalfSpace([-1.0], 0.0))
    resets = [ConstrainedLinearMap(zeros(1, 1), Universe(1)),
              ConstrainedIdentityMap(1, HalfSpace([1.0], 2.0)),
              ConstrainedIdentityMap(1, HalfSpace([-1.0], -2.0)),
              ConstrainedIdentityMap(1, Universe(1))]
    H = HybridSystem(automaton, [clock, clock, clock], resets, fill(ControlledSwitching(), 4))
    isnothing(events) || (H.ext[:events] = events)
    return H
end

transition_with(H, σ) = only(tr for tr in transitions(H) if symbol(H, tr) == σ)

@testset "Events" begin
    @testset "Event names of the transitions" begin
        H = button_LED()
        @test all(event_name(H, tr) == :press for tr in transitions(H))
        @test event_alphabet(H) == [:press]
        @test isnothing(check_event_names(H))

        # Mixed: some transitions autonomous.
        H = button_LED(events=[:press, :press, nothing, :reset])
        @test isnothing(event_name(H, transition_with(H, 3)))
        @test event_name(H, transition_with(H, 4)) == :reset
        @test event_alphabet(H) == [:press, :reset]

        # No event names: all transitions autonomous.
        H = button_LED(events=nothing)
        @test isnothing(event_names(H))
        @test all(isnothing(event_name(H, tr)) for tr in transitions(H))
        @test isempty(event_alphabet(H))
        @test isnothing(check_event_names(H))

        # Invalid event names.
        H = button_LED(events=[:press, :press])                     # too short
        @test_throws ArgumentError check_event_names(H)
        @test_throws ArgumentError event_name(H, transition_with(H, 4))
        H = button_LED(events=Dict(1 => :press))                    # not a vector
        @test_throws ArgumentError event_name(H, transition_with(H, 1))
    end

    @testset "Timed word" begin
        @test timed_word(nothing) == Tuple{Float64, Symbol}[]
        @test timed_word([(1, :press), (2.5, :press)]) == [(1.0, :press), (2.5, :press)]
        @test timed_word([1 => :press, 2.5 => :reset]) == [(1.0, :press), (2.5, :reset)]
        @test timed_word(((0.5, :a), (0.5, :b))) == [(0.5, :a), (0.5, :b)]     # any iterable; order kept

        # One sequence of times per event, merged; simultaneous events ordered as the fields.
        @test timed_word((press=[1.0, 3.0], reset=[2.0, 3.0])) == [(1.0, :press), (2.0, :reset), (3.0, :press),
                                                                   (3.0, :reset)]
        @test timed_word((reset=[3.0], press=[3.0])) == [(3.0, :reset), (3.0, :press)]
        @test timed_word((press=2.0,)) == [(2.0, :press)]                        # a single time

        # Invalid events.
        @test_throws ArgumentError timed_word([(2.0, :press), (1.0, :press)])    # not sorted
        @test_throws ArgumentError timed_word([(1.0, :press, 3)])                # not a pair
        @test_throws ArgumentError timed_word([:press])
        @test_throws ArgumentError timed_word([(Inf, :press)])
        @test_throws ArgumentError timed_word([("1.0", :press)])
        @test_throws ArgumentError timed_word([(1.0, nothing)])
        @test_throws ArgumentError timed_word(Dict(:press => [1.0]))            # order of simultaneous undefined
    end

    @testset "Events checked against the hybrid system" begin
        H = button_LED()
        @test isnothing(check_events(H, timed_word([(1.0, :press)])))
        @test isnothing(check_events(H, timed_word(nothing)))
        @test_throws ArgumentError check_events(H, timed_word([(1.0, :pres)]))  # a typo
        @test_throws ArgumentError check_events(button_LED(events=nothing), timed_word([(1.0, :press)]))
        @test isnothing(check_events(button_LED(events=nothing), timed_word(nothing)))
    end
end
