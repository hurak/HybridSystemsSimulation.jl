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

    @testset "Simulation with events" begin
        modes_and_events(sol) = (visited_modes(sol), [jump.event for jump in jumps(sol)])

        @testset "Button-controlled LED" begin
            # off →(1) dim →(2, x = 1 ≤ 2) bright →(3) off →(4) dim →(7, x = 3 > 2) off
            presses = [(1.0, :press), (2.0, :press), (3.0, :press), (4.0, :press), (7.0, :press)]
            sol = @test_logs simulate(button_LED(), 1, [0.0], 10.0; events=presses)
            @test termination(sol) == Termination.FinalTime
            @test visited_modes(sol) == [1, 2, 3, 1, 2, 1]
            @test jump_times(sol) == [1.0, 2.0, 3.0, 4.0, 7.0]              # exactly the times of the events
            @test all(jump.event == :press for jump in jumps(sol))
            @test jumps(sol)[1].state_after == [0.0]                         # the reset x⁺ = 0
            @test jumps(sol)[2].state_before ≈ [1.0]
            @test final_state(sol) ≈ [6.0]
            @test isempty(ignored_events(sol))

            # The same events given as one vector of times per event.
            sol2 = simulate(button_LED(), 1, [0.0], 10.0; events=(press=first.(presses),))
            @test visited_modes(sol2) == visited_modes(sol) && jump_times(sol2) == jump_times(sol)

            # Without events, nothing happens.
            @test visited_modes(simulate(button_LED(), 1, [0.0], 10.0)) == [1]
        end

        @testset "Events are consumed; simultaneous events in their order" begin
            # Two presses at the same time: off → dim, then (in dim, x = 0) dim → bright.
            sol = simulate(button_LED(), 1, [0.0], 5.0; events=[(1.0, :press), (1.0, :press)])
            @test visited_modes(sol) == [1, 2, 3]
            @test jump_times(sol) == [1.0, 1.0]

            # An event at the initial time.
            sol = simulate(button_LED(), 1, [0.0], 5.0; events=[(0.0, :press)])
            @test visited_modes(sol) == [1, 2] && jump_times(sol) == [0.0]
        end

        @testset "Ignored events" begin
            # Pressing (:press) switches on and to bright; switching off (:off) only from dim after 2 time units
            # (x ≥ 2), or from bright.
            H = button_LED(events=[:press, :press, :off, :off])
            events = [(1.0, :press), (1.5, :off), (2.5, :off), (4.0, :off), (5.0, :off)]
            sol = @test_logs simulate(H, 1, [0.0], 6.0; events)
            # :off at 1.5 in dim (x = 0.5 < 2: the guard is false) and at 2.5 (x = 1.5) ignored; at 4.0 (x = 3) dim →
            # off; at 5.0 in off (no transition with :off) ignored.
            @test modes_and_events(sol) == ([1, 2, 1], [:press, :off])
            @test jump_times(sol) == [1.0, 4.0]
            ignored = ignored_events(sol)
            @test [e.time for e in ignored] == [1.5, 2.5, 5.0]
            @test all(e.event == :off for e in ignored)
            @test [e.mode for e in ignored] == [2, 2, 1]
            @test ignored[1].state ≈ [0.5] && ignored[2].state ≈ [1.5]
            @test occursin("3 ignored event(s)", sprint(show, sol))
        end

        @testset "Events outside the time span" begin
            # Before the initial time: not processed (nor recorded); at the final time: no jump (nor recorded).
            sol = simulate(button_LED(), 1, [0.0], (2.0, 6.0); events=[(1.0, :press), (3.0, :press), (6.0, :press)])
            @test visited_modes(sol) == [1, 2] && jump_times(sol) == [3.0]
            @test isempty(ignored_events(sol))
        end

        @testset "Autonomous transition first at the same time" begin
            # dim → bright is autonomous (x ≤ 2), enabled right after the press switching on (x⁺ = 0); dim → off by a
            # press only for x ≥ 2. The second press at the same time is processed after the autonomous transition,
            # in bright (→ off); processed first, in dim, it would be ignored.
            H = button_LED(events=[:press, nothing, :press, :press])
            sol = simulate(H, 1, [0.0], 5.0; events=[(1.0, :press), (1.0, :press)])
            @test modes_and_events(sol) == ([1, 2, 3, 1], [:press, nothing, :press])
            @test jump_times(sol) == [1.0, 1.0, 1.0]
            @test isempty(ignored_events(sol))
        end

        @testset "Latest() not affected by ignored events" begin
            # Mode 1: ẋ = 1, x ≤ 3; the autonomous transition to mode 2 is enabled only for x ≤ 1, the one triggered by
            # :e only for x ≥ 5 (never). With Latest(), the autonomous transition is taken at the latest time it is
            # enabled (t = 1), although the state leaves the invariant only at t = 3, after the (ignored) event at
            # t = 2.
            automaton = GraphAutomaton(2)
            add_transition!(automaton, 1, 2, 1)
            add_transition!(automaton, 1, 2, 2)
            one = ConstrainedAffineContinuousSystem(zeros(1, 1), [1.0], HalfSpace([1.0], 3.0))
            two = AffineContinuousSystem(zeros(1, 1), [1.0])
            resets = [ConstrainedIdentityMap(1, HalfSpace([1.0], 1.0)),
                      ConstrainedIdentityMap(1, HalfSpace([-1.0], -5.0))]
            H = HybridSystem(automaton, [one, two], resets, [AutonomousSwitching(), ControlledSwitching()])
            H.ext[:events] = [nothing, :e]
            sol = @test_logs simulate(H, 1, [0.0], 4.0; events=[(2.0, :e)], transition_timing=Latest())
            @test termination(sol) == Termination.FinalTime
            @test visited_modes(sol) == [1, 2]
            @test only(jump_times(sol)) ≈ 1.0 atol = 1e-6
            @test isnothing(only(jumps(sol)).event)
            @test only(ignored_events(sol)).mode == 2                       # the event comes in mode 2
        end

        @testset "Solver stops merged with those given by the user" begin
            sol = simulate(button_LED(), 1, [0.0], 5.0; events=[(1.0, :press), (2.0, :press)], tstops=[0.5, 1.5])
            @test visited_modes(sol) == [1, 2, 3] && jump_times(sol) == [1.0, 2.0]
            @test 0.5 in times(segments(sol)[1])
        end

        @testset "Invalid events" begin
            @test_throws ArgumentError simulate(button_LED(), 1, [0.0], 5.0; events=[(1.0, :pres)])
            @test_throws ArgumentError simulate(button_LED(events=nothing), 1, [0.0], 5.0; events=[(1.0, :press)])
            @test_throws ArgumentError simulate(button_LED(events=[:press]), 1, [0.0], 5.0)
            @test_throws ArgumentError simulate(button_LED(), 1, [0.0], 5.0; events=[(2.0, :press), (1.0, :press)])
        end
    end
end
