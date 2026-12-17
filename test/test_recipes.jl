using HybridSystemsSimulation
using HybridSystems, MathematicalSystems, LazySets
using RecipesBase: RecipesBase, apply_recipe
using Test

# Normally defined by the plotting package (Plots.jl), needed by the recipes to process the attributes.
RecipesBase.is_key_supported(::Symbol) = true

# The series produced by the plotting recipe (without Plots.jl): attributes and data of each series.
series(sol; kwargs...) = apply_recipe(Dict{Symbol, Any}(kwargs), sol)
attribute(s, key) = get(s.plotattributes, key, nothing)

@testset "Plotting recipes" begin
    # The deterministic thermostat (mode 1 = on, mode 2 = off) from 22 °C in the mode off.
    automaton = GraphAutomaton(2)
    add_transition!(automaton, 1, 2, 1)
    add_transition!(automaton, 2, 1, 2)
    on = ConstrainedAffineContinuousSystem([-0.1;;], [5.0], HalfSpace([1.0], 20.0))
    off = ConstrainedLinearContinuousSystem([-0.1;;], HalfSpace([-1.0], -16.0))
    resets = [ConstrainedIdentityMap(1, HalfSpace([-1.0], -20.0)), ConstrainedIdentityMap(1, HalfSpace([1.0], 16.0))]
    H = HybridSystem(automaton, [on, off], resets, [AutonomousSwitching()])
    sol = simulate(H, 2, [22.0], 10.0)
    nseg, njump = length(segments(sol)), length(jumps(sol))

    @testset "One component: colored by mode" begin
        ss = series(sol)
        @test length(ss) == nseg + njump
        segs, js = ss[1:nseg], ss[(nseg + 1):end]
        @test [attribute(s, :seriescolor) for s in segs] == visited_modes(sol)
        # Only the first segment of each mode in the legend.
        @test [attribute(s, :label) for s in segs[1:2]] == ["mode 2", "mode 1"]
        @test all(attribute(s, :primary) == false for s in segs[3:end])
        # The data: times within the segments (dense), states from the solution.
        t, x = segs[1].args
        @test first(t) == 0.0 && last(t) == segments(sol)[1].tspan[2] && length(t) > 50
        @test x ≈ [sol(τ, 0)[1] for τ in t]
        # Jumps: dashed gray vertical lines at the jump times.
        @test all(attribute(s, :linestyle) == :dash && attribute(s, :seriescolor) == :gray for s in js)
        @test [first(s.args[1]) for s in js] == jump_times(sol)
        @test attribute(segs[1], :xguide) == "t" && attribute(segs[1], :yguide) == "x1"
    end

    @testset "Options" begin
        @test length(series(sol; show_jumps=false)) == nseg
        @test all(attribute(s, :seriescolor) == 1 for s in series(sol; color_by=:component, show_jumps=false))
        @test length(first(series(sol; plotdensity=10)).args[1]) < length(first(series(sol)).args[1])
        @test_throws ArgumentError series(sol; idxs=2)
        @test_throws ArgumentError series(sol; color_by=:nonsense)
        @test attribute(first(series(sol; xguide="time (s)")), :xguide) == "time (s)"   # user attributes win
    end

    @testset "Several components and phase portraits" begin
        # Bouncing ball: height and velocity.
        g, e = 9.81, 0.8
        ball = GraphAutomaton(1)
        add_transition!(ball, 1, 1, 1)
        flight = ConstrainedAffineContinuousSystem([0.0 1.0; 0.0 0.0], [0.0, -g], HalfSpace([-1.0, 0.0], 0.0))
        bounce = ConstrainedLinearMap([1.0 0.0; 0.0 -e], HPolyhedron([HalfSpace([1.0, 0.0], 0.0), HalfSpace([0.0, 1.0], 0.0)]))
        Hb = HybridSystem(ball, [flight], [bounce], [AutonomousSwitching()])
        solb = simulate(Hb, 1, [1.0, 0.0], 1.5)
        ns, nj = length(segments(solb)), length(jumps(solb))

        ss = series(solb)                                    # both components against time, colored by component
        @test length(ss) == 2ns + 2nj
        @test [attribute(s, :label) for s in ss[1:2]] == ["x1", "x2"]
        @test [attribute(s, :seriescolor) for s in ss[1:2]] == [1, 2]

        ss = series(solb; idxs=(1, 2))                       # phase portrait: velocity against height
        @test length(ss) == ns + nj
        h, v = ss[1].args
        @test h[1] == 1.0 && v[1] == 0.0
        @test attribute(ss[1], :xguide) == "x1" && attribute(ss[1], :yguide) == "x2"
        jump_series = ss[ns + 1]                             # the first bounce: the velocity changes sign
        @test jump_series.args[2][1] < 0 < jump_series.args[2][2]
        @test_throws ArgumentError series(solb; idxs=(1, 2, 3))
    end

    @testset "Names of the modes" begin
        segs = series(sol; mode_labels=["on", "off"])[1:2]
        @test [attribute(s, :label) for s in segs] == ["off", "on"]
        segs = series(sol; mode_labels=Dict(1 => :heating, 2 => :cooling))[1:2]
        @test [attribute(s, :label) for s in segs] == ["cooling", "heating"]
    end

    @testset "Inputs" begin
        # The heater x' = -x + u with full power u = 4 when on (mode 1, x ≤ 2), none when off (mode 2, x ≥ 1).
        U = Interval(0.0, 5.0)
        on = ConstrainedLinearControlContinuousSystem([-1.0;;], [1.0;;], HalfSpace([1.0], 2.0), U)
        off = ConstrainedLinearControlContinuousSystem([-1.0;;], [1.0;;], HalfSpace([-1.0], -1.0), U)
        resets = [ConstrainedIdentityMap(1, HalfSpace([-1.0], -2.0)), ConstrainedIdentityMap(1, HalfSpace([1.0], 1.0))]
        H = HybridSystem(automaton, [on, off], resets, [AutonomousSwitching()])
        sol_u = simulate(H, 1, [1.0], 2.0; input=(q, x, t) -> q == 1 ? 4.0 : 0.0)
        nseg_u = length(segments(sol_u))
        ss = series(sol_u; variable=:input)
        @test length(ss) == nseg_u + length(jumps(sol_u))
        t, u = ss[1].args
        @test all(==(4.0), u) && all(==(0.0), ss[2].args[2])
        @test attribute(ss[1], :yguide) == "u1"
        @test ss[nseg_u + 1].args == ([jump_times(sol_u)[1], jump_times(sol_u)[1]], [4.0, 0.0])   # the jump of the input
        @test attribute(series(sol_u; variable=:input, color_by=:component)[1], :label) == "u1"
        @test_throws ArgumentError series(sol_u; variable=:output)
        @test_throws ArgumentError series(sol; variable=:input)                  # simulated without an input
    end

    @testset "Events" begin
        # A button-controlled LED (off = 1, dim = 2, bright = 3; ẋ = 1): :press switches on (x⁺ = 0) and from dim to
        # bright (x ≤ 2); :off switches off from dim (x ≥ 2) and from bright.
        automaton = GraphAutomaton(3)
        add_transition!(automaton, 1, 2, 1)
        add_transition!(automaton, 2, 3, 2)
        add_transition!(automaton, 2, 1, 3)
        add_transition!(automaton, 3, 1, 4)
        clock = ConstrainedAffineContinuousSystem(zeros(1, 1), [1.0], HalfSpace([-1.0], 0.0))
        resets = [ConstrainedLinearMap(zeros(1, 1), Universe(1)), ConstrainedIdentityMap(1, HalfSpace([1.0], 2.0)),
                  ConstrainedIdentityMap(1, HalfSpace([-1.0], -2.0)), ConstrainedIdentityMap(1, Universe(1))]
        H_LED = HybridSystem(automaton, [clock, clock, clock], resets, fill(ControlledSwitching(), 4))
        H_LED.ext[:events] = [:press, :press, :off, :off]
        # :off at 1.5 ignored (x = 0.5 < 2), at 4.0 effective (x = 3); :press at 1.0 and 5.0 effective.
        sol_e = simulate(H_LED, 1, [0.0], 6.0; events=[(1.0, :press), (1.5, :off), (4.0, :off), (5.0, :press)])
        @test length(ignored_events(sol_e)) == 1

        ss = series(sol_e)
        markers = filter(s -> attribute(s, :seriestype) == :scatter, ss)
        @test length(ss) == length(segments(sol_e)) + length(jumps(sol_e)) + 3
        @test [attribute(s, :label) for s in markers] == ["press", "off", "off (ignored)"]
        press, off, off_ignored = markers
        @test press.args[1] == [1.0, 5.0] && press.args[2] ≈ [1.0, 4.0]            # at the states before the jumps
        @test off.args[1] == [4.0] && off.args[2] ≈ [3.0]
        @test off_ignored.args[1] == [1.5] && off_ignored.args[2] ≈ [0.5]
        @test attribute(press, :markershape) == :circle
        @test attribute(off, :markershape) == attribute(off_ignored, :markershape) == :diamond
        @test attribute(off, :markercolor) == :black && attribute(off_ignored, :markercolor) == :white

        # Phase portrait: the markers at the states.
        markers_phase = filter(s -> attribute(s, :seriestype) == :scatter, series(sol_e; idxs=(1, 1)))
        @test markers_phase[3].args[1] ≈ [0.5] && markers_phase[3].args[2] ≈ [0.5]

        # Switched off; and no markers without events.
        @test !any(s -> attribute(s, :seriestype) == :scatter, series(sol_e; show_events=false))
        @test !any(s -> attribute(s, :seriestype) == :scatter, series(sol))
    end
end
