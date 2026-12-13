using HybridSystemsSimulation: invariant_set, guard_set, isinside, halfspaces, margins!
using HybridSystems, MathematicalSystems, LazySets
using Test

@testset "Sets" begin
    # Two modes, a constrained (guard x ≥ 20) and an unconstrained reset map.
    automaton = GraphAutomaton(2)
    add_transition!(automaton, 1, 2, 1)
    add_transition!(automaton, 2, 1, 2)
    sys1 = ConstrainedAffineContinuousSystem([-0.1;;], [5.0], HalfSpace([1.0], 20.0))
    sys2 = LinearContinuousSystem([-0.1;;])
    resets = [ConstrainedIdentityMap(1, HalfSpace([-1.0], -20.0)), IdentityMap(1)]
    H = HybridSystem(automaton, [sys1, sys2], resets, [AutonomousSwitching()])
    tr12, = out_transitions(H, 1)
    tr21, = out_transitions(H, 2)

    @test invariant_set(sys1) == HalfSpace([1.0], 20.0)
    @test invariant_set(sys2) == Universe(1)
    @test guard_set(H, tr12) == HalfSpace([-1.0], -20.0)
    @test guard_set(H, tr21) == Universe(1)

    X = HalfSpace([1.0], 20.0)
    @test isinside([19.0], X)
    @test isinside([20.0 + 1e-10], X)                     # tolerated numerical error at the boundary
    @test !isinside([20.0 + 1e-6], X)
    @test !isinside([20.0 + 1e-10], X; tol=0.0)
    # The tolerance is relative for large states (tol⋅‖x‖) and absolute for small ones; scaling a halfspace changes nothing.
    @test isinside([1e6 + 1e-3], HalfSpace([1.0], 1e6))
    @test !isinside([1e6 + 1e-1], HalfSpace([1.0], 1e6))
    @test isinside([1e6 + 1e-3], HalfSpace([1e3], 1e9))
    @test !isinside([1e-6], HalfSpace([1.0], 0.0))
    @test isinside([1e-9], HalfSpace([1e3], 0.0))
    @test isinside([1e6, 1e-3], HalfSpace([0.0, 1.0], 0.0))   # relative to the whole state, not to the component
    @test isinside([1e6], Universe(1))
    @test isinside([0.5, 0.0], Ball2([0.0, 0.0], 1.0))    # non-polyhedral set: exact membership
    @test !isinside([1.5, 0.0], Ball2([0.0, 0.0], 1.0))
    @test isinside([1.0, 5.0], HalfSpace([1.0], 2.0) × Universe(1))   # polyhedral, but not an AbstractPolyhedron

    hs = halfspaces(Hyperrectangle([0.0, 0.0], [1.0, 2.0]))
    @test length(hs) == 4
    @test isempty(halfspaces(Universe(2)))
    @test_throws ArgumentError halfspaces(Ball2([0.0], 1.0))
    out = zeros(4)
    margins!(out, hs, [0.5, 0.0])
    @test sort(out) ≈ [0.5, 1.5, 2.0, 2.0]
    @test all(margins!(zeros(4), hs, [1.0, 0.0]) .>= 0) && minimum(margins!(zeros(4), hs, [1.0, 0.0])) == 0
end
