using HybridSystemsSimulation: flow, isinside
using MathematicalSystems, LazySets
using OrdinaryDiffEqTsit5: Tsit5
using Test

@testset "Flow" begin
    kw = (abstol=1e-10, reltol=1e-10)
    heating = ConstrainedAffineContinuousSystem([-0.1;;], [5.0], HalfSpace([1.0], 20.0))   # x' = -0.1x + 5, x ≤ 20

    @testset "Leaving the invariant" begin
        sol, forced = flow(heating, [18.0], (0.0, 30.0); kw...)
        @test forced
        @test sol.t[end] ≈ 10 * log(32 / 30) atol = 1e-6            # x(t) = 50 - 32 exp(-0.1t) reaches 20
        @test sol.u[end][1] ≈ 20.0 atol = 5e-7                     # outside by at most tol⋅|x| = 2e-7
        @test isinside(sol.u[end], HalfSpace([1.0], 20.0))          # still inside up to the tolerance
    end

    @testset "Reaching the final time" begin
        sol, forced = flow(heating, [18.0], (0.0, 0.5); kw...)
        @test !forced
        @test sol.t[end] == 0.5
        @test sol(0.25)[1] ≈ 50 - 32 * exp(-0.025) atol = 1e-8   # dense output (interpolation)
    end

    @testset "Starting at the boundary" begin
        sol, forced = flow(heating, [20.0], (0.0, 30.0); kw...)     # moving out: leaves at once
        @test forced && sol.t[end] < 1e-6
        sol, forced = flow(heating, [20.0 + 1e-10], (0.0, 30.0); kw...)   # slightly outside (within tolerance)
        @test forced && sol.t[end] < 1e-6
        cooling = ConstrainedLinearContinuousSystem([-0.1;;], HalfSpace([1.0], 20.0))
        sol, forced = flow(cooling, [20.0], (0.0, 1.0); kw...)      # moving in: stays
        @test !forced && sol.t[end] == 1.0
    end

    @testset "Initial state outside the invariant" begin
        @test_throws DomainError flow(heating, [21.0], (0.0, 1.0))
    end

    @testset "Unconstrained system" begin
        sol, forced = flow(@system(x' = -x, dim=1), [1.0], (0.0, 2.0); kw...)
        @test !forced
        @test sol.u[end][1] ≈ exp(-2.0) atol = 1e-8
    end

    @testset "Box invariant in 2D" begin
        # Rotation x1' = x2, x2' = -x1 from (0, 1) inside the box |x1| ≤ 0.5, |x2| ≤ 2: leaves through x1 = 0.5.
        rotation = ConstrainedLinearContinuousSystem([0.0 1.0; -1.0 0.0], Hyperrectangle([0.0, 0.0], [0.5, 2.0]))
        sol, forced = flow(rotation, [0.0, 1.0], (0.0, 10.0); kw...)
        @test forced
        @test sol.t[end] ≈ asin(0.5) atol = 1e-6
        @test sol.u[end] ≈ [0.5, cos(asin(0.5))] atol = 1e-6
    end

    @testset "Nonlinear (black-box) system and solver options" begin
        sys = ConstrainedBlackBoxContinuousSystem(x -> [1.0], 1, HalfSpace([1.0], 1.0))   # x' = 1, x ≤ 1
        sol, forced = flow(sys, [0.0], (0.0, 5.0); alg=Tsit5(), kw...)
        @test forced
        @test sol.t[end] ≈ 1.0 atol = 1e-6
    end

    @testset "Inputs" begin
        # x' = u with the open-loop input u(t) = cos t, x(0) = 0: x(t) = sin t, leaving x ≤ 0.5 at t = π/6.
        sys = ConstrainedLinearControlContinuousSystem([0.0;;], [1.0;;], HalfSpace([1.0], 0.5), Interval(-1.0, 1.0))
        sol, forced = flow(sys, [0.0], (0.0, 1.0); input=(x, t) -> cos(t), kw...)
        @test forced
        @test sol.t[end] ≈ π / 6 atol = 1e-6
        @test sol(0.3)[1] ≈ sin(0.3) atol = 1e-8
        # A state feedback u = -x from x(0) = 0.4: x(t) = 0.4 exp(-t) never leaves.
        sol, forced = flow(sys, [0.4], (0.0, 1.0); input=(x, t) -> -x, kw...)
        @test !forced
        @test sol.u[end][1] ≈ 0.4 * exp(-1) atol = 1e-8
        @test_throws ArgumentError flow(sys, [0.0], (0.0, 1.0))                   # the input is missing
    end
end
