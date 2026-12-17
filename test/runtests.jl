using HybridSystemsSimulation
using Test

@testset "HybridSystemsSimulation.jl" begin
    include("test_semantics.jl")
    include("test_sets.jl")
    include("test_dynamics.jl")
    include("test_events.jl")
    include("test_flow.jl")
    include("test_enabledness.jl")
    include("test_solution.jl")
    include("test_simulate.jl")
    include("test_inputs.jl")
    include("test_recipes.jl")
end
