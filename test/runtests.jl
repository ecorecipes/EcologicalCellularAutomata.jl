using Test
using EcologicalCellularAutomata
using CellularAutomataCore
using Random

@testset "EcologicalCellularAutomata" begin
    include("test_registry.jl")
    include("test_models.jl")
    include("test_interfaces.jl")
    include("test_errors.jl")
    include("test_docstrings.jl")
    include("test_aqua.jl")
    include("test_jet.jl")
end
