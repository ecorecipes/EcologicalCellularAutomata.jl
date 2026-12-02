using JET
using EcologicalCellularAutomata
using Test

@testset "JET static analysis" begin
    JET.test_package(EcologicalCellularAutomata; target_modules = (EcologicalCellularAutomata,), toplevel_logger = nothing)
end
