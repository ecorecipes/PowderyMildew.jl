using Test
using PowderyMildew

@testset "PowderyMildew" begin
    include("test_hamelin.jl")
    include("test_leaf_model.jl")
    include("test_spatial.jl")
    include("test_interventions.jl")
    include("test_interfaces.jl")
    include("test_decision_analysis.jl")
    include("test_docstrings.jl")
    include("test_aqua.jl")
    include("test_jet.jl")
end
