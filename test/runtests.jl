# Test suite. Run from anywhere with: julia test/runtests.jl
using Test, LinearAlgebra

include("../src/Direct_Stiffness.jl")
include("helpers.jl")

@testset "DirectStiffness" begin
    include("test_regression.jl")
    include("test_stiffness.jl")
    include("test_equilibrium.jl")
    include("test_reference.jl")
    include("test_elements.jl")
    include("test_input_errors.jl")
    include("test_dofmap.jl")
end
