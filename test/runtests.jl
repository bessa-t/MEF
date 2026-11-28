# Test suite. Run from anywhere with: julia test/runtests.jl
using Test, LinearAlgebra

include("../src/Direct_Stiffness.jl")
include("helpers.jl")

@testset "DirectStiffness" begin
    # every test_*.jl file present in this folder
    for file in filter(f -> occursin(r"^test_.*\.jl$", f), readdir(@__DIR__))
        include(file)
    end
end
