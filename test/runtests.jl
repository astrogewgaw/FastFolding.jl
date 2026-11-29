using FastFolding
using Random
using Statistics
using Test

@testset "FastFolding.jl" begin
    include("transform.jl")
    include("snr.jl")
    include("downsample.jl")
end
