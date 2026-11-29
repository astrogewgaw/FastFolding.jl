using FastFolding
using Random
using Statistics
using Test

@testset "FastFolding.jl" begin
    include("transform.jl")
    include("snr.jl")
    include("downsample.jl")
    include("running_median.jl")
    include("periodogram.jl")
    include("peaks.jl")
end
