using FastFolding
using Random
using Statistics
using Test
using TimeDomainRadioData

@testset "FastFolding.jl" begin
    include("transform.jl")
    include("snr.jl")
    include("downsample.jl")
    include("running_median.jl")
    include("periodogram.jl")
    include("peaks.jl")
    include("timedomain.jl")
end
