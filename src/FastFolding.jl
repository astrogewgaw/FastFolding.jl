module FastFolding

using Crunch: crunch, crunch!
using LinearAlgebra: \
using Statistics: mean, median, quantile, std
using TimeDomainRadioData: TimeSeries, sampletime, withdata

export Boxcars, Peak, Periodogram, cluster1d, clusterpeaks, crunch, crunch!, deredden
export dsmoments, fastrunmed, ffa, ffa!, ffafreq, ffaprd, ffasearch, findpeaks
export flagharmonics, frequencies, harmonic, normalise, periodogram, runmed, snr, snr!
export tobs, widths

include("fractions.jl")
include("transform.jl")
include("snr.jl")
include("downsample.jl")
include("running_median.jl")
include("timeseries.jl")
include("periodogram.jl")
include("clustering.jl")
include("peaks.jl")
include("harmonics.jl")
include("timedomain.jl")

end
