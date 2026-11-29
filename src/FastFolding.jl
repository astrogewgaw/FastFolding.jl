module FastFolding

using Crunch: crunch, crunch!
using Statistics: mean, std

export Periodogram, crunch, crunch!, deredden, dsvariance, fastrunmed, ffa, ffa!, ffafreq, ffaprd, ffasearch, frequencies, normalise, periodogram, runmed, snr, snr!, tobs, widths

include("transform.jl")
include("snr.jl")
include("downsample.jl")
include("running_median.jl")
include("timeseries.jl")
include("periodogram.jl")

end
