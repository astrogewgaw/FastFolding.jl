module FastFolding

using Crunch: crunch, crunch!
using Statistics: mean, median, std

export ffa, ffa!, ffaprd, ffafreq
export widths, snr, snr!
export crunch, crunch!, dsvariance
export runmed, fastrunmed, normalise, deredden

include("transform.jl")
include("snr.jl")
include("downsample.jl")
include("running_median.jl")
include("timeseries.jl")

end
