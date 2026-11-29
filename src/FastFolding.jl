module FastFolding

using Crunch: crunch, crunch!

export ffa, ffa!, ffaprd, ffafreq
export widths, snr, snr!
export crunch, crunch!, dsvariance

include("transform.jl")
include("snr.jl")
include("downsample.jl")

end
