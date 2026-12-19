module FastFolding

using TimeDomainRadioData: TimeSeries, sampletime, withdata

export Peak, Periodogram, cluster1d, clusterpeaks, crunch, crunch!, deredden, dsvariance, fastrunmed, ffa, ffa!, ffafreq, ffaprd, ffasearch, findpeaks, flagharmonics, frequencies, harmonic, normalise, periodogram, runmed, snr, snr!, tobs, widths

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
