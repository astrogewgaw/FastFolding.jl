# Methods on TimeDomainRadioData's `TimeSeries`, which carries its own sampling time,
# so `τ` need not be passed. Preprocessing returns a `TimeSeries` with the same
# metadata. (`crunch(::TimeSeries, f)` comes from Crunch.jl.)

"""
    normalise(ts::TimeSeries) -> TimeSeries

`ts` with zero mean and unit variance.
"""
normalise(ts::TimeSeries) = withdata(ts, normalise(parent(ts)))

"""
    deredden(ts::TimeSeries; width = 4.0, nmin = 101) -> TimeSeries

`ts` with its red noise removed, as `deredden(x, τ)`.
"""
function deredden(ts::TimeSeries; kw...)
    return withdata(ts, deredden(parent(ts), sampletime(ts); kw...))
end

"""
    periodogram(
        ts::TimeSeries; Pmin = 1.0, Pmax = 30.0, pmin = 240, pmax = 260,
        ws = widths(pmin)
    )

The FFA periodogram of `ts`, as `periodogram(x, τ)`.
"""
periodogram(ts::TimeSeries; kw...) = periodogram(parent(ts), sampletime(ts); kw...)

"""
    ffasearch(ts::TimeSeries; kw...) -> (TimeSeries, Periodogram)

Search `ts` for periodic signals, as `ffasearch(x, τ)`. Returns the
preprocessed time series, with the metadata of `ts`, and its periodogram.
"""
function ffasearch(ts::TimeSeries; kw...)
    x, pg = ffasearch(parent(ts), sampletime(ts); kw...)
    return withdata(ts, x), pg
end
