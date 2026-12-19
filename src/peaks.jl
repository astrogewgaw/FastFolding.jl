# Peak finding in a periodogram (Section 5 of Morello et al. 2020).
#
# The S/N of noise in an FFA periodogram depends on the trial period, mostly due to red
# noise
# left over after dereddening. So the detection threshold is fit as a polynomial in log f to
# a robust estimate of the noise level, in segments of frequency.

"""
    Peak

A peak in a periodogram: the period `P` (in seconds) and frequency `f` (in Hz), the boxcar
width `w` (in bins) and duty cycle `δ = w / p`, the number of bins `p` folded into, the S/N
`S`, and the indices `iw` and `iP` of the width and period in the periodogram.
"""
struct Peak
    P::Float64
    f::Float64
    w::Int
    δ::Float64
    p::Int
    S::Float64
    iw::Int
    iP::Int
end

"""
    segstats(f, S, T; segwidth = 5.0)

Split the frequencies `f` into segments `segwidth / T` wide (`T` is the length of the data),
and return the median frequency, median S/N, and robust standard deviation of the S/N (the
interquartile range over 1.349) of each one. All segments have the same number of trials;
any
left over at the end are dropped.
"""
function segstats(f::AbstractVector, S::AbstractVector, T::Real; segwidth::Real = 5.0)
    Δf = segwidth / T
    m = max(1, ceil(Int, abs(last(f) - first(f)) / Δf))
    n = length(f) ÷ m
    n == 0 && (m = 1; n = length(f))
    fc = Vector{Float64}(undef, m)
    Sₘ = Vector{Float64}(undef, m)
    σₛ = Vector{Float64}(undef, m)
    for j in 1:m
        ι = ((j - 1) * n + 1):(j * n)
        fc[j] = median(view(f, ι))
        s = view(S, ι)
        q₁, q₂, q₃ = quantile(s, (0.25, 0.5, 0.75))
        Sₘ[j] = q₂
        σₛ[j] = (q₃ - q₁) / 1.349
    end
    return fc, Sₘ, σₛ
end

"""
The least-squares polynomial of degree `d` through the points `(x, y)`, as coefficients.
"""
function polyfit(x::AbstractVector, y::AbstractVector, d::Integer)
    V = [xᵢ^k for xᵢ in x, k in 0:d]
    return V \ y
end

"""
    threshold(f, S, T; Smin = 6.0, segwidth = 5.0, nσ = 6.0, minseg = 10, deg = 2)

The detection threshold for the S/N `S` at the frequencies `f` of a periodogram of data `T`
seconds long: a polynomial of degree `deg` in `log f`, fit to `median + nσ × std` of the S/N
in each frequency segment (see `segstats`). With fewer than `minseg` segments, there is too
little to fit, and the threshold is just `Smin`.
"""
function threshold(
        f::AbstractVector,
        S::AbstractVector,
        T::Real;
        Smin::Real = 6.0,
        segwidth::Real = 5.0,
        nσ::Real = 6.0,
        minseg::Integer = 10,
        deg::Integer = 2,
    )
    fc, Sₘ, σₛ = segstats(f, S, T; segwidth)
    length(fc) < minseg && return fill(Float64(Smin), length(f))
    c = polyfit(log.(fc), Sₘ .+ nσ .* σₛ, deg)
    return [evalpoly(log(fᵢ), c) for fᵢ in f]
end

"""
    findpeaks(
        pg::Periodogram; Smin = 6.0, segwidth = 5.0, nσ = 6.0, minseg = 10, deg = 2,
        clrad = 0.1
    )

Find the peaks in a periodogram. For each width trial, the trials above both the `threshold`
and `Smin` are clustered in frequency (see `cluster1d`), with a clustering radius of `clrad
/
T`, where `T` is the length of the data, and the brightest trial of each cluster is a peak.
The same signal is usually found at several widths; see `clusterpeaks`.

Returns the peaks, brightest first.
"""
function findpeaks(
        pg::Periodogram;
        Smin::Real = 6.0,
        segwidth::Real = 5.0,
        nσ::Real = 6.0,
        minseg::Integer = 10,
        deg::Integer = 2,
        clrad::Real = 0.1,
    )
    f = frequencies(pg)
    T = tobs(pg)
    peaks = Peak[]
    for (iw, w) in enumerate(pg.ws)
        S = view(pg.S, :, iw)
        θ = threshold(f, S, T; Smin, segwidth, nσ, minseg, deg)
        ι = findall(i -> S[i] > θ[i] && S[i] > Smin, eachindex(S))
        for c in cluster1d(f[ι], clrad / T)
            iP = ι[c[argmax(view(S, ι[c]))]]
            p = pg.p[iP]
            push!(peaks, Peak(pg.P[iP], f[iP], w, w / p, p, S[iP], iw, iP))
        end
    end
    return sort!(peaks; by = peak -> peak.S, rev = true)
end

"""
    clusterpeaks(peaks, T; radius = 0.2)

Group peaks, found at any width, by frequency, with a friends-of-friends radius of
`radius / T`, where `T` is the length of the data. Returns the clusters, each sorted
brightest first, in decreasing order of their brightest peak.
"""
function clusterpeaks(peaks::AbstractVector{Peak}, T::Real; radius::Real = 0.2)
    clusters = [
        sort(peaks[c]; by = peak -> peak.S, rev = true) for
            c in cluster1d([peak.f for peak in peaks], radius / T)
    ]
    return sort!(clusters; by = c -> first(c).S, rev = true)
end
