# Preprocessing of a time series before searching it.

using Statistics: mean, std

"""
    normalise(x)

`x` with zero mean and unit variance (the uncorrected, population variance).
"""
function normalise(x::AbstractVector)
    μ = mean(x)
    σ = std(x; mean = μ, corrected = false)
    σ > 0 || throw(ArgumentError("x is constant, so it cannot be normalised."))
    (x .- μ) ./ σ
end

"""
    deredden(x, τ; width = 4.0, nmin = 101)

Remove red noise from `x`, sampled every `τ` seconds, by subtracting its running median over
`width` seconds (see `fastrunmed`). The window should be several times longer than the longest
period searched, so that the pulses themselves are not subtracted.
"""
function deredden(x::AbstractVector, τ::Real; width::Real = 4.0, nmin::Integer = 101)
    τ > 0 || throw(ArgumentError("τ = $τ must be > 0."))
    w = round(Int, width / τ)
    x .- fastrunmed(x, w; nmin)
end
