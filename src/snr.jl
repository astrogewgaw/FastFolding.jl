# The boxcar matched filter of Section 3 of Morello et al. (2020).
#
# A boxcar of width w in a profile of p bins is matched by a template of height h on the w
# on-pulse bins and -b on the other p - w bins. Zero mean (h w = b (p - w)) and unit norm
# (w h² + (p - w) b² = 1) fix h = √((p - w) / (p w)) and b = w h / (p - w). The template's
# dot
# product with a profile whose w-bin window sums to Δ, out of a total Σ, is (h + b) Δ - b Σ,
# so maximising over the window positions only needs the largest window sum.

"""
    widths(p; δmax = 0.2, wₛ = 1.5)

The boxcar width trials for profiles of `p` bins: `1, 2, 3, 4, 6, 9, 13, …`, each `wₛ` times
the last (but at least one more), up to the duty cycle `δmax`, i.e. `w ≤ max(1, ⌊δmax p⌋)`.
"""
function widths(p::Integer; δmax::Real = 0.2, wₛ::Real = 1.5)
    0 < δmax < 1 || throw(ArgumentError("δmax = $δmax ∉ (0, 1)."))
    wₛ > 1 || throw(ArgumentError("wₛ = $wₛ must be > 1."))
    wmax = max(1, floor(Int, δmax * p))
    ws = Int[]
    w = 1
    while w ≤ wmax
        push!(ws, w)
        w = max(w + 1, floor(Int, wₛ * w))
    end
    return ws
end

function checkwidths(ws, p)
    isempty(ws) && throw(ArgumentError("no width trials given."))
    return all(w -> 1 ≤ w < p, ws) ||
        throw(ArgumentError("all widths must be in [1, $(p - 1)]."))
end

"""
    snr!(S, y, ws, σ, C)

Write the boxcar S/N of the profile `y` (of `p` bins) for each width in `ws` into `S`, given
the noise standard deviation `σ` of each bin. `C` is a scratch vector for the circular
prefix
sum, of length at least `p + maximum(ws) + 1`. Nothing is allocated.
"""
function snr!(S::AbstractVector, y::AbstractVector, ws, σ::Real, C::AbstractVector)
    p = length(y)
    wmax = maximum(ws)
    o = firstindex(y) - 1
    # C[i + 1] = y[1] + … + y[i], with y continued periodically, so that C[i + w] - C[i] is
    # the
    # sum of the w bins starting at bin i. Past the end of y, C just repeats itself plus Σ.
    @inbounds begin
        C[1] = 0
        for i in 1:p
            C[i + 1] = C[i] + y[o + i]
        end
        Σ = C[p + 1]
        for i in (p + 1):(p + wmax)
            C[i + 1] = C[i - p + 1] + Σ
        end
        for (j, w) in zip(eachindex(S), ws)
            h = √((p - w) / (p * w))
            b = w * h / (p - w)
            Δ = typemin(eltype(C))
            @simd for i in 1:p
                Δ = max(Δ, C[i + w] - C[i])
            end
            S[j] = ((h + b) * Δ - b * Σ) / σ
        end
    end
    return S
end

"""
    snr(y::AbstractVector, ws, σ = 1)

The boxcar S/N of the profile `y` for each width in `ws`, given the noise standard deviation
`σ` of each bin. This is the S/N of the best-matching boxcar, maximised over its phase.
"""
function snr(y::AbstractVector, ws, σ::Real = 1)
    checkwidths(ws, length(y))
    σ > 0 || throw(ArgumentError("σ = $σ must be > 0."))
    return snr!(zeros(length(ws)), y, ws, σ, zeros(length(y) + maximum(ws) + 1))
end

"""
    snr(Y::AbstractMatrix, ws, σ = 1)

The boxcar S/N of each profile (column) of the `p × n` matrix `Y`, as an `n × length(ws)`
matrix.
"""
function snr(Y::AbstractMatrix, ws, σ::Real = 1)
    p, n = size(Y)
    checkwidths(ws, p)
    σ > 0 || throw(ArgumentError("σ = $σ must be > 0."))
    S = zeros(n, length(ws))
    C = zeros(p + maximum(ws) + 1)
    for k in 1:n
        snr!(view(S, k, :), view(Y, :, k), ws, σ, C)
    end
    return S
end
