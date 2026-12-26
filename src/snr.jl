# The boxcar matched filter of Section 3 of Morello et al. (2020).
#
# A boxcar of width w in a profile of p bins is matched by a template of height h on the w
# on-pulse bins and -b on the other p - w bins. Zero mean (h w = b (p - w)) and unit norm
# (w h² + (p - w) b² = 1) fix h = √((p - w) / (p w)) and b = w h / (p - w). The template's
# dot product with a profile whose w-bin window sums to Δ, out of a total Σ, is
# (h + b) Δ - b Σ, so maximising over the window positions only needs the largest window
# sum.
#
# If the noise in each bin has a variance σ², and adjacent bins (circularly) a covariance
# c₁, the noise in the dot product has a variance σ² + 2 c₁ A₁(w), where
# A₁(w) = Σᵢ tᵢ tᵢ₊₁ = 1 - p / (w (p - w)) is the lag-1 circular autocorrelation of the
# template t (see riptide's documentation, "S/N normalisation for non-integer
# downsampling").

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
    Boxcars(ws, p; σ² = 1, c₁ = 0)

The boxcar matched filters for the widths `ws`, for profiles of `p` bins, given the noise
variance `σ²` of each bin and the noise covariance `c₁` of adjacent bins (circularly). For
each width `w`, this holds the template height `h` plus baseline `b`, the baseline, and the
standard deviation `σ_w = √(σ² + 2 c₁ A₁(w))` of the template's response to the noise,
where `A₁(w) = 1 - p / (w (p - w))`.
"""
struct Boxcars
    ws::Vector{Int}
    p::Int
    hb::Vector{Float64}
    b::Vector{Float64}
    σ::Vector{Float64}
end

function Boxcars(ws::AbstractVector{<:Integer}, p::Integer; σ²::Real = 1, c₁::Real = 0)
    checkwidths(ws, p)
    σ² > 0 || throw(ArgumentError("σ² = $σ² must be > 0."))
    c₁ ≥ 0 || throw(ArgumentError("c₁ = $c₁ must be ≥ 0."))
    h = [√((p - w) / (p * w)) for w in ws]
    b = [w * hᵢ / (p - w) for (w, hᵢ) in zip(ws, h)]
    A₁ = [1 - p / (w * (p - w)) for w in ws]
    σ = [√(σ² + 2c₁ * a) for a in A₁]
    return Boxcars(collect(Int, ws), Int(p), h .+ b, b, σ)
end

"""
    snr!(S, y, bx::Boxcars, C)

Write the S/N of the profile `y` for each of the boxcar filters `bx` into `S`. `C` is a
scratch vector for the circular prefix sum, of length at least `p + maximum(bx.ws) + 1`.
Nothing is allocated.
"""
function snr!(S::AbstractVector, y::AbstractVector, bx::Boxcars, C::AbstractVector)
    p = length(y)
    p == bx.p || throw(DimensionMismatch("y has $p bins, but the filters are for $(bx.p)."))
    wmax = maximum(bx.ws)
    o = firstindex(y) - 1
    # C[i + 1] = y[1] + … + y[i], with y continued periodically, so that C[i + w] - C[i] is
    # the sum of the w bins starting at bin i. Past the end of y, C just repeats itself plus
    # Σ.
    @inbounds begin
        C[1] = 0
        for i in 1:p
            C[i + 1] = C[i] + y[o + i]
        end
        Σ = C[p + 1]
        for i in (p + 1):(p + wmax)
            C[i + 1] = C[i - p + 1] + Σ
        end
        for (j, k) in zip(eachindex(S), eachindex(bx.ws))
            w = bx.ws[k]
            Δ = typemin(eltype(C))
            @simd for i in 1:p
                Δ = max(Δ, C[i + w] - C[i])
            end
            S[j] = (bx.hb[k] * Δ - bx.b[k] * Σ) / bx.σ[k]
        end
    end
    return S
end

"""
    snr(y::AbstractVector, ws; σ² = 1, c₁ = 0)

The boxcar S/N of the profile `y` for each width in `ws`, given the noise variance `σ²` of
each bin and the noise covariance `c₁` of adjacent bins (see `Boxcars`). This is the S/N of
the best-matching boxcar, maximised over its phase.
"""
function snr(y::AbstractVector, ws; σ²::Real = 1, c₁::Real = 0)
    bx = Boxcars(ws, length(y); σ², c₁)
    return snr!(zeros(length(ws)), y, bx, zeros(length(y) + maximum(ws) + 1))
end

"""
    snr(Y::AbstractMatrix, ws; σ² = 1, c₁ = 0)

The boxcar S/N of each profile (column) of the `p × n` matrix `Y`, as an `n × length(ws)`
matrix.
"""
function snr(Y::AbstractMatrix, ws; σ²::Real = 1, c₁::Real = 0)
    p, n = size(Y)
    bx = Boxcars(ws, p; σ², c₁)
    S = zeros(n, length(ws))
    C = zeros(p + maximum(ws) + 1)
    for k in 1:n
        snr!(view(S, k, :), view(Y, :, k), bx, C)
    end
    return S
end
