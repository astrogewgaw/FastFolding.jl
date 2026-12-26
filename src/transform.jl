# The Fast Folding Algorithm (FFA) transform, as in Section 2 of Morello et al. (2020).
#
# The input is m periods (rows, in the paper) of p bins each. Julia is column-major, so it
# is
# stored as a p × m matrix X, with each period a contiguous column. Column s + 1 of the
# output
# is the input folded with a total shift of s bins across the m periods, s ∈ 0:m-1; that is,
# a
# trial period of p + s / (m - 1) bins, to first order.

"""
    rollback_add!(y, a, b, r)

`y[i] = a[i] + b[i + r]`, where the index into `b` wraps around: `b` is rolled back by `r`
bins.
"""
@inline function rollback_add!(y, a, b, r)
    p = length(y)
    r = mod(r, p)
    @inbounds @simd for i in 1:(p - r)
        y[i] = a[i] + b[i + r]
    end
    @inbounds @simd for i in (p - r + 1):p
        y[i] = a[i] + b[i + r - p]
    end
    return y
end

"""
    merge!(Y, H, T)

Merge the transforms of the head `H` (`mₕ` periods) and the tail `T` (`mₜ` periods) into the
transform `Y` of all `m = mₕ + mₜ` periods. For a total shift s, the head contributes its
shift `h = ⌊kₕ s + ½⌋` and the tail its shift `t = ⌊kₜ s + ½⌋`, where `kₕ = (mₕ - 1)/(m -
1)`
and `kₜ = (mₜ - 1)/(m - 1)` rescale the shift to each half. The tail starts `h + β` bins
later,
where `β = s - h - t` is the shift between the end of the head and the start of the tail.
"""
function merge!(Y, H, T)
    m = size(Y, 2)
    mₕ = size(H, 2)
    mₜ = size(T, 2)
    kₕ = (mₕ - 1) / (m - 1)
    kₜ = (mₜ - 1) / (m - 1)
    for s in 0:(m - 1)
        h = floor(Int, kₕ * s + 0.5)
        t = floor(Int, kₜ * s + 0.5)
        β = s - h - t
        rollback_add!(
            view(Y, :, s + 1), view(H, :, h + 1), view(T, :, t + 1), h + β
        )
    end
    return Y
end

"""
    ffa!(Y, X, B)

Compute the FFA transform of the `p × m` matrix `X` into `Y`, using `B` (also `p × m`) as
scratch space. None of the three may alias. `X` is not modified. Nothing is allocated.
"""
function ffa!(Y::AbstractMatrix, X::AbstractMatrix, B::AbstractMatrix)
    size(Y) == size(X) == size(B) ||
        throw(DimensionMismatch("Y, X and B must all be p × m."))
    m = size(X, 2)
    if m == 1
        copyto!(Y, X)
    elseif m == 2
        rollback_add!(view(Y, :, 1), view(X, :, 1), view(X, :, 2), 0)
        rollback_add!(view(Y, :, 2), view(X, :, 1), view(X, :, 2), 1)
    else
        # Transform each half into B, with the matching half of Y as its scratch space, and
        # then
        # merge the two halves from B into Y.
        mₕ = m ÷ 2
        ℍ, 𝕋 = 1:mₕ, (mₕ + 1):m
        ffa!(view(B, :, ℍ), view(X, :, ℍ), view(Y, :, ℍ))
        ffa!(view(B, :, 𝕋), view(X, :, 𝕋), view(Y, :, 𝕋))
        merge!(Y, view(B, :, ℍ), view(B, :, 𝕋))
    end
    return Y
end

"""
    ffa!(Y, X)

As `ffa!(Y, X, B)`, but allocating the scratch space.
"""
ffa!(Y::AbstractMatrix, X::AbstractMatrix) = ffa!(Y, X, similar(Y))

"""
    ffa(X::AbstractMatrix)

The FFA transform of the `p × m` matrix `X`, with each column a period of `p` bins.
"""
ffa(X::AbstractMatrix) = ffa!(similar(X, float(eltype(X))), X)

"""
    ffa(x::AbstractVector, p::Integer)

The FFA transform of the first `m p` samples of `x`, folded into `m = ⌊N / p⌋` periods of
`p` bins.
"""
function ffa(x::AbstractVector, p::Integer)
    N = length(x)
    1 ≤ p ≤ N || throw(ArgumentError("p = $p ∉ [1, $N]."))
    m = N ÷ p
    return ffa(reshape(view(x, firstindex(x):(firstindex(x) + m * p - 1)), p, m))
end

"""
    trialperiod(m, p, s)

The trial period, in samples, of row `s ∈ 0:m-1` of an FFA transform of `m` periods of `p`
bins: `p² / (p - s / (m - 1))`, or just `p` for a single period (`m = 1`).
"""
trialperiod(m, p, s) = m == 1 ? float(p) : p^2 / (p - s / (m - 1))

"""
    ffaprd(m, p, τ = 1)

The trial periods of an FFA transform of `m` periods of `p` bins each, with a sampling time
`τ`: `P(s) = τ p² / (p - s / (m - 1))`, for `s ∈ 0:m-1`. A single period (`m = 1`) has the
one trial period `τ p`.
"""
function ffaprd(m::Integer, p::Integer, τ::Real = 1)
    m ≥ 1 || throw(ArgumentError("need m ≥ 1 periods, got $m."))
    p ≥ 2 || throw(ArgumentError("need p ≥ 2 bins, got $p."))
    τ > 0 || throw(ArgumentError("τ = $τ must be > 0."))
    return [τ * trialperiod(m, p, s) for s in 0:(m - 1)]
end

"""
    ffafreq(m, p, τ = 1)

The trial frequencies of an FFA transform, `1 ./ ffaprd(m, p, τ)`.
"""
ffafreq(m::Integer, p::Integer, τ::Real = 1) = inv.(ffaprd(m, p, τ))
