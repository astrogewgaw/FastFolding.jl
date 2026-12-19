# Running medians, used to remove red noise (Section 4.1 of Morello et al. 2020).

"""
    runmed(x, w)

The running median of `x` over an odd window of `w < N` samples, centred on each sample. The
ends of `x` are padded with copies of its first and last samples.

The window is kept sorted: each step replaces the sample leaving the window with the one
entering it, and moves it into place. That is O(w) per sample in the worst case, but much
less on average.
"""
function runmed(x::AbstractVector, w::Integer)
    N = length(x)
    isodd(w) || throw(ArgumentError("w = $w must be odd."))
    1 ≤ w < N || throw(ArgumentError("w = $w ∉ [1, $(N - 1)]."))
    T = float(eltype(x))
    y = Vector{T}(undef, N)
    ν = w ÷ 2
    o = firstindex(x)
    ξ(j) = T(x[o + clamp(j, 1, N) - 1])  # The edge-padded input, with 1-based j.
    W = sort!([ξ(j) for j in (1 - ν):(1 + ν)])
    y[1] = W[ν + 1]
    @inbounds for i in 2:N
        old, new = ξ(i - 1 - ν), ξ(i + ν)
        if old != new
            k = searchsortedfirst(W, old)
            W[k] = new
            while k > 1 && W[k - 1] > W[k]
                W[k - 1], W[k] = W[k], W[k - 1]
                k -= 1
            end
            while k < w && W[k + 1] < W[k]
                W[k + 1], W[k] = W[k], W[k + 1]
                k += 1
            end
        end
        y[i] = W[ν + 1]
    end
    return y
end

"""
    scrunch(x, f)

Average blocks of `f` consecutive samples of `x`, dropping the last `N mod f` samples.
"""
function scrunch(x::AbstractVector, f::Integer)
    f ≥ 1 || throw(ArgumentError("f = $f must be ≥ 1."))
    n = length(x) ÷ f
    X = reshape(view(x, firstindex(x):(firstindex(x) + n * f - 1)), f, n)
    return vec(sum(X; dims = 1)) ./ f
end

"""
    fastrunmed(x, w; nmin = 101)

An approximate running median of `x` over a window of `w` samples. When the window is longer
than `nmin` samples, `x` is first averaged in blocks of `f = ⌊w / nmin⌋` samples, the exact
running median of `nmin` blocks (forced to be odd) is taken, and the result is linearly
interpolated back to every sample of `x`. Otherwise, this is the exact `runmed` over `w`
samples (forced to be odd).
"""
function fastrunmed(x::AbstractVector, w::Integer; nmin::Integer = 101)
    N = length(x)
    nmin ≥ 1 || throw(ArgumentError("nmin = $nmin must be ≥ 1."))
    odd(n) = 2(n ÷ 2) + 1
    f = max(1, w ÷ nmin)
    f == 1 && return runmed(x, odd(w))
    m = scrunch(x, f)
    n = length(m)
    μ = runmed(m, odd(nmin))
    # Block k (1-based) is centred on the 0-based sample (k - 1) f + (f - 1) / 2. The ends
    # are
    # held constant beyond the first and last block centres.
    y = similar(μ, N)
    for i in 1:N
        t = ((i - 1) - (f - 1) / 2) / f + 1  # The fractional block index of sample i.
        if t ≤ 1
            y[i] = μ[1]
        elseif t ≥ n
            y[i] = μ[n]
        else
            k = floor(Int, t)
            α = t - k
            y[i] = (1 - α) * μ[k] + α * μ[k + 1]
        end
    end
    return y
end
