# Harmonic flagging, as in riptide's pipeline.

"""
    limitdenominator(x, dmax)

The closest fraction to `x` with a denominator of at most `dmax`, from the continued
fraction
expansion of `x` (as Python's `Fraction.limit_denominator`).
"""
function limitdenominator(x::Real, dmax::Integer)
    dmax ≥ 1 || throw(ArgumentError("dmax = $dmax must be ≥ 1."))
    ξ = if x isa Union{Integer, Rational}
        Rational{BigInt}(x)
    else
        Rational{BigInt}(Float64(x))
    end
    denominator(ξ) ≤ dmax && return Rational{Int}(ξ)
    p₀, q₀, p₁, q₁ = big(0), big(1), big(1), big(0)
    n, d = numerator(ξ), denominator(ξ)
    while true
        a = fld(n, d)
        q₂ = q₀ + a * q₁
        q₂ > dmax && break
        p₀, q₀, p₁, q₁ = p₁, q₁, p₀ + a * p₁, q₂
        n, d = d, n - a * d
    end
    k = fld(dmax - q₀, q₁)
    b₁ = (p₀ + k * p₁) // (q₀ + k * q₁)
    b₂ = p₁ // q₁
    return Rational{Int}(abs(b₂ - ξ) ≤ abs(b₁ - ξ) ? b₂ : b₁)
end

"""
    harmonic(F::Peak, H::Peak, T; denom_max = 100, Δϕmax = 1.0, ΔSmax = 3.0)

Test whether `H` is a harmonic of the brighter peak `F`, in data `T` seconds long. Their
frequency ratio is approximated by the fraction `a / b` (in lowest terms, with `b ≤
denom_max`)
of the faster peak's frequency to the slower one's. Then `H` is a harmonic if:

- the faster peak drifts by at most `Δϕmax` pulse widths over `T` from exactly `a / b` times
  the slower one, i.e. `|(a / b) f_slow - f_fast| T / δ_fast ≤ Δϕmax`; and
- its S/N is within `ΔSmax` of the S/N expected of a harmonic `a / b` of `F`, `S_F / √(a
  b)`.

Unlike riptide, there is no test on the dispersion measure, since this works on a single
time series.

Returns whether `H` is a harmonic, and the ratio `f_H / f_F` as a fraction.
"""
function harmonic(
        F::Peak,
        H::Peak,
        T::Real;
        denom_max::Integer = 100,
        Δϕmax::Real = 1.0,
        ΔSmax::Real = 3.0,
    )
    slow, fast = F.f < H.f ? (F, H) : (H, F)
    ρ = limitdenominator(fast.f / slow.f, denom_max)
    a, b = numerator(ρ), denominator(ρ)
    Δϕ = abs(ρ * slow.f - fast.f) * T / fast.δ
    ΔS = abs(H.S - F.S / √(a * b))
    return Δϕ ≤ Δϕmax && ΔS ≤ ΔSmax, (fast === H ? ρ : inv(ρ))
end

"""
    flagharmonics(peaks, T; kwargs...)

Flag the harmonics among `peaks` (one per signal, e.g. the brightest peak of each of the
`clusterpeaks`), in data `T` seconds long. Going from the brightest peak down, each peak not
yet flagged is tested against all the fainter ones not yet flagged, with `harmonic(F, H, T;
kwargs...)`.

Returns, for each peak, `nothing` if it is not a harmonic, or else the index of its
fundamental and the ratio of their frequencies.
"""
function flagharmonics(peaks::AbstractVector{Peak}, T::Real; kwargs...)
    flags = Vector{Union{Nothing, Tuple{Int, Rational{Int}}}}(nothing, length(peaks))
    order = sortperm(peaks; by = peak -> peak.S, rev = true)
    for (k, i) in enumerate(order)
        isnothing(flags[i]) || continue
        for j in order[(k + 1):end]
            isnothing(flags[j]) || continue
            related, ρ = harmonic(peaks[i], peaks[j], T; kwargs...)
            related && (flags[j] = (i, ρ))
        end
    end
    return flags
end
