# Rational approximations, used for the downsampled noise moments and harmonic flagging.

"""
    limitdenominator(x, dmax)

The closest fraction to `x` with a denominator of at most `dmax`, from the continued
fraction expansion of `x` (as Python's `Fraction.limit_denominator`).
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
