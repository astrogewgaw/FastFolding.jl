# Downsampling by a real factor f is done by Crunch.jl: each output sample is the sum of the
# f input samples it covers, with the two edge samples weighted by the fraction of them
# covered. Both functions are re-exported.
#
# Downsampling white noise by a non-integer factor leaves it with a lower variance than f,
# and correlates adjacent output samples, which share an input sample. Both affect the S/N
# (see riptide's documentation, "S/N normalisation for non-integer downsampling").

"""
    dsmoments(N, f) -> (σ², c₁)

The mean variance `σ²` of a sample of `crunch(x, f)`, and the mean covariance `c₁` of
adjacent samples, for `N` independent samples `x` of unit variance, as in riptide (v0.3.0
onwards).

Let `a / q` be the closest fraction to `f` with `q ≤ 1000`. The edges of the output samples
then fall on a lattice of `q` phases relative to the input samples, drifting off it by
`D = n q |f - a / q|` over all `n = ⌊N / f⌋` output samples. Then:

- If `f` is close to an integer (`q = 1`, `D < 1`): `σ² = f - D + ⅔ D²` and
  `c₁ = D / 2 - D² / 3`. In particular, `σ² = f` and `c₁ = 0` for an integer `f`.
- If `f` is close to a fraction (`D < 0.2`): `σ² = f - ⅓ + 1 / 3q²` and
  `c₁ = ⅙ - 1 / 6q²`.
- Otherwise, the edge phases are uniform over `[0, 1)`: `σ² = f - ⅓` and `c₁ = ⅙`.
"""
function dsmoments(N::Integer, f::Real)
    N ≥ 1 || throw(ArgumentError("N = $N must be ≥ 1."))
    1 ≤ f ≤ N || throw(ArgumentError("f = $f ∉ [1, $N]."))
    n = floor(Int, N / f)
    ρ = limitdenominator(f, 1000)
    q = denominator(ρ)
    D = n * q * abs(f - Float64(ρ))
    if q == 1 && D < 1
        return f - D + 2D^2 / 3, D / 2 - D^2 / 3
    elseif D < 0.2
        return f - 1 / 3 + 1 / (3q^2), 1 / 6 - 1 / (6q^2)
    else
        return f - 1 / 3, 1 / 6
    end
end
