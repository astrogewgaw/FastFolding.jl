# Downsampling by a real factor f is done by Crunch.jl: each output sample is the sum of the f
# input samples it covers, with the two edge samples weighted by the fraction of them covered.
# Both functions are re-exported.

using Crunch: crunch, crunch!

"""
    dsvariance(N, f)

The mean variance of a sample of `crunch(x, f)`, for `N` independent samples `x` of unit
variance. When `f = k + ε` is an integer `k`, each output sample is the sum of `k` input
samples, so the variance is `k`. Otherwise, the phase `u` of the output sample edges relative
to the input samples drifts by `|ε|` per output sample, by `x = ⌊N / f⌋ |ε|` overall:

- If `x > 1`, `u` is uniform over `[0, 1)`, and averaging the edge weights gives `f - ⅓`.
- If `x ≤ 1`, `u` only covers `[0, x]`, and averaging gives `k - x + ⅔ x²`.
"""
function dsvariance(N::Integer, f::Real)
    k = round(Int, f)
    ε = abs(f - k)
    x = floor(Int, N / f) * ε
    x > 1 ? f - 1 / 3 : k - x + 2x^2 / 3
end
