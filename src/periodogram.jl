# The FFA periodogram (Section 4 of Morello et al. 2020).
#
# Folding a time series of N samples into periods of p bins covers trial periods from p to
# p + 1 samples, to first order. Searching p ∈ pmin:pmax therefore covers periods from pmin
# to
# pmax + 1 samples. To cover longer periods with a roughly constant duty-cycle resolution,
# the
# time series is downsampled by geometrically increasing factors f, each one (pmax + 1) /
# pmin
# times the last, starting from f₀ = Pmin / (τ pmin), so that each downsampled pass picks up
# exactly where the last one left off.

"""
    Periodogram

The S/N of an FFA search, as a function of the trial period and boxcar width.

- `ws`: the boxcar width trials, in bins.
- `P`: the trial periods, in seconds, in increasing order.
- `p`: the number of bins the time series was folded into, for each trial period.
- `S`: the S/N, a `length(P) × length(ws)` matrix.
- `τ`, `N`: the sampling time (in seconds) and the number of samples of the time series.
"""
struct Periodogram{T <: AbstractFloat}
    ws::Vector{Int}
    P::Vector{Float64}
    p::Vector{Int}
    S::Matrix{T}
    τ::Float64
    N::Int
end

"""The trial frequencies of a periodogram, in Hz."""
frequencies(pg::Periodogram) = inv.(pg.P)

"""The length of the time series of a periodogram, in seconds."""
tobs(pg::Periodogram) = pg.N * pg.τ

Base.length(pg::Periodogram) = length(pg.P)

function Base.show(io::IO, pg::Periodogram{T}) where {T}
    print(
        io,
        "Periodogram{$T}($(length(pg.P)) periods ∈ [$(first(pg.P)), $(last(pg.P))] s, ",
    )
    return print(io, "$(length(pg.ws)) widths)")
end

"""
    plan(N, τ, Pmin, Pmax, pmin, pmax)

The passes of an FFA search, as a vector of `(f, ps)`: the downsampling factor `f`, and for
each number of bins `p` to fold into, `(p, m, mₑ)`, where `m` is the number of rows of the
FFA
transform, and `mₑ ≤ m` the number of its leading rows (shifts) that are within the period
range.
"""
function plan(N, τ, Pmin, Pmax, pmin, pmax)
    f₀ = Pmin / (τ * pmin)
    r = (pmax + 1) / pmin
    passes = Tuple{Float64, Vector{NTuple{3, Int}}}[]
    for i in 0:(ceil(Int, log(Pmax / Pmin) / log(r)) - 1)
        f = f₀ * r^i
        f > N && break
        n = floor(Int, N / f)
        Pₛ = Pmax / (f * τ)  # The longest period, in downsampled samples.
        ps = NTuple{3, Int}[]
        for p in pmin:min(pmax, n, floor(Int, Pₛ))
            m = n ÷ p
            # The shift s gives a period of p² / (p - s / (m - 1)), so this only keeps
            # shifts with periods below both the next number of bins and the longest period.
            # A single period (when the data are shorter than two periods) only has the
            # period p, as in riptide v0.3.2 onwards.
            Pc = min(Pₛ, p + 1)
            mₑ = if m == 1
                p < Pc ? 1 : 0
            else
                clamp(ceil(Int, p * (m - 1) * (1 - p / Pc)), 0, m)
            end
            mₑ > 0 && push!(ps, (p, m, mₑ))
        end
        push!(passes, (f, ps))
    end
    return passes
end

"""
    search!(P, pₒ, S, buffers, x, τ, f, ps, ws, k₀)

Do one pass of the FFA search: downsample `x` by `f`, and for each `(p, m, mₑ)` in `ps`,
fold
into `p` bins and write the periods, bins and S/N of the first `mₑ` shifts to the outputs,
from index `k₀ + 1`.
"""
function search!(P, pₒ, S, buffers, x, τ, f, ps, ws, k₀)
    ybuf, Ybuf, Bbuf, C = buffers
    N = length(x)
    n = floor(Int, N / f)
    y = view(ybuf, 1:n)
    if f == 1
        copyto!(y, view(x, firstindex(x):(firstindex(x) + n - 1)))
    else
        crunch!(y, x, f)
    end
    σ²ₛ, c₁ₛ = dsmoments(N, f)
    τₛ = f * τ
    k = k₀
    for (p, m, mₑ) in ps
        X = reshape(view(ybuf, 1:(m * p)), p, m)
        Y = reshape(view(Ybuf, 1:(m * p)), p, m)
        B = reshape(view(Bbuf, 1:(m * p)), p, m)
        ffa!(Y, X, B)
        # Each profile bin sums m downsampled samples, a period apart, so independent.
        bx = Boxcars(ws, p; σ² = m * σ²ₛ, c₁ = m * c₁ₛ)
        for s in 0:(mₑ - 1)
            k += 1
            P[k] = τₛ * trialperiod(m, p, s)
            pₒ[k] = p
            snr!(view(S, k, :), view(Y, :, s + 1), bx, C)
        end
    end
    return nothing
end

"""
    periodogram(x, τ; Pmin = 1.0, Pmax = 30.0, pmin = 240, pmax = 260, ws = widths(pmin))

The FFA periodogram of the time series `x`, sampled every `τ` seconds, over the trial
periods `Pmin` to `Pmax` (in seconds). Each pass folds `x`, downsampled by a factor `f`,
into
`p ∈ pmin:pmax` bins, and the boxcar S/N is computed for each width in `ws`.

The noise in `x` is taken to be white, with zero mean and unit variance (see `normalise` and
`deredden`). In a profile folded from `m` periods of `x` downsampled by `f`, the noise in
each bin then has a variance of `m σ²`, and adjacent bins a covariance of `m c₁`, where
`(σ², c₁) = dsmoments(N, f)`.
"""
function periodogram(
        x::AbstractVector{<:Real},
        τ::Real;
        Pmin::Real = 1.0,
        Pmax::Real = 30.0,
        pmin::Integer = 240,
        pmax::Integer = 260,
        ws::AbstractVector{<:Integer} = widths(pmin),
    )
    N = length(x)
    τ > 0 || throw(ArgumentError("τ = $τ must be > 0."))
    2 ≤ pmin ≤ pmax || throw(
        ArgumentError("need 2 ≤ pmin ≤ pmax, got pmin = $pmin, pmax = $pmax.")
    )
    0 < Pmin < Pmax || throw(
        ArgumentError("need 0 < Pmin < Pmax, got Pmin = $Pmin, Pmax = $Pmax.")
    )
    Pmin ≥ pmin * τ || throw(
        ArgumentError("Pmin = $Pmin s is shorter than pmin τ = $(pmin * τ) s.")
    )
    Pmax ≤ N * τ ||
        throw(ArgumentError("Pmax = $Pmax s is longer than the data, $(N * τ) s."))
    checkwidths(ws, pmin)

    T = float(eltype(x))
    passes = plan(N, τ, Pmin, Pmax, pmin, pmax)
    nP = sum(sum(last, ps; init = 0) for (_, ps) in passes; init = 0)
    P = Vector{Float64}(undef, nP)
    pₒ = Vector{Int}(undef, nP)
    S = Matrix{T}(undef, nP, length(ws))

    # The passes are independent of each other, so each one is a task, which takes its
    # scratch
    # space from a shared pool and writes to its own slice of the outputs. The passes shrink
    # geometrically, so the first (and largest) few set the pace.
    n₀ = floor(Int, N / first(first(passes)))
    nC = Int(pmax) + Int(maximum(ws)) + 1
    pool = Channel{NTuple{4, Vector{T}}}(Threads.nthreads())
    for _ in 1:Threads.nthreads()
        put!(
            pool,
            (
                Vector{T}(undef, n₀),
                Vector{T}(undef, n₀),
                Vector{T}(undef, n₀),
                Vector{T}(undef, nC),
            ),
        )
    end
    k₀ = cumsum([0; [sum(last, ps; init = 0) for (_, ps) in passes]])
    @sync for (i, (f, ps)) in enumerate(passes)
        Threads.@spawn begin
            buffers = take!(pool)
            try
                search!(P, pₒ, S, buffers, x, τ, f, ps, ws, k₀[i])
            finally
                put!(pool, buffers)
            end
        end
    end
    return Periodogram{T}(collect(Int, ws), P, pₒ, S, Float64(τ), N)
end

"""
    ffasearch(
        x, τ; Pmin = 1.0, Pmax = 30.0, pmin = 240, pmax = 260, δmax = 0.2, wₛ = 1.5,
        deredden = true, width = 4.0, nmin = 101, normalised = false
    )

Search the time series `x`, sampled every `τ` seconds, for periodic signals with periods
from
`Pmin` to `Pmax` seconds. Unless `deredden` is false, `x` is first dereddened with a running
median over `width` seconds (see `deredden`), and unless `normalised` is true, it is then
normalised. The boxcar width trials go up to a duty cycle of `δmax`, in steps of `wₛ` (see
`widths`).

Returns the preprocessed time series and its `Periodogram`.
"""
function ffasearch(
        x::AbstractVector{<:Real},
        τ::Real;
        Pmin::Real = 1.0,
        Pmax::Real = 30.0,
        pmin::Integer = 240,
        pmax::Integer = 260,
        δmax::Real = 0.2,
        wₛ::Real = 1.5,
        deredden::Bool = true,
        width::Real = 4.0,
        nmin::Integer = 101,
        normalised::Bool = false,
    )
    x′ = deredden ? FastFolding.deredden(x, τ; width, nmin) : x
    x′ = normalised ? x′ : normalise(x′)
    return x′, periodogram(x′, τ; Pmin, Pmax, pmin, pmax, ws = widths(pmin; δmax, wₛ))
end
