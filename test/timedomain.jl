@testset "TimeDomainRadioData" begin
    rng = Xoshiro(1846)
    τ, N = 1.0e-3, 10_000
    P, A = 1.2345, 2.0
    x = randn(rng, N) .+ 3 .+ A .* (mod.((0:(N - 1)) .* τ, P) .< 0.05)
    ts = TimeSeries(
        x;
        tsamp = τ,
        tstart = 60000.0,
        dm = 10.0,
        fref = 1500.0,
        info = ObservationInfo(source = "PSR"),
    )
    same(y) =
        (sampletime(y), starttime(y), dm(y), reffreq(y), source(y)) ==
        (τ, 60000.0, 10.0, 1500.0, "PSR")

    n = normalise(ts)
    @test n isa TimeSeries && same(n) && parent(n) == normalise(x)
    d = deredden(ts; width = 2.0)
    @test d isa TimeSeries && same(d) && parent(d) == deredden(x, τ; width = 2.0)

    pg = periodogram(n; Pmin = 1.0, Pmax = 3.0)
    ref = periodogram(parent(n), τ; Pmin = 1.0, Pmax = 3.0)
    @test (pg.P, pg.S, pg.τ, pg.N) == (ref.P, ref.S, ref.τ, ref.N)

    y, pg = ffasearch(ts; Pmin = 1.0, Pmax = 3.0)
    y′, ref = ffasearch(x, τ; Pmin = 1.0, Pmax = 3.0)
    @test y isa TimeSeries && same(y) && parent(y) == y′
    @test pg.S == ref.S
    @test abs(pg.P[argmax(vec(maximum(pg.S; dims = 2)))] - P) < 0.01

    c = crunch(ts, 2.5)       # Crunch's method, re-exported
    @test c isa TimeSeries && sampletime(c) ≈ 2.5τ
end
