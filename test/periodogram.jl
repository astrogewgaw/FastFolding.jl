"""
A boxcar pulse train of amplitude A, period P₀ and duty cycle δ, in unit Gaussian noise.
"""
function pulsar(rng, N, τ; P₀ = 1.234, δ = 0.02, A = 0.2)
    ϕ = mod.((0:(N - 1)) .* τ ./ P₀, 1)
    on = ϕ .< δ
    return randn(rng, N) .+ A .* on, A * √(count(on) * (1 - δ))
end

@testset "Periodogram" begin
    rng = Xoshiro(2020)
    τ, N = 1.0e-3, 2^18

    @testset "Structure" begin
        x = randn(rng, N)
        pg = periodogram(x, τ; Pmin = 1.0, Pmax = 3.0)
        @test issorted(pg.P)
        @test pg.P[1] ≈ 1.0
        @test pg.P[end] ≤ 3.0
        @test size(pg.S) == (length(pg.P), length(pg.ws))
        @test length(pg) == length(pg.P) == length(pg.p)
        @test pg.ws == widths(240)
        @test all(240 .≤ pg.p .≤ 260)
        @test frequencies(pg) ≈ inv.(pg.P)
        @test tobs(pg) ≈ N * τ
        @test eltype(pg.S) == Float64
        @test eltype(periodogram(Float32.(x), τ; Pmin = 1.0, Pmax = 1.5).S) == Float32
        @test occursin("Periodogram", sprint(show, pg))
        # The period step is always well below one bin's drift over the data.
        @test maximum(diff(pg.P) ./ pg.P[2:end]) < 2 * 260 / (N * τ / 1.0) / 240
    end

    @testset "No downsampling" begin
        x = randn(rng, 20_000)
        pg = periodogram(x, τ; Pmin = 0.1, Pmax = 0.3, pmin = 100, pmax = 120)
        @test pg.P[1] ≈ 0.1
        @test pg.p[1] == 100
        # The first trial is a plain fold of the undownsampled data into 100 bins.
        m = 20_000 ÷ 100
        y = vec(sum(reshape(x[1:100m], 100, m); dims = 2))
        @test pg.S[1, :] ≈ snr(y, pg.ws; σ² = m)
    end

    @testset "Single-period folds" begin
        # Periods longer than half the data fit only once, as a plain chunk of the
        # downsampled data, with a trial period of exactly p downsampled samples.
        x = randn(rng, 20_000)
        pg = periodogram(x, τ; Pmin = 0.1, Pmax = 15.0, pmin = 100, pmax = 120)
        @test issorted(pg.P)
        @test pg.P[end] ≤ 15.0
        ks = findall(pg.P .> tobs(pg) / 2)
        @test !isempty(ks)
        for k in ks
            p = pg.p[k]
            f = pg.P[k] / (τ * p)
            @test floor(Int, 20_000 / f) < 2p
            σ², c₁ = dsmoments(20_000, f)
            @test pg.S[k, :] ≈ snr(crunch(x, f)[1:p], pg.ws; σ², c₁)
        end
    end

    @testset "Against a direct computation" begin
        x = randn(rng, N)
        pg = periodogram(x, τ; Pmin = 1.0, Pmax = 2.0)
        for k in (1, 1000, length(pg) ÷ 2, length(pg))
            # Recover the pass and the shift from the period, and redo it by hand.
            p = pg.p[k]
            found = false
            for fᵢ in (1.0 / (τ * 240)) .* (261 / 240) .^ (0:20)
                y = crunch(x, fᵢ)
                m = length(y) ÷ p
                m < 2 && continue
                Y = ffa(y, p)
                σ², c₁ = dsmoments(N, fᵢ)
                for s in 0:(m - 1)
                    if fᵢ * τ * p^2 / (p - s / (m - 1)) ≈ pg.P[k]
                        @test pg.S[k, :] ≈
                            snr(Y[:, s + 1], pg.ws; σ² = m * σ², c₁ = m * c₁)
                        found = true
                        break
                    end
                end
                found && break
            end
            @test found
        end
    end

    @testset "Noise calibration" begin
        # For one-bin boxcars, the S/N of a noise profile is the largest of p unit normals.
        _, pg = ffasearch(randn(rng, N), τ; Pmin = 1.0, Pmax = 3.0)
        expected = median([maximum(randn(rng, 240)) for _ in 1:20_000])
        @test median(pg.S[:, 1]) ≈ expected atol = 0.1
    end

    @testset "A pulsar" begin
        x, S₀ = pulsar(rng, 2^19, τ)
        _, pg = ffasearch(x, τ; Pmin = 1.0, Pmax = 4.0)
        k, j = Tuple(argmax(pg.S))
        @test pg.P[k] ≈ 1.234 rtol = 1.0e-4
        @test 0.8S₀ < pg.S[k, j] < 1.1S₀
        @test pg.ws[j] / pg.p[k] ≈ 0.02 atol = 0.015
    end

    @testset "Errors" begin
        x = randn(rng, 10_000)
        @test_throws ArgumentError periodogram(x, 0; Pmin = 1.0, Pmax = 2.0)
        @test_throws ArgumentError periodogram(x, τ; Pmin = 2.0, Pmax = 1.0)
        # Pmin < pmin τ.
        @test_throws ArgumentError periodogram(x, τ; Pmin = 0.1, Pmax = 1.0)
        # Pmax > N τ.
        @test_throws ArgumentError periodogram(x, τ; Pmin = 1.0, Pmax = 20.0)
        @test_throws ArgumentError periodogram(
            x, τ; Pmin = 1.0, Pmax = 2.0, pmin = 300, pmax = 200
        )
        @test_throws ArgumentError periodogram(x, τ; Pmin = 1.0, Pmax = 2.0, ws = [240])
    end
end
