using FastFolding: limitdenominator, polyfit, segstats

peak(f, S; δ = 0.02) = Peak(1 / f, f, 5, δ, 250, S, 1, 1)

@testset "Peaks" begin
    rng = Xoshiro(1093)
    τ = 1.0e-3

    @testset "Clustering" begin
        @test cluster1d([1.0, 1.1, 5.0, 1.2, 5.05, 9.0], 0.15) == [[1, 2, 4], [3, 5], [6]]
        @test cluster1d([1.0, 2.0, 3.0], 0.5) == [[1], [2], [3]]
        @test cluster1d([1.0, 2.0, 3.0], 1.0) == [[1, 2, 3]]
        @test cluster1d([3.0, 1.0, 2.0], 0) == [[2], [3], [1]]
        @test cluster1d([1.0, 1.1, 5.0], 0.2; sorted = true) == [[1, 2], [3]]
        @test cluster1d(Float64[], 1.0) == Vector{Int}[]
        @test_throws ArgumentError cluster1d([1.0], -1)
        x = rand(rng, 1000)
        @test sort(reduce(vcat, cluster1d(x, 0.01))) == 1:1000
    end

    @testset "Segments and fits" begin
        f = collect(range(1.0, 0.25; length = 10_000))
        S = randn(rng, 10_000)
        fc, Sₘ, σₛ = segstats(f, S, 100.0; segwidth = 5.0)
        @test length(fc) == 15
        @test issorted(fc; rev = true)
        @test all(abs.(Sₘ) .< 0.2)
        @test all(abs.(σₛ .- 1) .< 0.15)
        x = range(-1, 1; length = 50)
        @test polyfit(x, 3 .- 2x .+ 0.5x .^ 2, 2) ≈ [3, -2, 0.5]
    end

    @testset "Fractions" begin
        @test limitdenominator(0.5, 100) == 1 // 2
        @test limitdenominator(π, 10) == 22 // 7
        @test limitdenominator(π, 100) == 311 // 99
        @test limitdenominator(π, 1000) == 355 // 113
        @test limitdenominator(1.3333333, 100) == 4 // 3
        @test limitdenominator(3.0, 1) == 3 // 1
        @test_throws ArgumentError limitdenominator(0.5, 0)
    end

    @testset "Harmonic tests" begin
        T = 500.0
        F = peak(1 / 1.234, 20.0)
        H = peak(F.f / 2, 20 / √2)
        related, ρ = harmonic(F, H, T)
        @test related
        @test ρ == 1 // 2
        @test harmonic(F, peak(3F.f / 2, 20 / √6), T) == (true, 3 // 2)
        # Too bright to be a harmonic.
        @test !first(harmonic(F, peak(F.f / 2, 19.0), T))
        # Drifts by too many pulse widths over T.
        @test !first(harmonic(F, peak(F.f / 2 + 0.01, 20 / √2), T))
        flags = flagharmonics([H, F, peak(0.3, 7.0)], T)
        @test flags == [(2, 1 // 2), nothing, nothing]
    end

    @testset "A pulsar" begin
        N, P₀ = 2^19, 1.234
        ϕ = mod.((0:(N - 1)) .* τ ./ P₀, 1)
        x = randn(rng, N) .+ 0.2 .* (ϕ .< 0.02)
        _, pg = ffasearch(x, τ; Pmin = 1.0, Pmax = 4.0)
        peaks = findpeaks(pg)
        @test !isempty(peaks)
        @test issorted(peaks; by = p -> p.S, rev = true)
        @test first(peaks).P ≈ P₀ rtol = 1.0e-4
        @test all(p.S > 6 for p in peaks)
        @test all(p.δ ≈ p.w / p.p for p in peaks)
        @test all(pg.S[p.iP, p.iw] == p.S for p in peaks)

        T = tobs(pg)
        clusters = clusterpeaks(peaks, T)
        @test sum(length, clusters) == length(peaks)
        @test issorted(clusters; by = c -> first(c).S, rev = true)
        tops = first.(clusters)
        @test first(tops).P ≈ P₀ rtol = 1.0e-4
        flags = flagharmonics(tops, T)
        @test isnothing(first(flags))
        harmonics = Dict(
            tops[i].P => ρ for (i, flag) in enumerate(flags) if !isnothing(flag) for
                (_, ρ) in (flag,)
        )
        for (n, ρ) in ((2, 1 // 2), (3, 1 // 3))
            k = findfirst(P -> isapprox(P, n * P₀; rtol = 1.0e-3), collect(keys(harmonics)))
            @test !isnothing(k)
            isnothing(k) || @test harmonics[collect(keys(harmonics))[k]] == ρ
        end
    end

    @testset "Noise" begin
        _, pg = ffasearch(randn(rng, 2^19), τ; Pmin = 1.0, Pmax = 4.0)
        @test isempty(findpeaks(pg))
    end
end
