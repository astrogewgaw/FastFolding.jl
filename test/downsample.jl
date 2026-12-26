"""
The exact mean noise variance and lag-1 covariance of `crunch(x, f)` for unit white noise,
from the edge weights of every output sample (riptide's `downsampled_noise_moments_exact`).
"""
function exactmoments(N, f)
    n = floor(Int, N / f)
    ϕ, σ², c₁ = 0.0, 0.0, 0.0
    for _ in 1:n
        ϕ′ = ϕ + f
        wₗ = ϕ == floor(ϕ) ? 0.0 : 1 - (ϕ - floor(ϕ))
        wₕ = ϕ′ - floor(ϕ′)
        m = floor(ϕ′) - ceil(ϕ)
        σ² += wₗ^2 + m + wₕ^2
        c₁ += wₕ * (1 - wₕ)
        ϕ = ϕ′
    end
    return σ² / n, c₁ / n
end

"""The variance and lag-1 covariance of the samples of `y`."""
function moments(y)
    μ = mean(y)
    return var(y; mean = μ), mean((y[1:(end - 1)] .- μ) .* (y[2:end] .- μ))
end

@testset "Downsampling" begin
    rng = Xoshiro(4654)

    @testset "Noise moments" begin
        # Integers.
        @test dsmoments(1000, 1) == (1, 0)
        @test dsmoments(1000, 4) == (4, 0)
        # Close to an integer.
        D = floor(Int, 1000 / 3.0001) * 0.0001
        @test all(dsmoments(1000, 3.0001) .≈ (3.0001 - D + 2D^2 / 3, D / 2 - D^2 / 3))
        # Fractions.
        @test all(dsmoments(10^6, 1.5) .≈ (1.25, 1 / 8))
        @test all(dsmoments(10^6, 7 / 5) .≈ (7 / 5 - 1 / 3 + 1 / 75, 1 / 6 - 1 / 150))
        # Neither.
        f = 1 + √2
        @test all(dsmoments(10^6, f) .≈ (f - 1 / 3, 1 / 6))
        @test_throws ArgumentError dsmoments(10, 0.5)
        @test_throws ArgumentError dsmoments(10, 11)
    end

    @testset "Against the exact moments" begin
        N = 100_000
        for f in (1.0, 2.0, 1.37, 1.5, 7 / 5, 261 / 240, (261 / 240)^7, 1 + √2, 3.00002)
            σ², c₁ = dsmoments(N, f)
            σ²ₑ, c₁ₑ = exactmoments(N, f)
            @test σ² ≈ σ²ₑ rtol = 0.01
            @test c₁ ≈ c₁ₑ atol = 0.01
        end
    end

    @testset "Against Monte Carlo" begin
        N = 400_000
        x = randn(rng, N)
        for f in (1.0, 2.0, 1.37, 1.5, 2.71828, 5.123, 3.00002, 7.99999)
            y = f == 1 ? x : crunch(x, f)   # crunch needs f > 1; f = 1 leaves x as is
            σ², c₁ = dsmoments(N, f)
            σ²ₘ, c₁ₘ = moments(y)
            # Within 4 standard errors of the estimates, for n samples.
            n = length(y)
            @test σ²ₘ ≈ σ² rtol = 4√(2 / n)
            @test c₁ₘ ≈ c₁ atol = 4σ² / √n
        end
    end

    @testset "Crunch" begin
        @test crunch(Float64.(1:10), 2) == [3, 7, 11, 15, 19]
        @test sum(crunch(ones(100), 2.5)) ≈ 100
    end
end
