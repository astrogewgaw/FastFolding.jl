"""Fold X with an exact, integer shift of `shift(j)` bins for period j (1-based)."""
fold(X, shift) = sum(circshift(X[:, j], -shift(j)) for j in axes(X, 2))

"""
The effective shift of period j in output column s + 1: where a delta in bin 1 ends up.
"""
function effshift(Y, p)
    i = something(findfirst(!iszero, Y))
    return mod(1 - i, p)
end

@testset "Transform" begin
    rng = Xoshiro(2020)

    @testset "Extreme shifts are exact" begin
        for m in (1, 2, 3, 5, 8, 13, 64, 100), p in (7, 64)
            X = randn(rng, p, m)
            Y = ffa(X)
            @test Y[:, 1] ≈ fold(X, _ -> 0)
            m > 1 && @test Y[:, m] ≈ fold(X, j -> j - 1)
        end
    end

    @testset "Shifts track the linear drift" begin
        # Each merge rounds the shift by at most half a bin.
        for m in (3, 4, 5, 7, 8, 13, 16, 31, 64, 100, 128)
            p = 2m
            worst = 0.0
            for j in 1:m
                X = zeros(p, m)
                X[1, j] = 1
                Y = ffa(X)
                for s in 0:(m - 1)
                    worst = max(
                        worst, abs(effshift(Y[:, s + 1], p) - (j - 1) * s / (m - 1))
                    )
                end
            end
            @test worst ≤ ceil(log2(m)) / 2
        end
    end

    @testset "Each output is a full fold" begin
        for m in (2, 9, 32), p in (5, 32)
            X = randn(rng, p, m)
            Y = ffa(X)
            @test vec(sum(Y; dims = 1)) ≈ fill(sum(X), m)
        end
        X = ones(Int, 4, 6)
        @test ffa(X) == fill(6, 4, 6)
    end

    @testset "Rolling and linearity" begin
        X = randn(rng, 17, 11)
        Z = randn(rng, 17, 11)
        @test ffa(circshift(X, (5, 0))) ≈ circshift(ffa(X), (5, 0))
        @test ffa(2X + Z) ≈ 2ffa(X) + ffa(Z)
    end

    @testset "A periodic pulse" begin
        # A pulse with a period of p + s₀ / (m - 1) bins peaks in column s₀ + 1.
        p, m, s₀ = 50, 32, 12
        P = p + s₀ / (m - 1)
        x = zeros(p * m)
        for k in 0:(m - 1)
            x[1 + round(Int, k * P) % length(x)] = 1
        end
        Y = ffa(x, p)
        @test argmax(vec(maximum(Y; dims = 1))) == s₀ + 1
        # The FFA rounds shifts per merge, not per period, so a few pulses may land one bin
        # off.
        @test maximum(Y) ≥ 0.8m
    end

    @testset "Vectors, scratch space and allocations" begin
        x = randn(rng, 1000)
        @test ffa(x, 64) ≈ ffa(reshape(x[1:960], 64, 15))
        X = randn(rng, 64, 37)
        Y, B = similar(X), similar(X)
        ffa!(Y, X, B)
        @test Y ≈ ffa(X)
        @test (@allocated ffa!(Y, X, B)) == 0
    end

    @testset "Trial periods" begin
        @test ffaprd(5, 10) ≈ [100 / (10 - s / 4) for s in 0:4]
        @test ffaprd(5, 10, 1.0e-3) ≈ 1.0e-3 .* ffaprd(5, 10)
        @test ffafreq(5, 10, 0.5) ≈ inv.(ffaprd(5, 10, 0.5))
        @test issorted(ffaprd(100, 240))
        @test ffaprd(1, 10) == [10]
        @test ffaprd(1, 10, 0.5) == [5]
    end

    @testset "Errors" begin
        @test_throws DimensionMismatch ffa!(zeros(3, 4), zeros(3, 4), zeros(3, 5))
        @test_throws ArgumentError ffa(zeros(10), 0)
        @test_throws ArgumentError ffa(zeros(10), 11)
        @test_throws ArgumentError ffaprd(0, 10)
        @test_throws ArgumentError ffaprd(5, 1)
        @test_throws ArgumentError ffaprd(5, 10, 0)
    end
end
