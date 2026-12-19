"""Reference running median: the median of each window of the edge-padded input."""
function refmed(x, w)
    N, ν = length(x), w ÷ 2
    ξ = [x[clamp(j, 1, N)] for j in (1 - ν):(N + ν)]
    return [median(ξ[i:(i + w - 1)]) for i in 1:N]
end

@testset "Running median" begin
    rng = Xoshiro(497)

    @testset "Exact" begin
        for N in (10, 101, 1000), w in (1, 3, 5, 9, 51)
            w < N || continue
            x = randn(rng, N)
            @test runmed(x, w) == refmed(x, w)
        end
        # Ties, integers and non-contiguous input.
        x = rand(rng, 1:5, 500)
        @test runmed(x, 21) == refmed(x, 21)
        y = randn(rng, 2000)
        @test runmed(view(y, 1:2:2000), 31) == refmed(y[1:2:2000], 31)
        @test runmed(Float32.(y), 11) isa Vector{Float32}
        @test runmed(ones(10), 3) == ones(10)
    end

    @testset "Fast" begin
        x = randn(rng, 5000)
        @test fastrunmed(x, 99; nmin = 101) == runmed(x, 99)
        @test fastrunmed(x, 100; nmin = 101) == runmed(x, 101)
        # A slowly varying trend is followed closely, despite the scrunching.
        t = range(0, 1; length = 100_000)
        trend = 5 .* sin.(2π .* t)
        m = fastrunmed(trend .+ randn(rng, length(t)), 2001; nmin = 101)
        @test maximum(abs.(m .- trend)[5000:(end - 5000)]) < 0.2
        @test length(m) == length(t)
    end

    @testset "Preprocessing" begin
        x = 3 .+ 2 .* randn(rng, 10_000)
        z = normalise(x)
        @test mean(z) ≈ 0 atol = 1.0e-12
        @test std(z; corrected = false) ≈ 1
        t = (0:99_999) .* 1.0e-3
        red = 10 .* sin.(2π .* t ./ 50)
        y = deredden(red .+ randn(rng, length(t)), 1.0e-3; width = 2.0)
        @test abs(mean(y)) < 0.05
        @test std(y) ≈ 1 rtol = 0.05
    end

    @testset "Errors" begin
        @test_throws ArgumentError runmed(ones(10), 4)
        @test_throws ArgumentError runmed(ones(10), 11)
        @test_throws ArgumentError normalise(ones(10))
        @test_throws ArgumentError deredden(ones(10), 0)
    end
end
