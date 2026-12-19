@testset "Downsampling" begin
    rng = Xoshiro(4654)

    @testset "Variance formula" begin
        @test dsvariance(1000, 1) == 1
        @test dsvariance(1000, 4) == 4
        @test dsvariance(10^6, 2.37) ≈ 2.37 - 1 / 3
        x = floor(Int, 1000 / 3.0001) * 0.0001
        @test dsvariance(1000, 3.0001) ≈ 3 - x + 2x^2 / 3
    end

    @testset "Against Monte Carlo" begin
        N = 400_000
        x = randn(rng, N)
        for f in (1.0, 2.0, 1.37, 2.71828, 5.123, 3.00002, 7.99999)
            y = f == 1 ? x : crunch(x, f)   # crunch needs f > 1; f = 1 leaves x as is
            @test var(y) ≈ dsvariance(N, f) rtol = 0.02
        end
    end

    @testset "Crunch" begin
        @test crunch(Float64.(1:10), 2) == [3, 7, 11, 15, 19]
        @test sum(crunch(ones(100), 2.5)) ≈ 100
    end
end
