"""
Brute force: the best dot product with the unit-norm, zero-mean boxcar template, over phase.
"""
function bruteforce(y, w, σ)
    p = length(y)
    h = √((p - w) / (p * w))
    b = w * h / (p - w)
    t = [i ≤ w ? h : -b for i in 1:p]
    return maximum(sum(circshift(t, k) .* y) for k in 0:(p - 1)) / σ
end

@testset "S/N" begin
    rng = Xoshiro(2291)

    @testset "Width trials" begin
        @test widths(100) == [1, 2, 3, 4, 6, 9, 13, 19]
        @test widths(240) == [1, 2, 3, 4, 6, 9, 13, 19, 28, 42]
        @test widths(10; δmax = 0.05) == [1]
        @test widths(100; wₛ = 2) == [1, 2, 4, 8, 16]
        @test_throws ArgumentError widths(100; δmax = 1.5)
        @test_throws ArgumentError widths(100; wₛ = 1)
    end

    @testset "Template" begin
        for p in (16, 100, 241), w in (1, 3, 7, 15)
            h = √((p - w) / (p * w))
            b = w * h / (p - w)
            @test w * h ≈ (p - w) * b                    # Zero mean.
            @test w * h^2 + (p - w) * b^2 ≈ 1            # Unit norm.
        end
    end

    @testset "Boxcar pulses" begin
        for p in (32, 100, 250), w in (1, 2, 5, 13)
            y = zeros(p)
            y[1:w] .= 1
            h = √((p - w) / (p * w))
            S = snr(y, [w])
            @test only(S) ≈ w * h
            # When the pulse width is a trial, that trial scores best.
            ws = widths(p; δmax = 0.3)
            w ∈ ws && @test ws[argmax(snr(y, ws))] == w
        end
    end

    @testset "Against brute force" begin
        for p in (20, 64, 101)
            y = randn(rng, p)
            y[5:9] .+= 2
            ws = widths(p; δmax = 0.25)
            @test snr(y, ws; σ² = 1.7^2) ≈ [bruteforce(y, w, 1.7) for w in ws]
        end
    end

    @testset "Invariances" begin
        y = randn(rng, 128)
        ws = widths(128)
        S = snr(y, ws)
        @test snr(circshift(y, 37), ws) ≈ S        # Phase.
        @test snr(y .+ 5, ws) ≈ S                  # Offset.
        @test snr(3y, ws; σ² = 9) ≈ S              # Scale.
    end

    @testset "Noise" begin
        # Over a fixed phase, the template's response to unit Gaussian noise is N(0, 1).
        p, w, n = 64, 4, 20000
        h = √((p - w) / (p * w))
        b = w * h / (p - w)
        t = [i ≤ w ? h : -b for i in 1:p]
        r = [sum(t .* randn(rng, p)) for _ in 1:n]
        @test abs(mean(r)) < 0.05
        @test std(r) ≈ 1 atol = 0.03
    end

    @testset "Lag-1 autocorrelation" begin
        for p in (16, 63, 240), w in (1, 2, 7, 15)
            h = √((p - w) / (p * w))
            b = w * h / (p - w)
            t = [i ≤ w ? h : -b for i in 1:p]
            A₁ = sum(t .* circshift(t, -1))
            bx = Boxcars([w], p; σ² = 2.0, c₁ = 0.3)
            @test only(bx.σ) ≈ √(2.0 + 2 * 0.3 * A₁)
        end
        @test Boxcars([1, 4], 50).σ == [1, 1]
    end

    @testset "Downsampled noise" begin
        # Folding noise downsampled by a non-integer factor correlates adjacent bins. With
        # the moments of dsmoments, the template's response at a fixed phase is N(0, 1).
        p, m, n = 63, 40, 6000
        for f in (1.37, 1.5, 1 + √2), w in (1, 4, 13)
            N = ceil(Int, (m * p + 1) * f) + 1
            σ², c₁ = dsmoments(N, f)
            bx = Boxcars([w], p; σ² = m * σ², c₁ = m * c₁)
            h = √((p - w) / (p * w))
            b = w * h / (p - w)
            t = [i ≤ w ? h : -b for i in 1:p]
            r = map(1:n) do _
                y = crunch(randn(rng, N), f)
                sum(t .* vec(sum(reshape(y[1:(m * p)], p, m); dims = 2))) / only(bx.σ)
            end
            @test std(r) ≈ 1 rtol = 0.035
        end
    end

    @testset "Matrices and allocations" begin
        Y = randn(rng, 50, 7)
        ws = widths(50)
        S = snr(Y, ws; σ² = 4)
        @test size(S) == (7, length(ws))
        @test S[3, :] ≈ snr(Y[:, 3], ws; σ² = 4)
        @test snr(Y, ws; σ² = 4, c₁ = 0.5)[3, :] ≈ snr(Y[:, 3], ws; σ² = 4, c₁ = 0.5)
        out, C = zeros(length(ws)), zeros(50 + maximum(ws) + 1)
        y = Y[:, 1]
        bx = Boxcars(ws, 50; σ² = 4)
        snr!(out, y, bx, C)
        @test out ≈ snr(y, ws; σ² = 4)
        @test (@allocated snr!(out, y, bx, C)) == 0
    end

    @testset "Errors" begin
        @test_throws ArgumentError snr(zeros(10), Int[])
        @test_throws ArgumentError snr(zeros(10), [0])
        @test_throws ArgumentError snr(zeros(10), [10])
        @test_throws ArgumentError snr(zeros(10), [2]; σ² = 0)
        @test_throws ArgumentError snr(zeros(10), [2]; c₁ = -1)
        @test_throws ArgumentError snr(zeros(10, 2), [2]; σ² = -1)
        @test_throws DimensionMismatch snr!(zeros(1), zeros(11), Boxcars([2], 10), zeros(20))
    end
end
