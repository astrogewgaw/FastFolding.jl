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
            @test snr(y, ws, 1.7) ≈ [bruteforce(y, w, 1.7) for w in ws]
        end
    end

    @testset "Invariances" begin
        y = randn(rng, 128)
        ws = widths(128)
        S = snr(y, ws)
        @test snr(circshift(y, 37), ws) ≈ S        # Phase.
        @test snr(y .+ 5, ws) ≈ S                  # Offset.
        @test snr(3y, ws, 3) ≈ S                   # Scale.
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

    @testset "Matrices and allocations" begin
        Y = randn(rng, 50, 7)
        ws = widths(50)
        S = snr(Y, ws, 2)
        @test size(S) == (7, length(ws))
        @test S[3, :] ≈ snr(Y[:, 3], ws, 2)
        out, C = zeros(length(ws)), zeros(50 + maximum(ws) + 1)
        y = Y[:, 1]
        snr!(out, y, ws, 2, C)
        @test (@allocated snr!(out, y, ws, 2, C)) == 0
    end

    @testset "Errors" begin
        @test_throws ArgumentError snr(zeros(10), Int[])
        @test_throws ArgumentError snr(zeros(10), [0])
        @test_throws ArgumentError snr(zeros(10), [10])
        @test_throws ArgumentError snr(zeros(10), [2], 0)
        @test_throws ArgumentError snr(zeros(10, 2), [2], -1)
    end
end
