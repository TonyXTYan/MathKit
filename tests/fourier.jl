using Test
include("../julia/fourier.jl")
using .Fourier

distance(a, b) = hypot(a[1] - b[1], a[2] - b[2])

@testset "Orientation and Nyquist" begin
    terms = fourier_coefficients([(1, 0), (0, -1), (-1, 0), (0, 1)])
    @test first.(terms) == [0, 1, 2, -1]
    for (k, x, y) in terms
        @test distance((x, y), (k == -1 ? 1 : 0, 0)) < 1e-13
    end
    @test distance(fourier_point([last(terms)], 1/8), (sqrt(0.5), -sqrt(0.5))) < 1e-13
    nyquist = fourier_coefficients([(1, 0), (-1, 0)])
    @test distance(fourier_point(nyquist, 1/4), (0, 1)) < 1e-13
    @test fourier_point([], -0.5) == (0, 0)
end

@testset "Reconstruction and Parseval" begin
    for n in (1, 7, 12)
        points = [(j/n, cos(j)) for j in 0:n-1]
        terms = fourier_coefficients(points)
        power = sum(x*x + y*y for (k, x, y) in terms)
        @test power ≈ sum(x*x + y*y for (x, y) in points) / n atol=1e-13
        for j in 0:n-1
            @test distance(fourier_point(terms, j/n), points[j+1]) < 1e-13
        end
    end
end

@testset "Lissajous between samples" begin
    @test distance(lissajous(-0.25, 1, -1), (-1, 1)) < 1e-13
    @test distance(lissajous(0, 1, 1, π/2), (1, 0)) < 1e-13
    curve(t) = lissajous(t, 3, 2, 0.4)
    terms = fourier_coefficients([curve(j/16) for j in 0:15])
    dominant = [(k, x, y) for (k, x, y) in terms if x*x + y*y > 1e-20]
    @test first.(dominant) == [2, 3, -3, -2]
    @test distance(fourier_point(dominant, 0.37), curve(0.37)) < 1e-13
end

@testset "Large frequencies keep their phase" begin
    # (2^53 - 1) 3/4 is a quarter turn over a whole number.
    k = 2^53 - 1
    @test distance(fourier_point([(k, 1, 0)], 0.75), (0, 1)) < 1e-13
    @test distance(fourier_point([(-k, 1, 0)], 0.75), (0, -1)) < 1e-13
end

@testset "Invalid inputs" begin
    for samples in ([], [(NaN, 0)], [(1,)], [(1e308, 0), (1e308, 0)])
        @test_throws ArgumentError fourier_coefficients(samples)
    end
    for k in (0.5, 2^53, Inf, true)
        @test_throws ArgumentError lissajous(0, k, 1)
        @test_throws ArgumentError fourier_point([(k, 1, 0)], 0)
    end
    @test_throws ArgumentError fourier_point([], Inf)
    @test_throws ArgumentError fourier_point([(1, 0, NaN)], 0)
end
