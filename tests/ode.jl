using Test
include("../julia/ode.jl")
using .ODE

oscillator(t, y) = [y[2], t - y[1]]

function final_error(advance, n)
    y = [1.0, 0.0]
    for i in 0:n-1
        y = advance(oscillator, i/n, y, 1/n)
    end
    # x″ + x = t, with x(0) = 1 and x′(0) = 0.
    s, c = sincos(1.0)
    return hypot(y[1] - (1 + c - s), y[2] - (1 - s - c))
end

@testset "Fixed steps" begin
    for (advance, order, reference, bound) in [
        (midpoint_step, 2, [0.995, -0.095], 6e-4),
        (rk4_step, 4, [0.9951708333333333, -0.0948375], 8e-8),
    ]
        @testset "Order $order" begin
            y = [1, 0]
            @test isapprox(advance(oscillator, 0, y, 0.1), reference; atol=1e-15, rtol=0)
            fine = final_error(advance, 20)
            @test fine < bound
            @test abs(final_error(advance, 10) / fine / 2^order - 1) < 0.01

            scalar = [1.0]
            for i in 0:19
                scalar = advance((t, p) -> [p[1]^2], -i/20, scalar, -1/20)
            end
            @test abs(scalar[1] - 0.5) < (order == 2 ? 3e-4 : 2e-8) # y(t) = 1/(1−t)

            buffer = zeros(2)
            function derivative(t, point)
                buffer .= oscillator(t, point)
                empty!(point)
                return buffer
            end
            @test advance(derivative, 0, y, 0.1) == advance(oscillator, 0, y, 0.1)
            @test y == [1, 0]
            @test advance((t, p) -> error("unexpected call"), 0, y, 0) == y

            for bad in ([], [NaN], [false], ["1"], nothing)
                @test_throws ArgumentError advance(oscillator, 0, bad, 1)
                @test_throws ArgumentError advance((t, p) -> bad, 0, [1], 1)
            end
            @test_throws ArgumentError advance((t, p) -> [1, 2], 0, [1], 1)
            @test_throws ArgumentError advance((t, p) -> [1/(0.5 - t)], 0, [1], 1)
            @test_throws ArgumentError advance((t, p) -> [1e308], 0, [1], 4)
            @test_throws ArgumentError advance(oscillator, 0, y, Inf)
            @test_throws ArgumentError advance(oscillator, NaN, y, 1)
            @test_throws ArgumentError advance(oscillator, 1e20, y, 1)
            @test_throws ArgumentError advance(nothing, 0, y, 1)
        end
    end
end
