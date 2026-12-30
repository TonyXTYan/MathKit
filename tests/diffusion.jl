using Test
include("../julia/diffusion.jl")
using .Diffusion

@testset "Periodic heat equation" begin
    g = periodic_diffusion([5, 4], [1, 0.5], 1)
    rates = [2 - 2cos(2π*k/5) + 4*(2 - 2cos(2π*j/4)) for k in 0:4, j in 0:3]
    for k in 0:4, j in 0:3
        @test g.rate([k, j]) ≈ rates[k+1, j+1] atol=3e-14
    end
    @test g.max_rate ≈ maximum(rates) atol=3e-14
    @test diffusion_gain(g.max_rate, 1.00001*g.max_step) < -1
    e = periodic_diffusion([8, 6], [1, 1], 1)
    @test e.fastest == [4, 3]
    @test e.max_step == 0.25
    @test diffusion_gain(e.rate([0, 0]), e.max_step) == 1
    @test diffusion_gain(e.max_rate, e.max_step) == -1
    odd = periodic_diffusion([3], [1], 5e307)
    @test odd.max_rate ≈ 1.5e308 rtol=2e-15
    @test odd.rate([1]) == odd.rate([2])
    @test diffusion_gain(odd.max_rate, odd.max_step) ≈ -1 atol=2e-15
    for scale in (1e-200, 1e200)
        even = periodic_diffusion([2], [scale], scale)
        @test even.max_step ≈ scale/2 rtol=2e-15
    end
    @test_throws ArgumentError g.rate([0, 4])
    @test_throws ArgumentError g.rate([0])
    @test_throws ArgumentError periodic_diffusion([1], [1], 1)
    @test_throws ArgumentError periodic_diffusion([2], [0], 1)
    @test_throws ArgumentError diffusion_gain(4, 1e308)
end

@testset "Runge–Kutta diffusion" begin
    for n in (2, 3, 5, 8, 13)
        g = periodic_diffusion([n], [0.5], 1.3)
        @test diffusion_step_limit(g.max_rate, "heun") == g.max_step
        for method in ("heun", "rk4")
            dt = diffusion_step_limit(g.max_rate, method)
            @test diffusion_gain(0, dt, method) == 1
            @test diffusion_gain(g.max_rate, dt, method) ≈ 1 atol=3e-15
            @test diffusion_gain(g.max_rate, 0.999dt, method) < 1
            @test diffusion_gain(g.max_rate, 1.001dt, method) > 1
            @test all(0 < diffusion_gain(g.rate([k]), dt, method) <= 1 + 3e-15 for k in 0:n-1)
        end
    end
    @test diffusion_gain(1, 1, "heun") == 0.5
    @test diffusion_gain(1, 1, "rk4") == 0.375
    @test diffusion_gain(2e77, 1, "rk4") ≈ 1e308 / 1.5 rtol=2e-15
    @test_throws ArgumentError diffusion_gain(1e200, 1, "rk4")
    @test_throws ArgumentError diffusion_gain(1, 1, "implicit")
    @test_throws ArgumentError diffusion_step_limit(1, "implicit")
    @test_throws ArgumentError diffusion_step_limit(0, "rk4")
end
