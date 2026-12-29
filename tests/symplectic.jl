using Test
include("../julia/symplectic.jl")
using .Symplectic

methods_and_orders = [
    (symplectic_euler_kick_step, 1, 0.04), (symplectic_euler_drift_step, 1, 0.04),
    (velocity_verlet_step, 2, 5e-4), (position_verlet_step, 2, 5e-4),
    (ruth3_step, 3, 6e-6), (yoshida4_step, 4, 5e-7), (yoshida6_step, 6, 3e-10),
]

@testset "Orderings" begin
    for (step, q, p) in [
        (symplectic_euler_kick_step, 0.96, -0.2), (symplectic_euler_drift_step, 1, -0.2),
        (velocity_verlet_step, 0.98, -0.198), (position_verlet_step, 0.98, -0.2),
    ]
        s = step(identity, -, [1], [0], 0.2)
        @test hypot(s.q[1] - q, s.p[1] - p) < 1e-13
    end
end

@testset "Orders on H = exp(p) + exp(q)" begin
    function step_error(step, n)
        q, p = [0.0], [0.0]
        for _ in 1:n
            q, p = step(z -> exp.(z), z -> -exp.(z), q, p, 1/n)
        end
        a = log(cosh(1.0))
        hypot(q[1] - (1-a), p[1] - (-1-a))
    end
    for (step, order, bound) in methods_and_orders
        fine = step_error(step, 20)
        @test fine < bound
        @test step_error(step, 10)/fine/2^order ≈ 1 atol=0.03
    end
end

@testset "Reversibility" begin
    kick(q) = -(q .^ 3)
    for step in (velocity_verlet_step, position_verlet_step, yoshida4_step, yoshida6_step)
        q, p = [1, 2], [0.3, 0.5]
        s = step(identity, kick, q, p, 0.1)
        back = step(identity, kick, s.q, s.p, -0.1)
        @test back.q ≈ q atol=1e-13
        @test back.p ≈ p atol=1e-13
    end
end

@testset "Zero steps and invalid inputs" begin
    unused(x) = error("Unexpected evaluation")
    for (step, _, _) in methods_and_orders
        @test step(unused, unused, [1], [0], 0) == (q=[1], p=[0])
        @test_throws ArgumentError step(identity, identity, [], [], 0)
        @test_throws ArgumentError step(identity, identity, [0], [1, 2], 0)
        @test_throws ArgumentError step(identity, identity, [NaN], [1], 0)
        @test_throws ArgumentError step(identity, identity, [0], [1], Inf)
        @test_throws ArgumentError step(identity, z -> [], [0], [1], 0.1)
        @test_throws ArgumentError step(z -> [NaN], identity, [0], [1], 0.1)
        @test_throws ArgumentError step(identity, identity, [1e308], [1e308], 10)
    end
end
