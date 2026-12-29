using Test
include("../julia/benchmark.jl")
include("../julia/ode.jl")
using .SolverBenchmark, .ODE

@testset "Solver diagnostics" begin
    @test stability_response(rk4_step,-100).gain ≈ 4004901 atol=1e-8
    @test convergence_order(0.04,0.01) ≈ 2 atol=1e-12
    @test symplectic_defect([1 2;0 1]) == 0
    @test symplectic_defect([2 0;0 1]) ≈ sqrt(2) atol=1e-12
    @test_throws ArgumentError symplectic_defect(zeros(1,1))
    f(t,y) = [y[2],-y[1]]
    test(n) = benchmark_solver(rk4_step,f,0,[1,0],1,n,[cos(1),-sin(1)];
                                observe=y -> [sum(abs2,y)], reverse=true)
    a,b = test(10),test(20)
    @test a.evaluations == 40
    @test convergence_order(a.error,b.error) ≈ 4 atol=1e-3
    @test 1e-8 < a.peak_drift[1] < 1e-6
    @test 1e-8 < a.reverse_error < 1e-6
end
