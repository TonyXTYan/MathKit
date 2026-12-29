using Test
include("../julia/diagnostics.jl")
using .Diagnostics

@testset "Finite-time growth and sampled paths" begin
    g = lyapunov(x -> 2*x, (x,u) -> 2*u, [0.], [3.], 1200, 2., 3)
    @test g.exponent ≈ log(2)/2 atol=1e-12
    @test g.direction == [1.]
    @test_throws ArgumentError lyapunov(identity,(x,u)->[0.],[1],[1],3)
    s = bifurcation_sweep((r,x)->r*x*(1-x),[2.9,3.2,3.5],0.2,1000,48)
    @test [detect_period(row,16,1e-8) for row in eachrow(s)] == [1,2,4]
    @test poincare_section([-1 0;0 1;1 2;-1 4],1,0,0) == [[0.,1.],[0.,3.]]
    r = recurrence_stats(reshape(0:3,4,1),1.,2.)
    @test (r.pairs,r.inner,r.outer) == (6,3,5)
    @test r.dimension ≈ log2(5/3) atol=1e-12
    @test isnothing(recurrence_stats(reshape(0:3,4,1),1.,2.,1).dimension)
end
