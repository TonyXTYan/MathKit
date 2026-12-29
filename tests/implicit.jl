using Test
include("../julia/implicit.jl")
using .Implicit

@testset "Dense systems and nonlinear equations" begin
    @test solve_linear([0 2e-120;1e120 2e120], [4e-120,7e120]) ≈ [3,2] atol=1e-14
    @test_throws ArgumentError solve_linear([1 2;2 4], [1,2])
    @test_throws ArgumentError solve_linear([1 NaN;0 1], [1,2])
    phi(x) = x[1]*x[2]^2
    @test gradient(phi, [2,3]) ≈ [9,12] atol=1e-8
    @test hessian(phi, [2,3]) ≈ [0 6;6 4] atol=1e-6
    @test jacobian(x -> [x[1]^2,x[1]^3], [2]) ≈ reshape([4,12],2,1) atol=1e-8
    @test_throws ArgumentError hessian(x->Inf, [0])
    f(x) = [x[1]^2+x[2]-6, x[1]-x[2]]
    root = newton_solve(f,[1,1])
    @test root.root ≈ [2,2] atol=1e-11
    @test root.residual <= 1e-12
    @test abs(newton_solve(x->[x[1]^2-2],[0.01]).root[1] - sqrt(2)) < 1e-11
    @test_throws ArgumentError newton_solve(x->[x[1]^2+1],[0])
    @test_throws ArgumentError newton_solve(f,[1,1];max_iterations=1)
end

decay(t,y) = -1000 .* y
force(t,y) = [2t]
@testset "Implicit steps" begin
    methods = (backward_euler_step, implicit_midpoint_step, trapezoidal_step,
               gauss_legendre4_step, radau_iia3_step, bdf2_step)
    expected = (1/101,-49/51,-49/51,9412/10612,-194/10406,2/203)
    for (step,exact) in zip(methods,expected)
        extra = step == bdf2_step ? ([2],) : ()
        @test abs(step(decay,0,[1],0.1,extra...)[1] - exact) < 1e-10
        prev = step == bdf2_step ? ([1],) : ()
        @test abs(step(force,0,[0],-1,prev...)[1] - (step == backward_euler_step ? 2 : 1)) < 1e-10
        @test step(decay,0,[3],0,extra...) == [3]
    end
    @test_throws ArgumentError backward_euler_step((t,y)->[],0,[1],1)
    @test_throws ArgumentError bdf2_step(decay,0,[1],1,[])
end

@testset "Field evaluation counts" begin
    # One update from s stages in two dimensions costs s(1 + 4s + 1)
    # calls plus any initial or final slopes outside the Newton solve.
    steps = (backward_euler_step, implicit_midpoint_step, trapezoidal_step,
             gauss_legendre4_step, radau_iia3_step, bdf2_step)
    for (step, expected) in zip(steps, (6,7,7,22,20,6))
        calls = Ref(0)
        function counted(t, y)
            calls[] += 1
            [y[2], -y[1]]
        end
        extra = step == bdf2_step ? ([1, 1/128],) : ()
        step(counted, 0, [1,0], 1/128, extra...)
        @test calls[] == expected
    end
end
