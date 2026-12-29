using Test
include("../julia/adaptive.jl")
using .Adaptive

field(t, y) = [y[2], t-y[1]]
@testset "Fixed and adaptive explicit methods" begin
    for (step, expected) in ((euler_step, 0), (heun_step, 1/2), (ralston_step, 1/3))
        @test step((t,y)->[t*t,2], 0, [0,0], 1) ≈ [expected,2] atol=1e-15
        @test step((t,y)->error("unexpected call"), 0, [1], 0) == [1]
        @test_throws ArgumentError step((t,y)->[], 0, [1], 1)
        @test_throws ArgumentError step(field, 1e30, [1,0], 1)
    end

    # Stability polynomial tails at z=1 from symbolic/adaptive.py.
    for (method, tail) in (("dopri5",1/600), ("rkf45",1/2080), ("bs",1/720 + 1/8640))
        r = integrate_adaptive((t,y)->y, 0, [1], 1; method=method, atol=1, rtol=0)
        @test (r.accepted, r.rejected) == (1,0)
        @test abs(r.state[1] - (163/60 + tail)) < 3e-15
        s, c = sincos(1.0)
        opts = (method=method, atol=1e-12, rtol=1e-10, initial_step=2)
        forward = integrate_adaptive(field, 0, [1,0], 1; opts...)
        @test forward.time == 1 && forward.accepted > 1 && forward.rejected > 0
        @test forward.state ≈ [1+c-s, 1-s-c] atol=1e-10
        back = integrate_adaptive(field, 1, forward.state, 0; opts...)
        @test back.time == 0
        @test back.state ≈ [1,0] atol=1e-10
        @test_throws ArgumentError integrate_adaptive(field, 0, [1,0], 1; opts..., max_steps=1)

        buffer = zeros(2)
        function slope(t, point)
            empty!(point)
            buffer .= [t*t, 1]
        end
        y = zeros(2)
        fit = integrate_adaptive(slope, 0, y, 1; method=method, initial_step=0.3)
        @test y == [0,0] && fit.time == 1 && fit.accepted == 2
        @test fit.state ≈ [1/3, 1] atol=1e-14
        for bad in ([], [NaN, 1], [0])
            @test_throws ArgumentError integrate_adaptive((t,y)->bad, 0, [1,0], 1; method=method)
        end
    end

    @test integrate_adaptive((t,y)->error("unexpected call"), 0, [1], 0).accepted == 0
    for opts in ((method="x",), (atol=0,), (rtol=-1,), (initial_step=0,),
                 (initial_step=1e-30,), (max_steps=0,), (max_steps=true,))
        @test_throws ArgumentError integrate_adaptive(field, 1, [1,0], 2; opts...)
    end
end
