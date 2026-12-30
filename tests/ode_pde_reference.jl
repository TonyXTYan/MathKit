using Test
include("../julia/ode_pde_reference.jl")
using .OdePdeReference
@testset "ODE/PDE independent fixtures" begin
    for s in eachline(joinpath(@__DIR__,"numerical-analysis/ode-pde-fixtures.tsv"))
        op,fields...=split(s,'\t');a,want,tol=[parse.(Float64,split(v,',')) for v in fields]
        if op=="logistic"
            got=[logistic_reference(a...)]
        elseif op=="oscillator"
            got=damped_oscillator_reference(a...)
        elseif op=="transport"
            got=upwind_transport(a[2:end],a[1])
        elseif op=="laplace"
            p,r=laplace_jacobi(a[3:end],Int(a[1]),Int(a[2]));got=[p;r]
        else
            b,c,n=a[1:3];n=Int(n);old,p=a[4:3+n],a[4+n:end];boundary=b==0 ? "fixed" : "periodic"
            got=op=="start" ? wave_start(p,old,c,boundary) : wave_step(old,p,c,boundary)
        end
        @test length(got)==length(want)
        for (v,w,e) in zip(got,want,tol)
            @test abs(v-w)<=e
        end
    end
    p=[0,1,2,3,0];before=copy(p)
    @test upwind_transport(p,1)==[0,0,1,2,3]
    @test upwind_transport(p,-1)==[1,2,3,0,0]
    @test p==before
    @test wave_step(p,p,0)==p
    @test wave_start([2,2,2],[0,0,0],1,"periodic")==[2,2,2]
    h=[i*i-j*j for i in 0:4 for j in 0:6];@test laplace_jacobi(h,5,7)==(h,0)
    for c in (NaN,Inf,1.0000001,-1.0000001,true)
        @test_throws ArgumentError upwind_transport(p,c)
    end
    for c in (NaN,Inf,1.0000001,-1,nextfloat(0.))
        @test_throws ArgumentError wave_step(p,p,c)
    end
    @test_throws ArgumentError wave_step([1,2,3],[1,2,3],.5)
    @test_throws ArgumentError wave_step(p,p,.5,"bad")
    @test_throws ArgumentError wave_start(p,[0,1,0],.5)
    @test_throws ArgumentError laplace_jacobi(p,3,3)
    @test_throws ArgumentError logistic_reference(-.1,1,1)
    @test_throws ArgumentError damped_oscillator_reference(1,0,0,1,1)
end
include("../julia/ode.jl")
using .ODE
@testset "Reuse existing RK4" begin
    for (initial,reference,rhs) in (
        ([.2],[logistic_reference(.2,1.3,2)],(t,y)->[1.3*y[1]*(1-y[1])]),
        ([1.,.5],damped_oscillator_reference(1,.5,2,.4,2),(t,y)->[y[2],-.8*y[2]-4*y[1]]))
        last=nothing
        for n in (16,32,64)
            y=initial;h=2/n
            for i in 0:n-1
                y=rk4_step(rhs,i*h,y,h)
            end
            err=sqrt(sum(abs2,y.-reference))
            if last!==nothing
                @test 12<last/err<20
            end
            last=err
        end
    end
end
