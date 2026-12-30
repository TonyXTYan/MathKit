using Test
include("../julia/laplace_response.jl")
using .LaplaceResponse
include("../julia/ode.jl")
using .ODE
vals(s)=parse.(Float64,split(s,','))
function close(x,y,scale=abs(y))
    @test isfinite(x)&&abs(x-y)<=5e-12*scale+4*nextfloat(0.)
end
@testset "independent Laplace and Green/Volterra fixtures" begin
    for line in readlines(joinpath(@__DIR__,"laplace-response.tsv"))
        k,a,w=split(line,'\t');v=vals(a)
        if k in ("poly","cos","sin")
            got=k=="poly" ? laplace_exponential_polynomial(v[1],Int(v[2]),v[3],v[4]) : laplace_oscillation(k,v...)
            y=vals(w);scale=hypot(y...)
            for (x,z) in zip(got,y);close(x,z,scale);end
        elseif k=="grid"
            head,contractive,ts,ys,zs=split(w,';');h,q=vals(head)
            grid=volterra_exponential_grid(v[1:4]...,Int(v[5]))
            close(grid.step,h);close(grid.homogeneousMultiplier,q,max(1,abs(q)))
            @test grid.contractive==(contractive=="1")
            for (arr,s) in ((grid.times,ts),(grid.values,ys),(grid.auxiliary,zs))
                y=vals(s);@test length(arr)==length(y)
                for (x,z) in zip(arr,y);close(x,z,max(1,abs(z)));end
            end
        else
            fn=Dict("green"=>causal_green,"conv"=>exponential_convolution,"ode"=>first_order_response,"volterra"=>volterra_exponential_response)[k]
            y,scale=vals(w);close(fn(v...),y,scale)
        end
    end
    @test_throws ArgumentError laplace_exponential_polynomial(0,0,0,1)
    @test_throws ArgumentError laplace_exponential_polynomial(0,0,1e-13,0)
    @test_throws ArgumentError laplace_exponential_polynomial(0,9,1,0)
    @test_throws ArgumentError laplace_oscillation("tan",0,1,1,0)
    @test_throws ArgumentError laplace_oscillation("cos",0,1,1e-13,1)
    @test_throws ArgumentError causal_green(1,10,-10)
    @test_throws ArgumentError first_order_response(0,1,1,-1)
    @test_throws ArgumentError volterra_exponential_response(21,1,1,1)
    @test_throws ArgumentError volterra_exponential_grid(0,0,1,0,32)
    @test_throws ArgumentError volterra_exponential_grid(0,0,1,1,4097)
    @test laplace_transform_info("poly",2,3).poles==[(point=(2.,0.),order=4)]
    @test laplace_transform_info("cos",-1,-4).poles==[(point=(-1.,-4.),order=1),(point=(-1.,4.),order=1)]
    @test laplace_transform_info("sin",2,0).roc=="all-complex"
    @test laplace_oscillation("sin",0,0,1e-15,0)==(0.,0.)
end
@testset "stable repeated rate and convergence" begin
    close(volterra_exponential_response(20,20,-20,10),1.)
    close(volterra_exponential_response(-20,-20,-20,10),exp(-400))
    exact=volterra_exponential_response(-1,0,.5,1)
    errors=[abs(volterra_exponential_grid(-1,0,.5,1,n).values[end]-exact) for n in (32,64,128,4096)]
    @test errors[2]<.6*errors[1]&&errors[3]<.6*errors[2]&&errors[4]<errors[3]
    z=[0.];h=1/200
    for i in 0:199;z=rk4_step((t,q)->[-1.6*q[1]+exp(t)],i*h,z,h);end
    @test abs(exp(1)+.4*z[1]-volterra_exponential_response(-2,1,.4,1))<1e-9
end
