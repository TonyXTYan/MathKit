using Test
include("../julia/calculus.jl")
using .Calculus

num(t)=parse(Float64,t)
nums(t)=num.(split(t,","))
near(a,b)=isapprox(a,b;rtol=1e-12,atol=1e-12)
vecnear(a,b)=length(a)==length(b) && all(near(x,y) for (x,y) in zip(a,b))
@testset "Shared exact fixtures" begin
    for line in readlines(joinpath(@__DIR__,"calculus-fixtures.tsv"))
        (isempty(line) || startswith(line,"#")) && continue
        r=split(line,'\t'); kind=r[1]
        if kind=="poly"
            c=nums(r[2]);t,a,b,v,d,e,q=num.(r[3:9])
            @test vecnear(polynomial_jet(c,t),[v,d,e])
            @test near(polynomial_value(c,t),v)
            dc=derivative_coefficients(c)
            @test near(polynomial_value(dc,t),d)
            @test near(polynomial_value(derivative_coefficients(dc),t),e)
            @test vecnear(derivative_coefficients(antiderivative_coefficients(c)),c)
            @test near(polynomial_integral(c,a,b),q)
            @test near(polynomial_integral(c,b,a),-q)
        elseif kind=="interp"
            x,y=nums(r[2]),nums(r[3]);c=newton_coefficients(x,y)
            @test vecnear(c,nums(r[5]))
            @test near(evaluate_newton(x,c,num(r[4])),num(r[6]))
            @test all(near(evaluate_newton(x,c,z),v) for (z,v) in zip(x,y))
        elseif kind=="quad"
            c=nums(r[2]);a,b=num.(r[3:4]);n=parse(Int,r[5]);f=x->polynomial_value(c,x)
            @test near(trapezoid(f,a,b,n),num(r[6]))
            @test near(simpson(f,a,b,n),num(r[7]))
        else
            @test false
        end
    end
end
@testset "Refinement, invalid data and scale" begin
    @test near((trapezoid(x->x*x,0,1,8)-1/3)/(trapezoid(x->x*x,0,1,16)-1/3),4)
    @test near((simpson(x->x^4,0,1,8)-1/5)/(simpson(x->x^4,0,1,16)-1/5),16)
    @test polynomial_integral([1],1e16,1e16+2)==2
    @test derivative_coefficients([2])==[0]
    @test trapezoid(x->error("zero width"),3,3,1)==0
    @test near(trapezoid(x->1e308,0,0.1,100),1e307)
    @test_throws ArgumentError polynomial_jet([],1)
    @test_throws ArgumentError polynomial_jet([NaN],1)
    @test_throws ArgumentError polynomial_value([1e308,1e308],2)
    @test_throws ArgumentError polynomial_integral([1],-1e308,1e308)
    @test_throws ArgumentError newton_coefficients([0,-0.0],[1,2])
    @test_throws ArgumentError newton_coefficients([-1e308,1e308],[1,2])
    @test_throws ArgumentError evaluate_newton([0,1],[1],0)
    @test_throws ArgumentError simpson(identity,0,1,1)
    @test_throws ArgumentError simpson(identity,0,1,1000001)
    @test_throws ArgumentError trapezoid(identity,1e16,1e16+2,2)
    @test_throws ArgumentError trapezoid(x->Inf,0,1,1)
    @test_throws ArgumentError simpson(x->1e308,0,2,2)
end

@testset "Under-resolved grid and scale" begin
    a,b=1e16,1e16+6
    tiny=nextfloat(0.0)
    for rule in (trapezoid,simpson)
        @test_throws ArgumentError rule(x->x-a,a,b,2)
        @test_throws ArgumentError rule(x->x-a,b,a,2)
        @test_throws ArgumentError rule(x->tiny,0,1e308,8)
        @test_throws ArgumentError rule(x->floatmin(Float64),1e308,0,8)
        @test near(rule(x->1+x,0,1,10000),1.5)
        @test near(rule(x->1+x,1,0,10000),-1.5)
        @test rule(x->0,0,1e308,8)==0
    end
    for v in (tiny,3*tiny,-tiny,-3*tiny)
        @test_throws ArgumentError antiderivative_coefficients([0,v])
        @test_throws ArgumentError polynomial_integral([0,v],0,1e162)
        @test_throws ArgumentError polynomial_integral([0,v],1e162,0)
    end
    @test antiderivative_coefficients([tiny,0])==[0,tiny,0]
    @test polynomial_integral([0,tiny],1,1)==0
end
