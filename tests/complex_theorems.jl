using Test
include("../julia/complex_theorems.jl")
using .ComplexTheoremsBackend
pt(s)=Tuple(parse.(Int,split(s,",")))
pts(s)=s=="-" ? [] : pt.(split(s,";"))
fs(s)=s=="-" ? [] : [((p[1],p[2]),p[3]) for p in pts(s)]
ex(p)=join(p,",")
close(a,b)=@test abs(a-b)<=1e-11*max(1,abs(b))
@testset "complex theorem references" begin
    for line in readlines(joinpath(@__DIR__,"fixtures/complex-theorems.txt"))
        a=split(line,"|");v=pts(a[2])
        if a[1]=="C"
            args=(v,pts(a[3]),pt(a[4]),parse(Int,a[5]))
            if a[6]=="ERR";@test_throws ArgumentError polynomial_cauchy(args...);continue;end
            r=polynomial_cauchy(args...);@test r.winding==parse(Int,a[6]);@test join(ex.(r.taylorCoefficients),";")==a[7]
            for (key,b) in zip((:coefficient,:derivative,:integralOverTwoPiI),a[8:end]);@test ex(getproperty(r,key))==b;end
            n=parse.(BigInt,split(a[10],","));close(r.integral[1],-2pi*Float64(n[2]));close(r.integral[2],2pi*Float64(n[1]))
        elseif a[1]=="A"
            z,p=fs(a[3]),fs(a[4])
            if a[5]=="ERR";@test_throws ArgumentError factored_argument_principle(v,z,p);continue;end
            r=factored_argument_principle(v,z,p);@test ex((r.zerosWindingTotal,r.polesWindingTotal,r.argumentWinding))==a[5]
            s=join([ex((f.point...,f.zeroMultiplicity,f.poleMultiplicity,f.canceledMultiplicity,f.netMultiplicity,f.winding===nothing ? "-" : f.winding,Int(f.removableOnContour))) for f in r.factors],";")
            @test (isempty(s) ? "-" : s)==a[6]
            @test factored_argument_principle(v,reverse(z),reverse(p))==r
        else
            args=(v,parse(Int,a[3]))
            if a[4]=="ERR";@test_throws ArgumentError polygon_monodromy(args...);continue;end
            r=polygon_monodromy(args...);@test ex((r.winding,r.endSheet,r.sqrtSignChange))==a[4]
            for (key,b) in zip((:deltas,:phases),a[5:end]), (x,y) in zip(getproperty(r,key),parse.(Float64,split(b,",")));close(x,y);end
            for (i,z) in enumerate(r.values)
                q=v[mod1(i,length(v))];x,y=z.sqrt;sc=4e-12*max(1,hypot(q...));close(z.log[1],log(hypot(q...)));close(z.log[2],r.phases[i]);@test abs(x*x-y*y-q[1])<=sc;@test abs(2*x*y-q[2])<=sc
            end
            @test r.values[end].sqrt==Tuple(r.sqrtSignChange*x for x in r.values[1].sqrt)
        end
    end
    v=pts("8,0;0,8;-8,0;0,-8");f=fs("8,0,2")
    @test factored_argument_principle(v,f,f).factors[1].removableOnContour
    @test_throws ArgumentError factored_argument_principle(v,f,fs("8,0,1"))
    for n in (UInt8(2),Int8(2),big(2));@test polynomial_cauchy(v,[(1,1),(2,3),(4,5)],(UInt8(0),Int8(0)),n)==polynomial_cauchy(v,[(1,1),(2,3),(4,5)],(0,0),2);end
    for n in (true,typemin(Int64),typemax(UInt64),big(2)^100);@test_throws ArgumentError polygon_monodromy(v,n);@test_throws ArgumentError polynomial_cauchy(v,[(1,1)],(0,0),n);end
    @test_throws ArgumentError polynomial_cauchy(v,[(1,1)],(typemin(Int64),0),0)
    @test_throws ArgumentError polygon_monodromy(pts("1,0;-1,0"))
end
