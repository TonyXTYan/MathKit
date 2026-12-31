using Test
include("../julia/bessel_y.jl")
using .BesselYReference
nums(s)=parse.(Float64,split(s,","))
ratio(s)=Tuple(parse.(BigInt,split(s,"/")))
function singular_entry(v)
    p,q=split(v,":");(;power=parse(Int,p),ratio=ratio(q))
end
close(a,b,t=3e-12)=abs(a-b)<=t*max(1,abs(b))
@testset "Independent Bessel Y fixtures" begin
files=filter(x->occursin(r"^bessel-y-fixtures-\d+\.txt$",basename(x)),readdir(joinpath(@__DIR__,"special-functions");join=true));@test length(files)>=3
for file in files,line in eachline(file)
    f=split(line,"|");n=parse(Int,f[2])
    if f[1]=="c"
        r=bessel_y_coefficients(n,12);@test r.orderSign==parse(Int,f[3])
        a=f[4]=="-" ? NamedTuple[] : singular_entry.(split(f[4],","))
        @test r.singular==a;@test r.harmonicWeights==ratio.(split(f[5],","))
    else
        r=bessel_y_jet(n,parse(Float64,f[3]))
        for (j,(v,w)) in enumerate(zip([r.value,r.derivative,r.secondDerivative],nums(f[4])))
            @test close(v,w);@test abs(v-w)<=r.absoluteRoundoffIndicators[j]+1e-300
            if r.relativeResolved[j]&&w!=0;@test sign(v)==sign(w);@test r.relativeIndicators[j]!==nothing;else;@test r.relativeIndicators[j]===nothing;end
        end
        @test all(close(v,w) for (v,w) in zip([r.jValue,r.jDerivative,r.jSecondDerivative],nums(f[5])))
        @test abs(r.wronskianResidual)<4e-12;@test abs(r.normalizedOdeResidual)<4e-12
    end
end
end
@testset "Guards, singular branch and parent reuse" begin
for (n,x) in ((17,2),(-17,2),(typemin(Int),1),(typemax(UInt),1),(1.5,1),(0,nextfloat(8.)),(1,0),(1,-1),(1,nextfloat(0.)),(0,NaN),(0,true),(0,prevfloat(2.0^-30)))
    @test_throws ArgumentError bessel_y_jet(n,x)
end
for q in (0,13,1.5,typemax(UInt));@test_throws ArgumentError bessel_y_coefficients(2,q);end
@test bessel_y_jet(Int8(2),3).value==bessel_y_jet(UInt8(2),3).value
for n in 0:16,x in [2.0^-30,.25,3,6,8]
    a=bessel_y_jet(n,x);b=bessel_y_jet(-n,x);p=BesselYReference.BesselJReference.bessel_j_jet(n,x)
    @test [a.jValue,a.jDerivative,a.jSecondDerivative]==[p.value,p.derivative,p.secondDerivative]
    @test [b.value,b.derivative,b.secondDerivative]==(-1)^n.*[a.value,a.derivative,a.secondDerivative]
    @test a.singularTerms==n;@test a.regularTerms==97
end
r=bessel_y_jet(0,.8935769662791675);@test !r.relativeResolved[1];@test r.relativeIndicators[1]===nothing
end
