using Test
include("../julia/bessel_j.jl")
using .BesselJReference
nums(s)=parse.(Float64,split(s,","))
close(a,b,t=2e-12)=abs(a-b)<=t*max(1,abs(b))
@testset "Independent Bessel fixtures" begin
for k in 1:5, line in eachline(joinpath(@__DIR__,"special-functions/bessel-j-fixtures-$k.txt"))
    f=split(line,"|");n=parse(Int,f[2])
    if f[1]=="c"
        a=bessel_series_coefficients(n,12);@test a.leadingNumerator==parse(BigInt,f[3]);@test a.leadingDenominator==parse(BigInt,f[4]);@test a.coefficients==collect(zip(parse.(BigInt,split(f[5],",")),parse.(BigInt,split(f[6],","))))
    elseif f[1]=="j"
        x=parse(Float64,f[3]);r=bessel_j_jet(n,x)
        for (j,(v,w)) in enumerate(zip([r.value,r.derivative,r.secondDerivative],nums(f[4])))
            @test 0<abs(x)<1e-3 && w!=0 ? abs(v-w)<=2e-12*abs(w) : close(v,w)
            @test r.absoluteRoundoffIndicators[j]>=0
            if r.relativeResolved[j] && w!=0;@test sign(v)==sign(w);end
        end
    else
        r=bessel_positive_zeros(n,3);@test r.status=="complete-scan"
        for (m,z,w) in zip(r.modes,nums(f[3]),nums(f[4]))
            @test close(m.root,z);@test close(m.radialNormAtRootEstimate,w);@test m.certificateValid;@test m.scanBracket[1]<z<m.scanBracket[2];@test prod(m.refinedValues)<0
        end
    end
end
end
@testset "Domain and ODE" begin
for (n,x) in ((17,2),(-17,2),(typemin(Int),1),(typemax(UInt),1),(1.5,1),(0,nextfloat(40.)),(1,nextfloat(0.)),(0,NaN),(0,true))
    @test_throws ArgumentError bessel_j_jet(n,x)
end
for q in (0,13,1.5,typemax(UInt));@test_throws ArgumentError bessel_series_coefficients(2,q);end
for q in (0,4,1.5);@test_throws ArgumentError bessel_positive_zeros(2,q);end
@test bessel_j_jet(Int8(2),3).value==bessel_j_jet(UInt8(2),3).value
for n in -15:15,x in [.25,3,8,20,39]
    a=bessel_j_jet(n,x);p=bessel_j_jet(n-1,x);q=bessel_j_jet(n+1,x)
    @test close(p.value-q.value,2a.derivative)
    @test close(x*x*a.secondDerivative+x*a.derivative+(x*x-n*n)*a.value,0,2e-10)
    @test all(v->v<0,a.analyticTailLogBounds)
end
end
