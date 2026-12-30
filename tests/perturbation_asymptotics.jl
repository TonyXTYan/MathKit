using Test
include("../julia/perturbation_asymptotics.jl")
using .PerturbationAsymptotics
ints(s)=parse.(Int64,split(s,","))
akeys=(:coefficientDenominator,:denominator,:sum,:next,:lower,:upper,:residualNumerator,:residualDenominator,:positiveLevelLower,:positiveLevelUpper)
lkeys=(:denominator,:sum,:next,:lower,:upper,:nextRatioNumerator,:nextRatioDenominator)
@testset "Perturbation and asymptotic fixtures" begin
 lines=readlines(joinpath(@__DIR__,"fixtures","perturbation-asymptotics.txt"));@test length(lines)==230
 for line in lines
    a=split(line,"|");p=ints(a[2])
    if a[1]=="A"
        r=avoided_crossing_certificate(p...);@test r.coefficients==ints(a[3]);@test r.terms==ints(a[4]);@test [getproperty(r,k) for k in akeys]==ints(a[5])
    elseif a[1]=="L"
        r=laplace_endpoint_certificate(p...);@test reduce(vcat,r.rows)==ints(a[3]);@test [getproperty(r,k) for k in lkeys]==ints(a[4])
    else
        error("unknown fixture")
    end
 end
end
@testset "Guards and series distinctions" begin
 for v in [(0,0,0),(-1,0,0),(17,0,0),(1,-1,0),(1,9,0),(1,0,5),(1,0,-1),(true,0,0),(1,0.5,0),(1,0,NaN),(typemin(Int64),0,0),(1,typemax(UInt64),0)]
    @test_throws ArgumentError avoided_crossing_certificate(v...)
 end
 for v in [(0,0),(33,0),(1,-1),(1,9),(true,0),(1,0.5),(typemax(UInt64),0),(1,typemin(Int8))]
    @test_throws ArgumentError laplace_endpoint_certificate(v...)
 end
 @test avoided_crossing_certificate(UInt8(16),Int8(8),UInt8(4))==avoided_crossing_certificate(16,8,4)
 @test laplace_endpoint_certificate(UInt8(32),Int8(8))==laplace_endpoint_certificate(32,8)
 for i in 0:8,n in 0:3
    a=avoided_crossing_certificate(1,i,n);b=avoided_crossing_certificate(1,i,n+1)
    @test b.sum==a.sum+a.next
    @test b.lower>=a.lower&&b.upper<=a.upper
 end
 a=laplace_endpoint_certificate(1,8);@test a.next==40320;@test a.upper-a.lower>1
 @test avoided_crossing_certificate(16,0,4).positiveLevelLower==16*8388608
end
