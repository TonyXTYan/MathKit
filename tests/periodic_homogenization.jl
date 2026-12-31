using Test
include("../julia/periodic_homogenization.jl")
using .PeriodicHomogenization
ints(s)=parse.(Int,split(s,","))
rat(s)=Tuple(parse.(Int128,split(s,"/")))
qs(s)=rat.(split(s,","))
const keys=[:effectiveConductivity,:totalResistance,:firstResistanceMoment,:reciprocalContrast,:initialFlux,:effectiveInitialFlux,:initialFluxDifference,:initialFluxDifferenceBound,:uniformErrorBound,:maxSampleError]
const sk=[:x,:value,:effectiveValue,:error,:flux,:resistancePrimitive]
@testset "72 exact independent periodic layer problems" begin
for k in 1:3,line in eachline(joinpath(@__DIR__,"periodic-homogenization-$k.txt"))
 a=split(line,"|");r=periodic_layered_homogenization(ints(a[1]),ints(a[2]),parse.(Int,a[3:6])...)
 @test [getproperty(r,k) for k in keys]==qs(a[7]);@test length(r.samples)==parse(Int,a[8]);@test length(r.segments)==parse(Int,a[9])
 for item in split(a[10],";");i,v=split(item,":");s=r.samples[parse(Int,i)+1];@test [getproperty(s,k) for k in sk]==qs(v);end
 for item in split(a[11],";");i,v=split(item,":");x=split(v,",");s=r.segments[parse(Int,i)+1];@test [getproperty(s,k) for k in (:period,:phase,:start,:end,:conductivity)]==parse.(Int,x[1:5]);@test [s.gradientStart,s.gradientEnd,s.fluxBalanceResidual]==rat.(x[6:8]);end
 @test r.certificateValid
end
end
@testset "Typed domain and constant medium" begin
for v in (([],[],1,0,1,0),([1],[2],1,0,1,0),([1,2],[0,3],1,0,1,0),([1,2],[2,65],1,0,1,0),([17,1],[2,3],1,0,1,0),([1,2],[2,3],65,0,1,0),([1,2],[2,3],1,true,1,0),([1,2],[2,3],typemax(UInt),0,1,0),([typemin(Int),1],[1,2],1,0,1,0))
 @test_throws ArgumentError periodic_layered_homogenization(v...)
end
r=periodic_layered_homogenization(UInt8[1,2,3],UInt8[5,5,5],UInt8(64),-1000,1000,1000)
@test r.uniformErrorBound==(0,1);@test r.maxSampleError==(0,1);@test r.effectiveConductivity==(5,1)
@test periodic_layered_homogenization([1,1],[2,4],2,0,1,0).maxSampleError==(1,12)
@test periodic_layered_homogenization([1,1],[2,4],4,0,1,0).maxSampleError==(1,24)
end
