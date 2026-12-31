using Test
include("../julia/radon_nikodym.jl")
using .RadonNikodym
ints(s)=s=="-" ? Int[] : parse.(Int,split(s,","))
rat(s)=Tuple(parse.(Int128,split(s,"/")))
ds(s)=[v=="-" ? nothing : rat(v) for v in split(s,",")]
ix(s)=s=="-" ? nothing : parse(Int,s)
@testset "180 independent finite measure and spike fixtures" begin
for k in 1:3,line in eachline(joinpath(@__DIR__,"radon-nikodym-$k.txt"))
 a=split(line,"|")
 if a[1]=="d"
  r=finite_radon_nikodym(ints(a[2]),ints(a[3]),ints(a[4]))
  @test r.muTotal==parse(Int128,a[5]);@test r.nuTotal==parse(Int128,a[6]);@test r.acMasses==ints(a[7]);@test r.singularMasses==ints(a[8])
  @test r.acTotal==parse(Int128,a[9]);@test r.singularTotal==parse(Int128,a[10]);@test r.density==ds(a[11]);@test r.absoluteContinuityWitness==ix(a[12]);@test r.absolutelyContinuous==(a[12]=="-")
  @test r.mutuallySingular==(a[13]=="1");@test r.singularSupport==ints(a[14]);@test r.muNullAtoms==ints(a[15]);@test r.integral==parse(Int128,a[16]);@test r.acIntegral==parse(Int128,a[17]);@test r.singularIntegral==parse(Int128,a[18]);@test r.densityIntegral==r.acIntegral;@test r.certificateValid
 elseif a[1]=="c"
  r=finite_density_chain(ints(a[2]),ints(a[3]),ints(a[4]));@test r.nuNotDominatedByMu==ix(a[5]);@test r.rhoNotDominatedByNu==ix(a[6]);@test r.certificateValid==(a[7]=="ok")
  if a[7]=="ok";@test r.nuOverMu==ds(a[8]);@test r.rhoOverNu==ds(a[9]);@test r.rhoOverMu==ds(a[10]);@test r.product==ds(a[11]);@test r.zeroExtended==ints(a[12]);else;@test r.status=="hypotheses-fail";end
 else
  r=shrinking_interval_spike(parse.(Int,a[2:7])...)
  @test r.point==rat(a[8]);@test r.epsilon==rat(a[9]);@test r.value==parse(Int128,a[10]);@test r.supportMeasure==rat(a[11]);@test r.strictSuperlevelMeasure==rat(a[12]);@test r.integral==rat(a[13]);@test r.l1Norm==r.integral;@test r.l2NormSquared==rat(a[14]);@test r.pointwiseZeroFrom==parse(Int128,a[15]);@test r.dominatorIntegralLowerBound==rat(a[16]);@test length(r.dyadicIntervals)==parse(Int,a[7])
  for (j,v) in enumerate(r.dyadicIntervals);@test v==(order=Int128(2)^(j-1),left=(1,Int128(2)^j),right=(1,Int128(2)^(j-1)),integralLowerBound=(1,2));end
 end
end
end
@testset "Typed domain guards" begin
for a in (([],[],[]),([0],[1],[1,2]),([0],[-1],[1]),([1000001],[0],[0]),([0],[0],[true]),([typemax(UInt)],[0],[0]),([0],[0],[typemin(Int)]))
 @test_throws ArgumentError finite_radon_nikodym(a...)
end
for a in ((0,0,1,1,1,1),(1,2,1,1,1,1),(1,0,1,0,1,1),(1,0,1,1,1,21),(typemax(UInt),0,1,1,1,1))
 @test_throws ArgumentError shrinking_interval_spike(a...)
end
@test finite_radon_nikodym(UInt8[1],UInt8[2],Int8[-3]).integral==-6
@test finite_density_chain([1],[0],[0]).zeroExtended==[0]
end
