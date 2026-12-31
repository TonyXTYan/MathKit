using Test
include("../julia/sturm_root_isolation.jl")
using .SturmRootIsolation
ints(s)=parse.(Int,split(s,','))
rat(s)=parse.(Int,split(s,'/'))
csv(s)=join(s,',')
rp(s)=join(s,'/')
@testset "Exact independent Sturm" begin
 for line in eachline(joinpath(@__DIR__,"fixtures/sturm-root-isolation.tsv"))
  f=split(line,'|';keepempty=true);c=ints(f[2])
  if f[1]=="c"
   v=sturm_root_count(c,rat(f[3])...,rat(f[4])...)
   @test [csv(v.squareFreeCoefficients),csv(v.gcdCoefficients),join(csv.(v.sturmChain),';'),csv(v.leftLimitSigns),csv(v.rightLimitSigns),csv([v.leftVariation,v.rightVariation,v.openCount,Int(v.leftRoot),Int(v.rightRoot),v.closedCount])]==f[5:end]
  else
   v=isolate_sturm_roots(c,parse.(Int,f[3:5])...)
   @test v.closedCount==parse(Int,f[6])
   @test join([rp(z.point)*":"*string(z.multiplicity) for z in v.points],';')==f[7]
   @test join([rp(z.left)*":"*rp(z.right)*":"*string(z.openCount) for z in v.intervals],';')==f[8]
  end
 end
 @test isolate_sturm_roots(Int16[1,-1000,1000],UInt8(0),UInt8(2),UInt8(1)).status=="unresolved-clusters"
 @test_throws ArgumentError sturm_root_count([0],0,1,1,1)
 @test_throws ArgumentError sturm_root_count([true],0,1,1,1)
 @test_throws ArgumentError sturm_root_count([1],typemin(Int128),1,1,1)
 @test_throws ArgumentError sturm_root_count([typemax(UInt128)],0,1,1,1)
 @test_throws ArgumentError isolate_sturm_roots([1],0,1,typemin(Int8))
end
