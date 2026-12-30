using Test
include("../julia/curvature_holonomy.jl")
using .CurvatureHolonomy
canon(v)=v===nothing ? "null" : v isa Bool ? string(Int(v)) : string(v)
rows(d)=[join(canon.(v isa AbstractVector ? v : [v]),",") for v in values(d)]
ints(s)=parse.(Int64,split(s,","))
function points(s)
 a=ints(s);[a[i:i+1] for i in 1:2:length(a)]
end
@testset "Independent exact fixtures" begin
 lines=readlines(joinpath(@__DIR__,"fixtures","curvature-holonomy.txt"));@test length(lines)==150
 for line in lines
  f=split(line,"|");a=ints(f[2])
  if f[1]=="M"
   r=warped_metric(a,parse(Int,f[3]),parse(Int,f[4]));n=5
  elseif f[1]=="P"
   r=warped_parallel_transport(a,points(f[3]),parse(Int,f[4]));n=5
  else
   r=gauge_holonomy(a,ints(f[3]),points(f[4]),parse(Int,f[5]));n=6
  end
  @test rows(r)==f[n:end]
 end
end
@testset "Bounds and representations" begin
 M=warped_metric;P=warped_parallel_transport;G=gauge_holonomy
 for x in (NaN,Inf,true,1.5,17,typemin(Int64),typemax(UInt128),big(10)^100)
  @test_throws ArgumentError M([1,0,0],x,1)
 end
 for s in (0,17,true,1.5,typemin(Int64),typemax(UInt128))
  @test_throws ArgumentError M([1,0,0],0,s)
 end
 @test_throws ArgumentError M(Any[1,0,true],0,1)
 @test_throws ArgumentError M([0,1,0],0,1)
 @test_throws ArgumentError P([0,0,1],[[-1,0],[1,0]],1)
 @test_throws ArgumentError P([-1,0,1],[[-2,0],[2,0]],1)
 @test_throws ArgumentError P([1,0,0],[[0,0]],1)
 @test_throws ArgumentError P([1,0,0],fill([0,0],34),1)
 @test_throws ArgumentError G(zeros(Int,6),zeros(Int,6),[[0,0],[17,0]],1)
 @test_throws ArgumentError G(zeros(Int,6),zeros(Int,6),[[0,0],[typemin(Int64),0]],1)
 @test_throws ArgumentError G(zeros(Int,6),zeros(Int,6),[[0,0],UInt128[typemax(UInt128),0]],1)
 path=[[0,0],[1,0],[1,1],[0,1],[0,0]]
 @test P([1,0,1],path,1).angle=="-2"
 @test P([1,0,1],reverse(path),1).angle=="2"
 @test P([1,0,1],path[1:end-1],1).curvatureFlux===nothing
 @test G([0,0,0,0,1,0],[1,2,3,4,5,6],path,1).gaugedPhase=="1"
 for ty in (UInt8,UInt128,Int8,Int128,BigInt)
  @test M(ty[1,0,1],ty(1),ty(1))==M([1,0,1],1,1)
  @test P(ty[1,0,1],[ty.(p) for p in path],ty(1))==P([1,0,1],path,1)
  @test G(ty[0,0,0,0,1,0],ty[1,2,3,4,5,6],[ty.(p) for p in path],ty(1))==G([0,0,0,0,1,0],[1,2,3,4,5,6],path,1)
 end
end
