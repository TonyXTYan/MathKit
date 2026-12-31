using Test
include("../julia/fem2d.jl")
using .Fem2D
arr(s)=parse.(Float64,split(s,","))
normc(a)=maximum(abs,a;init=0.)
near(a,b,s)=length(a)==length(b)&&normc(a.-b)<=5e-10*max(s,1e-200)
@testset "72 independent exact triangle and sparse FEM references" begin
 count=0
 for p in filter(x->startswith(x,"fem2d-"),readdir("tests/fixtures")),line in readlines(joinpath("tests/fixtures",p))
  q=split(line,"|");nx,ny,d=parse.(Int,[q[1],q[2],q[5]]);lx,ly=parse.(Float64,q[3:4]);t,src,bc,b,u,w,r,diag,k0,b0,en=arr.(q[6:end]);z=fem2d_solve(nx,ny,lx,ly,t,src,bc,d);@test z.resolved;count+=1
  @test near(z.load,b,normc(b));@test near(z.values,u,normc(u));@test near(z.correction,w,normc(w));@test near(z.residual,r,max(normc(r),normc(b),normc(u)));@test near([row[i] for (i,row) in enumerate(z.K)],diag,normc(diag));@test near(vcat(z.localElements[1].stiffness...),k0,normc(k0));@test near(z.localLoad[1],b0,max(normc(b0),normc(b)));@test near([z.energy,z.elasticEnergy,z.externalWork,z.variationEnergy,z.work],en,normc(en));@test z.energyGapPrediction==z.variationEnergy
 end
 @test count==72
end
@testset "FEM cancellation, typed guards and refinement" begin
 z=fem2d_solve(2,2,1,1,[1,0,1],[-8,8,-8,0,0,0,0,0,0],[1e100,0,0]);@test z.energy==z.externalWork==z.energyGapPrediction==0
 z=fem2d_solve(2,3,1,2,[1,0,1],zeros(12),[1e99,0,0]);@test z.values==fill(1e99,12);@test z.energy==0
 z=fem2d_solve(UInt8(2),Int8(3),1,2,[1,0,1],ones(12));@test z.resolved
 for d in 0:2
  last=Inf
  for n in [2,4,6,8,10]
   ex=[sin(pi*i/n)*sin(pi*j/n) for j in 0:n for i in 0:n];z=fem2d_solve(n,n,1,1,[1,0,1],2*pi^2 .* ex,[0,0,0],d);@test z.resolved;er=normc(z.values.-ex);@test er<last;last=er
  end
  @test last<.06
 end
 for n in (typemax(UInt64),typemin(Int64),true,2.0)
  @test_throws ArgumentError fem2d_assemble(n,2,1,1,[1,0,1],Float64[])
 end
 @test_throws ArgumentError fem2d_assemble(2,2,1,1,[1,1,1],ones(9))
 @test !fem2d_solve(2,2,1,1,[1,0,1],ones(9),[1e100,0,0]).resolved
end
