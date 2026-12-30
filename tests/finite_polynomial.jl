using Test
include("../julia/finite_polynomial.jl")
using .FinitePolynomial
csv(a)=join(a,",")
ps(a)=isempty(a) ? "-" : join(csv.(a),";")
pss(a)=join(ps.(a),"~")
pc(c)=join([csv(c.pair),ps(c.sPolynomial),pss(c.quotients),ps(c.remainder),string(c.steps)],":")
cs(c)=isempty(c) ? "!" : join([string(pc(v),":",v.scaleFactor,":",v.addedIndex) for v in c],"/")
pcs(c)=isempty(c) ? "!" : join(pc.(c),"/")
rd(r)=[ps(r.normalizedDividend),pss(r.normalizedDivisors),pss(r.quotients),ps(r.remainder),string(r.steps)]
rb(r)=[pss(r.normalizedGenerators),csv(r.initialScales),pss(r.basis),cs(r.construction),pcs(r.pairs),ps(r.normalizedTarget),pss(r.targetQuotients),ps(r.targetRemainder),string(r.targetSteps),string(Int(r.member))]
rq(r)=vcat([csv(getproperty(r,k)) for k in (:modulus,:left,:right,:sum,:product,:leftConjugate,:rightConjugate,:leftFrobenius,:rightFrobenius,:traces,:norms)],[getproperty(r,k)===nothing ? "null" : csv(getproperty(r,k)) for k in (:leftInverse,:rightInverse)])
ints(s)=parse.(Int64,split(s,","))
inp(s)=s=="-" ? [] : ints.(split(s,";"))
inps(s)=inp.(split(s,"~"))
@testset "120 exact independent fixtures" begin
 lines=readlines(joinpath(@__DIR__,"fixtures","finite-polynomial.txt"));@test length(lines)==120
 for line in lines
  f=split(line,"|");p=parse(Int,f[2])
  if f[1]=="D";@test rd(polynomial_division(p,inp(f[3]),inps(f[4])))==f[5:end]
  elseif f[1]=="B";@test rb(buchberger_certificate(p,inps(f[3]),inp(f[4])))==f[5:end]
  else;@test rq(quadratic_extension(p,ints(f[3]),ints(f[4]),ints(f[5])))==f[6:end];end
 end
end
@testset "Bounds, resource guards, integer representations" begin
 D=polynomial_division;B=buchberger_certificate;Q=quadratic_extension
 for p in (1,4,33,true,3.5,typemin(Int64),typemax(UInt128))
  @test_throws ArgumentError D(p,[],[[[0,0,1]]])
 end
 for f in ([[6,1,1]],[[0,0,3]],[Any[0,0,true]],[[0,0,NaN]],[[0,0]],fill([0,0,1],33),[[typemin(Int64),0,1]],[UInt128[0,typemax(UInt128),1]])
  @test_throws ArgumentError D(3,f,[[[0,0,1]]])
 end
 @test_throws ArgumentError D(3,[],[[]])
 @test_throws ArgumentError D(3,[],[[[1,1,1],[1,1,-1]]])
 @test_throws ArgumentError B(3,[[]],[])
 degreeCap=[[[3,1,1],[1,1,4],[4,1,2],[1,4,1],[4,0,2],[3,2,1]],[[1,4,2],[2,2,1],[1,0,2],[1,5,4],[2,4,3],[0,3,2]],[[6,0,4],[4,2,2],[1,5,2],[0,5,1],[0,2,1],[0,4,2]]]
 basisCap=[[[2,1,3],[0,1,2],[0,0,2],[2,2,2]],[[2,2,5],[0,1,1],[2,1,5],[4,0,4]],[[0,0,2],[4,0,5],[0,1,5],[0,3,1]]]
 @test_throws ArgumentError B(5,degreeCap,[])
 @test_throws ArgumentError B(7,basisCap,[])
 @test_throws ArgumentError Q(2,[0,1],[0,0],[0,1])
 @test_throws ArgumentError Q(3,[0,0],[0,0],[0,0])
 @test_throws ArgumentError Q(2,[1,1],Any[true,0],[0,1])
 @test_throws ArgumentError Q(2,[1,1],[typemin(Int64),0],[0,1])
 @test Q(2,[1,1],[0,1],[0,1]).product==[1,1]
 @test Q(2,[1,1],[0,0],[0,1]).leftInverse===nothing
 @test !B(3,[[[1,0,1]],[[0,1,1]]],[[0,0,1]]).member
 for ty in (UInt8,UInt128,Int8,Int128,BigInt)
  @test D(ty(3),[ty[2,0,1]],[[ty[1,0,1]]])==D(3,[[2,0,1]],[[[1,0,1]]])
  @test B(ty(3),[[ty[1,0,1]],[ty[0,1,1]]],[ty[0,0,1]])==B(3,[[[1,0,1]],[[0,1,1]]],[[0,0,1]])
  @test Q(ty(2),ty[1,1],ty[0,1],ty[0,1])==Q(2,[1,1],[0,1],[0,1])
 end
end
