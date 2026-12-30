using Test
include("../julia/sl2_clifford.jl")
using .Sl2Clifford
csv(a)=join(a,",")
mat(a)=join(csv.(a),";")
towers(s)=join([string(v.highestWeight,",",v.casimir,":",join(mat.(v.tower),"~")) for v in s],"/")
rr(r)=[string(r.highestWeight),string(r.dimension),csv(r.weights),csv(r.raising),csv(r.lowering),csv(r.metricDiagonal),csv(r.commutatorDiagonal),csv(r.casimirDiagonal)]
tr(r)=[string(r.dimension),towers(r.summands)]
function cr(r)
    p=r.pauliRepresentation
    [csv(r.product),csv(r.reverseA),csv(r.reverseB),csv(r.reverseProduct),csv(r.normA),csv(r.normB),p===nothing ? "null" : join(mat.([p.left,p.right,p.product,p.matrixProduct]),"/")]
end
ints(s)=parse.(Int64,split(s,","))
@testset "Exact independent fixtures" begin
 lines=readlines(joinpath(@__DIR__,"fixtures","sl2-clifford.txt"));@test length(lines)==122
 for line in lines
  f=split(line,"|")
  if f[1]=="R";@test rr(sl2_representation(parse(Int,f[2])))==f[3:end]
  elseif f[1]=="T";@test tr(sl2_tensor_decomposition(parse(Int,f[2]),parse(Int,f[3])))==f[4:end]
  else;@test cr(clifford_product(ints(f[2]),ints(f[3]),ints(f[4])))==f[5:end];end
 end
end
@testset "Bounds, integer representations, orientation" begin
 R=sl2_representation;T=sl2_tensor_decomposition;C=clifford_product
 for m in (-1,13,true,NaN,1.5,typemin(Int64),typemax(UInt128),big(10)^100)
  @test_throws ArgumentError R(m)
 end
 for m in (-1,7,true,Inf,typemin(Int64),typemax(UInt128))
  @test_throws ArgumentError T(m,1)
 end
 for sig in ([],[0],[true],[2],fill(1,5),[typemax(UInt128)])
  @test_throws ArgumentError C(sig,[0,0],[0,0])
 end
 @test_throws ArgumentError C([1],[0,17],[0,0])
 @test_throws ArgumentError C([1],Any[0,true],[0,0])
 @test_throws ArgumentError C([1],[0,typemin(Int64)],[0,0])
 @test_throws ArgumentError C([1],UInt128[0,typemax(UInt128)],[0,0])
 @test_throws ArgumentError C([1,1],[0,0],[0,0])
 @test R(1).weights==[1,-1]
 @test [s.highestWeight for s in T(1,1).summands]==[2,0]
 @test C([-1],[0,1],[0,1]).product==[-1,0]
 @test C([1,1],[0,1,0,0],[0,0,1,0]).product==[0,0,0,1]
 @test C([1,1],[0,0,1,0],[0,1,0,0]).product==[0,0,0,-1]
 for ty in (UInt8,UInt128,Int8,Int128,BigInt)
  @test R(ty(6))==R(6)
  @test T(ty(6),ty(5))==T(6,5)
  @test C(ty[1,1,1],ty[0,1,0,0,0,0,0,0],ty[0,0,1,0,0,0,0,0])==C([1,1,1],[0,1,0,0,0,0,0,0],[0,0,1,0,0,0,0,0])
 end
end
