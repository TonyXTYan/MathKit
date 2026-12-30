using Test
include("../julia/grassmann_koszul.jl")
using .GrassmannKoszul
csv(a)=join(a,",")
mat(a)=isempty(a) ? "-" : join(csv.(a),";")
grades(a)=join(csv.(a),"/")
cols(a)=join([join(mat.(g),"~") for g in a],"/")
opt(a)=a===nothing ? "null" : string(a)
rg(r)=[csv(getproperty(r,k)) for k in (:product,:gradedSwapped,:gradedCommutator,:dLeft,:dRight,:dProduct,:leibnizRhs,:dSquaredLeft,:dSquaredRight,:berezin)]
rk(r)=[grades(r.grades),csv(r.dimensions),cols(r.differential),csv(r.ranks),csv(r.betti),string(Int(r.exact)),string(r.euler),opt(r.pivot),opt(r.homotopyScale),r.homotopyNumerators===nothing ? "null" : cols(r.homotopyNumerators)]
rm(r)=vcat([mat(getproperty(r,k)) for k in (:firstBladeMap,:secondBladeMap,:compositeGenerators,:compositeBladeMap,:sequentialBladeMap)],string(Int(r.commuting)))
ints(s)=parse.(Int64,split(s,","))
pairs(s)=ints.(split(s,";"))
@testset "120 exact independent fixtures" begin
 lines=readlines(joinpath(@__DIR__,"fixtures","grassmann-koszul.txt"));@test length(lines)==120
 for line in lines
  f=split(line,"|")
  if f[1]=="G";@test rg(grassmann_algebra(ints(f[2]),ints(f[3]),ints(f[4])))==f[5:end]
  elseif f[1]=="K";@test rk(koszul_complex(ints(f[2])))==f[3:end]
  else;@test rm(koszul_chain_composition(ints(f[2]),ints(f[3]),ints(f[4]),pairs(f[5]),pairs(f[6])))==f[7:end];end
 end
end
@testset "Bounds and integer representations" begin
 G=grassmann_algebra;K=koszul_complex;M=koszul_chain_composition
 for v in ([],fill(0,5),[17],[true],[NaN],[1.5],[typemin(Int64)],[typemax(UInt128)],[big(10)^100])
  @test_throws ArgumentError K(v)
 end
 @test_throws ArgumentError G([1],[0],[0,0])
 @test_throws ArgumentError G([1],Any[0,true],[0,0])
 @test_throws ArgumentError G([1],[0,17],[0,0])
 @test_throws ArgumentError G([1],UInt128[0,typemax(UInt128)],[0,0])
 @test_throws ArgumentError M([1],[0],[0],[[0,1]],[[0,1]])
 @test_throws ArgumentError M([0],[0],[0],[[1,1]],[[0,1]])
 @test_throws ArgumentError M([0],[0],[0],[[0,5]],[[0,1]])
 @test_throws ArgumentError M([0],[0],[0],[Any[0,true]],[[0,1]])
 @test_throws ArgumentError M([0],[0],[0],[[typemin(Int64),1]],[[0,1]])
 @test G([1,2],[0,1,0,0],[0,1,0,0]).product==[0,0,0,0]
 @test G([1,2],[0,1,0,0],[0,0,1,0]).product==[0,0,0,1]
 @test K([0,0]).betti==[1,2,1]
 @test K([0,-2]).betti==[0,0,0]
 @test K([0,-2]).homotopyScale==-2
 @test M([0,0],[0,0],[0,0],[[0,1],[0,1]],[[0,1],[1,1]]).compositeBladeMap[4]==[0,0]
 for ty in (UInt8,UInt128,Int8,Int128,BigInt)
  @test G(ty[1,2],ty[0,1,0,0],ty[0,0,1,0])==G([1,2],[0,1,0,0],[0,0,1,0])
  @test K(ty[0,2])==K([0,2])
  @test M(ty[0,0],ty[0,0],ty[0,0],[ty[0,1],ty[0,1]],[ty[0,1],ty[1,1]])==M([0,0],[0,0],[0,0],[[0,1],[0,1]],[[0,1],[1,1]])
 end
end
