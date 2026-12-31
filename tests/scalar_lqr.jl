using Test
include("../julia/scalar_lqr.jl");using .ScalarLQR
enc(x::Integer)=string(x,"/1")
enc(x::AbstractVector)=join((v isa AbstractVector ? join(v,"/") : enc(v) for v in x),",")
pair(x)=join(x,"/")
seq(x)=parse.(Int,split(x,","))
@testset "Scalar LQR exact symbolic reference" begin
 for line in eachline(joinpath(@__DIR__,"fixtures","scalar-lqr.tsv"))
   s=split(line,'\t');a=seq(s[1]);z=scalar_lqr_exact(a...,seq(s[2]))
   vals=[enc(z.horizon),enc(vcat(z.H...)),enc(z.g),[enc(getproperty(z,k)) for k in (:P,:D,:K,:optimalControls,:optimalStates,:candidateStates,:lambda,:gradient)]...,pair(z.optimalCost),pair(z.candidateCost),pair(z.gap),enc(z.bellman),pair(z.quadraticGap)]
   @test vals==s[3:end]
 end
 for a in [(3,1,1,1,1,0,[0]),(1,1,-1,1,1,0,[0]),(1,1,1,0,1,0,[0]),(1,1,1,1,0,0,[0]),(1,1,1,1,1,typemin(Int),[0]),(1,1,1,1,1,0,Int[]),(1,1,1,1,1,0,[false]),(1,1,1,1,1,0,[9]),(-2,2,4,4,1,-8,[8,8,8,8]),(typemax(UInt),1,1,1,1,0,[0])]
   @test_throws ArgumentError scalar_lqr_exact(a...)
 end
 @test scalar_lqr_exact(Int8(1),UInt8(1),UInt8(1),UInt8(2),UInt8(1),Int8(3),UInt8[0,0,0])==scalar_lqr_exact(1,1,1,2,1,3,[0,0,0])
end
