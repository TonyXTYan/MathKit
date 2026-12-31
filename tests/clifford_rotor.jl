using Test
include("../julia/sl2_clifford.jl")
using .Sl2Clifford
rv(s)=parse.(Int,split(s,','))
flat(x::Number)=[x]
flat(x)=reduce(vcat,flat.(x);init=Int[])
enc(q)=join([join(flat(getproperty(q,k)),',') for k in (:raw,:denominator,:matrixNumerator,:actionNumerator,:inverseRaw,:inverseMatrixNumerator)],'|')
@testset "Exact rotor" begin
 rows=readlines(joinpath(@__DIR__,"fixtures","clifford-rotor.tsv"));@test length(rows)==120
 for l in rows
  a,v,b,e=split(l,'\t');q=clifford_rotor(rv(a),rv(v),b=="-" ? nothing : rv(b));c=q.composition
  @test enc(q.first)*(c===nothing ? "" : "|"*enc(c.after)*"|"*enc(c.combined))==e
  @test clifford_rotor(-rv(a),rv(v)).first.matrixNumerator==q.first.matrixNumerator
 end
 @test clifford_rotor(UInt8[1,0,0,1],Int8[1,0,0]).first.actionNumerator==[0,2,0]
 @test_throws ArgumentError clifford_rotor(Any[1,0,0,true],[1,2,3])
 @test_throws ArgumentError clifford_rotor([0,0,0,0],[1,2,3])
 @test_throws ArgumentError clifford_rotor([1,0,0,typemin(Int64)],[1,2,3])
end
