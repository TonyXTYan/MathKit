using Test
include("../julia/affine_forms.jl")
using .AffineForms
rows(obj)=[join(string.(v isa AbstractVector ? v : [v]),",") for v in values(obj)]
ints(a)=parse.(Int64,split(a,","))
@testset "Independent exact fixtures" begin
 lines=readlines(joinpath(@__DIR__,"fixtures","affine-forms.txt"));@test length(lines)==150
 for line in lines
   f=split(line,"|");n=f[1]=="G" ? 5 : 4
   fn=Dict("G"=>affine_chart_geometry,"T"=>affine_chart_transition,"F"=>affine_exterior_forms)[f[1]]
   @test rows(fn(ints.(f[2:n+1])...))==f[n+2:end]
 end
end
@testset "Bounds, integer representations, orientation" begin
 G=affine_chart_geometry;T=affine_chart_transition;F=affine_exterior_forms;I=[1,0,0,1];z=[0,0];f=[0,0,0,0,1,0]
 for j in ([1,2,2,4],[0,0,0,0],[1,0,0,17],[1,0,0,NaN],Any[1,0,0,true],[1,0,0],BigInt[1,0,0,big(10)^100],UInt128[1,0,0,typemax(UInt128)],Int64[0,0,0,typemin(Int64)])
   @test_throws ArgumentError G(j,z,z,z,z)
 end
 @test_throws ArgumentError T(I,z,[1,2,2,4],z)
 @test_throws ArgumentError F(I,z,f,[0])
 @test rows(F([0,1,1,0],z,f,f))[end-1:end]==["-1","-1"]
 @test G([16,15,15,14],z,z,z,z).inverse==["-14","15","15","-16"]
 for ty in (UInt8,UInt128,Int8,Int128,BigInt)
   @test G(ty.(I),ty.(z),ty.(z),ty.(z),ty.(z))==G(I,z,z,z,z)
   @test F(ty.(I),ty.(z),ty.(f),ty.(f))==F(I,z,f,f)
 end
end
