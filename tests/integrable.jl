using Test
include("../julia/integrable.jl");using .Integrable
arr(s)=parse.(Int64,split(s,','));rows(a,n)=[a[i:i+n-1] for i in 1:n:length(a)]
keys=(:u,:ux,:uxx,:uxxx,:ut,:nonlinear,:residual,:speed,:mass,:l2,:hamiltonian)
@testset "SymPy exact fixtures" begin
 for line in eachline(joinpath(@__DIR__,"fixtures","integrable.txt"))
    p=split(line,'|')
    if p[1]=="toda"
        a,b,s=arr(p[2]),arr(p[3]),parse(Int,p[4]);n=length(b)
        @test toda_lax(a,b,s)==(L=rows(arr(p[5]),n),B=rows(arr(p[6]),n),Ldot=rows(arr(p[7]),n),aDot=arr(p[8]),bDot=arr(p[9]),scale=s,derivativeScale=s*s,moments=rows(arr(p[10]),5),determinant=arr(p[11]))
    else
        @test kdv_soliton(parse.(Int,p[2:4])...)==NamedTuple{keys}(Tuple(rows(arr(p[5]),2)))
    end
 end
end
@testset "guards and typed inputs" begin
 for (a,b,s) in [([],[0],1),([0],[0,0],0),([101],[0,0],1),((true,),(0,0),1),((typemin(Int),),(0,0),1),((typemax(UInt),),(0,0),1)]
    @test_throws ArgumentError toda_lax(a,b,s)
 end
 for (p,q,s) in [(0,0,1),(1,2,1),(1,0,0),(21,0,1),(1,0,21),(1,0.5,1),(true,0,1),(1,typemin(Int),1),(1,typemax(UInt),1)]
    @test_throws ArgumentError kdv_soliton(p,q,s)
 end
 @test toda_lax((UInt8(2),),(Int8(-1),UInt8(3)),UInt8(1))==toda_lax([2],[-1,3],1)
 @test kdv_soliton(UInt8(3),Int8(-1),UInt8(2))==kdv_soliton(3,-1,2)
 @test toda_lax([0],[0,1],1).determinant==[0,1,0,1]
 @test kdv_soliton(1,1,1).u==[0,1]
end
