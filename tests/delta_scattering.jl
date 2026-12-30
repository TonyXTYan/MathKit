using Test
include("../julia/delta_scattering.jl");using .DeltaScattering
arr(s)=parse.(Int64,split(s,','))
@testset "SymPy point interaction" begin
 for line in eachline(joinpath(@__DIR__,"fixtures","delta-scattering.txt"))
    p=split(line,'|');r,t,m=arr.(p[4:6]);ps=split(p[11],';')
    pole=p[11]=="none" ? nothing : (poleImag=arr(ps[1]),bound=length(ps)==3,boundEnergy=length(ps)==3 ? arr(ps[2]) : nothing,boundNormSquared=length(ps)==3 ? arr(ps[3]) : nothing)
    @test delta_scattering(parse.(Int64,p[1:3])...)==(reflection=r,transmission=t,scattering=[[r,t],[t,r]],transfer=[[m[1:3],m[4:6]],[m[7:9],m[10:12]]],flux=arr(p[7]),greenFree=arr(p[8]),greenOrigin=arr(p[9]),greenCorrection=arr(p[10]),pole)
    @test delta_pole(parse(Int,p[2]),parse(Int,p[3]))==pole
 end
end
@testset "guards" begin
 for (k,g,s) in [(0,1,1),(-1,1,1),(1,0,0),(1,0,-1),(10001,0,1),(1,10001,1),(1,1,10001),(typemin(Int),1,1),(1,typemax(UInt),1),(true,1,1),(1,1.5,1)]
    @test_throws ArgumentError delta_scattering(k,g,s)
 end
 @test delta_scattering(UInt16(10000),Int16(-10000),UInt8(3))==delta_scattering(10000,-10000,3)
 @test_throws ArgumentError delta_pole(true,1)
 @test_throws ArgumentError delta_pole(0,0)
 @test delta_scattering(1,0,1).greenCorrection==[0,0,8]
 @test delta_pole(0,1)===nothing
end
