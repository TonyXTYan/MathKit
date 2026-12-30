using Test
include("../julia/cp1_line_bundle.jl")
using .CP1LineBundle
ints(s)=parse.(Int64,split(s,","))
localkeys=(:metric,:connection,:curvature,:capFlux,:complementFlux)
ovkeys=(:point,:derivative,:jacobianDet,:metric,:connection,:pulledConnection,:gaugeDifference,:curvature)
@testset "Exact CP1 and clutching fixtures" begin
 lines=readlines(joinpath(@__DIR__,"fixtures","cp1-line-bundle.txt"));@test length(lines)==248
 for line in lines
    a=split(line,"|")
    if a[1]=="C"
        r=cp1_chart_certificate(ints(a[2])...);@test [reduce(vcat,[getproperty(r,k) for k in localkeys])...,r.chernNumber,r.gaussianCurvature]==ints(a[3])
        @test a[4]=="-" ? r.overlap===nothing : reduce(vcat,[getproperty(r.overlap,k) for k in ovkeys])==ints(a[4])
    elseif a[1]=="W"
        r=cp1_clutching_certificate(ints(a[2])...);@test r.phases==ints(a[3]);@test r.increments==ints(a[4]);@test [r.denominator,r.degree]==ints(a[5])
    else
        error("unknown fixture")
    end
 end
end
@testset "Guards and orientation" begin
 for a in [(9,0,1,1),(0,-9,1,1),(0,0,0,1),(0,0,9,1),(0,0,1,5),(true,0,1,0),(0,0,0.5,0),(0,0,1,NaN),(typemin(Int64),0,1,0),(0,0,typemax(UInt64),0)]
    @test_throws ArgumentError cp1_chart_certificate(a...)
 end
 for a in [(5,16,1),(1,2,1),(1,33,1),(1,16,0),(1,16,2),(2,4,1),(-2,4,-1),(4,7,1),(0,3,true),(0,3.5,1),(typemin(Int8),3,1),(0,typemax(UInt64),1)]
    @test_throws ArgumentError cp1_clutching_certificate(a...)
 end
 @test cp1_chart_certificate(Int8(-8),UInt8(8),UInt8(8),Int8(-4))==cp1_chart_certificate(-8,8,8,-4)
 @test cp1_clutching_certificate(Int8(-4),UInt8(16),Int8(-1))==cp1_clutching_certificate(-4,16,-1)
 r=cp1_chart_certificate(0,0,1,-4);@test r.overlap===nothing;@test r.metric==[1,1];@test r.capFlux==[0,1];@test r.complementFlux==[-4,1]
 for k in -4:4
    a=cp1_chart_certificate(1,0,1,k);c=cp1_clutching_certificate(k,9,1);r=cp1_clutching_certificate(k,9,-1)
    @test a.chernNumber==c.degree;@test r.degree==-c.degree;@test all(==(k),c.increments)
 end
end
