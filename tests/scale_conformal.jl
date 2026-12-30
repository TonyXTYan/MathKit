using Test
include("../julia/scale_conformal.jl")
using .ScaleConformal
ints(s)=parse.(Int64,split(s,","))
rows(s,n)=[collect(x) for x in Iterators.partition(ints(s),n)]
@testset "Exact scale and conformal fixtures" begin
 lines=readlines(joinpath(@__DIR__,"fixtures","scale-conformal.txt"));@test length(lines)==264
 for line in lines
    a=split(line,"|")
    if a[1]=="R"
        r=ising_decimation_certificate(ints(a[2])...);@test r.rows==rows(a[3],10);@test r.fixedPoints==rows(a[4],4)
    elseif a[1]=="C"
        r=projective_cross_ratio_certificate(ints(a[2]),rows(a[3],2));@test r.transformed==rows(a[4],2)
        @test [r.determinant,r.wedgeProducts...,r.transformedWedges...,r.ratio...,r.transformedRatio...]==ints(a[5])
    elseif a[1]=="T"
        r=two_point_weight_certificate(ints(a[2]),rows(a[3],2)...);@test r.transformed==rows(a[4],2)
        @test [r.determinant,r.correlator...,r.transformedCorrelator...,r.derivatives[1]...,r.derivatives[2]...,r.weighted...]==ints(a[5])
    else
        error("unknown fixture")
    end
 end
end
@testset "Guards" begin
 for a in [(1,0,0),(1,9,0),(9,8,0),(-9,8,0),(1,1,4),(1,1,-1),(true,1,0),(1,1,0.5),(typemin(Int64),1,0),(1,typemax(UInt64),0)]
    @test_throws ArgumentError ising_decimation_certificate(a...)
 end
 p=[[1,0],[0,1],[1,1],[2,1]];m=[1,0,0,1]
 for (a,b) in [([1,2,2,4],p),(m,[[0,0],p[2:end]...]),(m,[[1,0],[2,0],p[3:end]...]),(m,p[2:end]),([5,0,0,1],p),(m,[(true,1),p[2:end]...])]
    @test_throws ArgumentError projective_cross_ratio_certificate(a,b)
 end
 for a in [(m,[1,0],[1,1]),([0,1,1,0],[0,1],[1,1]),(m,[1,1],[2,2]),([1,1,1,1],[1,1],[2,1]),(m,[0,0],[1,1]),((true,0,0,1),[1,1],[2,1])]
    @test_throws ArgumentError two_point_weight_certificate(a...)
 end
 @test ising_decimation_certificate(Int8(-8),UInt8(8),UInt8(3))==ising_decimation_certificate(-8,8,3)
 @test two_point_weight_certificate((Int8(-1),UInt8(0),Int8(0),UInt8(1)),(UInt8(1),Int8(1)),(Int8(-1),UInt8(1)))==two_point_weight_certificate([-1,0,0,1],[1,1],[-1,1])
 @test projective_cross_ratio_certificate([0,1,1,0],p).transformed[2]==[1,0]
 neg=ising_decimation_certificate(-1,2,3);@test (neg.rows[2][2],neg.rows[4][9],neg.rows[4][10])==(1,-8,128)
end
