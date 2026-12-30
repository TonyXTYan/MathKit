using Test
include("../julia/gaussian_wick.jl")
using .GaussianWick
ints(s)=s=="-" ? Int64[] : parse.(Int64,split(s,","))
rows(s,n)=[collect(x) for x in Iterators.partition(ints(s),n)]
@testset "Exact Wick and Gaussian fixtures" begin
 lines=readlines(joinpath(@__DIR__,"fixtures","gaussian-wick.txt"));@test length(lines)==195
 for line in lines
    a=split(line,"|")
    if a[1]=="W"
        r=formal_wick_certificate(rows(a[3],parse(Int,a[2])),ints(a[4]))
        @test [r.momentNumerator,r.pairingCount]==ints(a[5]);@test r.branches==rows(a[6],5)
    elseif a[1]=="G"
        q=ints(a[3]);r=gaussian_chain_certificate(parse(Int,a[2]),q,ints(a[4]))
        @test r.continuants==ints(a[5]);@test r.precision==rows(a[6],length(q));@test r.inverseNumerators==rows(a[7],length(q))
        @test [r.determinant,r.twiceAction,r.normalizationSquared...,r.momentNumerator,r.pairingCount,r.momentDenominator]==ints(a[8]);@test r.branches==rows(a[9],5)
    else
        error("unknown fixture")
    end
 end
end
@testset "Guards" begin
 for (c,l) in [([],[]),([[1,0]],[]),([[1,2],[1,1]],[]),([[9]],[0]),([[true]],[]),([[1]],[1]),([[1]],[0.5]),([[1]],fill(0,11)),([[typemin(Int64)]],[]),([[1]],[typemax(UInt64)])]
    @test_throws ArgumentError formal_wick_certificate(c,l)
 end
 for a in [(-1,[1],[]),(5,[1],[]),(0,[],[]),(0,fill(0,9),[]),(0,[9],[]),(0,[true],[]),(0,[1],[1]),(0,[1],fill(0,5)),(0,[1],[false]),(0,[typemax(UInt64)],[]),(typemin(Int8),[1],[])]
    @test_throws ArgumentError gaussian_chain_certificate(a...)
 end
 @test gaussian_chain_certificate(UInt8(4),Any[Int8(-8),UInt8(8)],Any[UInt8(0),Int8(1)])==gaussian_chain_certificate(4,[-8,8],[0,1])
 @test_throws ArgumentError gaussian_chain_certificate(0,(true,1),[])
 @test_throws ArgumentError formal_wick_certificate(((true,0),(0,1)),[])
 @test formal_wick_certificate([[Int8(-8)]],fill(UInt8(0),10))==formal_wick_certificate([[-8]],fill(0,10))
 r=formal_wick_certificate([[-8]],fill(0,10));@test (r.pairingCount,r.momentNumerator)==(945,-945*8^5)
 g=gaussian_chain_certificate(0,[1],[0,0]);@test (g.twiceAction,g.momentNumerator,g.momentDenominator)==(2,1,2)
end
