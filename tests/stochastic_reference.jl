using Test
include("../julia/stochastic_reference.jl")
using .StochasticReference
seq(s)=parse.(Int,split(s,','))
fl(s)=parse.(Float64,split(s,','))
fixture(n)=readlines(joinpath(@__DIR__,"fixtures",n))
close(a,b)=b===nothing ? a===nothing : abs(a-b)<=max(nextfloat(0.0),abs(b)*5e-12)
function checktrace(g,p,v)
    @test g.path==p
    @test [g.quadraticVariation,g.leftIntegral,g.rightIntegral,g.twiceMidpointIntegral]==v
    @test 2g.leftIntegral+g.quadraticVariation==p[end]^2
    @test g.rightIntegral-g.leftIntegral==g.quadraticVariation
end
@testset "Exact increment certificates" begin
    data=fixture("dyadic-increments.tsv");@test length(data)==72
    for l in data
        d,b,p,q,v,w=split(l,'\t');g=dyadic_increment_certificate(seq(d),parse(Int,b));checktrace(g.fine,seq(p),seq(v));checktrace(g.coarse,seq(q),seq(w));@test g.fine.path[end]==g.coarse.path[end]
    end
    g=dyadic_increment_certificate(fill(8192,4096),4096);@test g.coarse.quadraticVariation==33554432^2;@test g.fine.twiceMidpointIntegral==g.coarse.twiceMidpointIntegral
end
@testset "Paired GBM analytic references" begin
    data=fixture("paired-gbm.tsv");@test length(data)==70
    for l in data
        p,d,fe,fm,ce,cm,z=split(l,'\t');x,m,s,t,b=seq(p);g=paired_gbm_dyadic(x,m,s,t,seq(d),b);want=fl(z)
        for (a,w) in [(g.fine.euler,fl(fe)),(g.fine.milstein,fl(fm)),(g.coarse.euler,fl(ce)),(g.coarse.milstein,fl(cm))]
            @test length(a)==length(w)
            for (v,u) in zip(a,w);@test close(v,u);end
        end
        @test close(g.exactFinal,want[1]);@test [g.time,g.terminalBrownian,g.logGrowth]==want[2:end]
    end
end
@testset "Importance estimate" begin
    data=fixture("dyadic-importance.tsv");@test length(data)==77
    for l in data
        y,w,o,s,e,m,v,se=split(l,'\t');g=dyadic_importance_estimate(seq(y),seq(w))
        @test [g.ordinary,g.selfNormalized,g.effectiveSize,g.meanWeight]==[seq(o),s=="-" ? nothing : seq(s),e=="-" ? nothing : seq(e),seq(m)]
        @test close(g.sampleVariance,v=="-" ? nothing : parse(Float64,v));@test close(g.standardError,se=="-" ? nothing : parse(Float64,se))
    end
end
@testset "Input and state guards" begin
    for d in Any[[],[8193],[-8193],[true],[.5],fill(0,4097),UInt64[typemax(UInt64)]]
        @test_throws ArgumentError dyadic_increment_certificate(d,1)
    end
    for b in Any[0,3,5,1.5,true,typemax(UInt64)]
        @test_throws ArgumentError dyadic_increment_certificate([0,1,2,3],b)
    end
    for a in Any[[-1,0,0,1],[1000001,0,0,1],[1,2049,0,1],[1,0,-1,1],[1,0,2049,1],[1,0,0,0],[1,0,0,1025],Any[true,0,0,1]]
        @test_throws ArgumentError paired_gbm_dyadic(a...,[0],1)
    end
    for (m,s,t,d,b) in [(0,0,1024,fill(0,65),1),(0,2048,1,fill(8192,512),1),(0,2048,1,fill(-8192,512),1),(0,2048,1,vcat(fill(8192,256),fill(-8192,256)),256),(-2047,0,512,fill(0,128),1)]
        @test_throws ArgumentError paired_gbm_dyadic(1024,m,s,t,d,b)
    end
    for (y,w) in Any[([],[]),([0],[0,1]),([8193],[1]),([0],[-1]),([0],[8193]),([true],[1]),([0],[true]),([.5],[1]),(fill(0,129),fill(1,129)),([0],UInt64[typemax(UInt64)])]
        @test_throws ArgumentError dyadic_importance_estimate(y,w)
    end
    @test dyadic_importance_estimate([8192,8192,8191],[8192,8192,8192]).sampleVariance>0
    @test paired_gbm_dyadic(1024,0,1024,1024,[-1024,1024],2).fine.euler[2]==0
    @test dyadic_increment_certificate(Int8[120,-120],UInt8(2)).fine.quadraticVariation==28800
    @test paired_gbm_dyadic(UInt16(1024),Int8(0),UInt16(1024),UInt8(1),Int8[10,-10],UInt8(2)).terminalBrownian==0
    @test dyadic_importance_estimate(Int8[120,-120],UInt8[250,250]).ordinary==[0,1]
end
