using Test
include("../julia/finite_filtration.jl")
using .FiniteFiltration
seq(s)=parse.(Int,split(s,','))
mat(s)=seq.(split(s,';'))
pairs(v)=[v[i:i+1] for i in 1:2:length(v)]
fixture(n)=readlines(joinpath(@__DIR__,"fixtures",n))
@testset "Finite process oracles" begin
    lines=fixture("finite-filtration.tsv");@test length(lines)==70
    for line in lines
        w,p,x,t,f,m,y,e=split(line,'\t');W=seq(w);P=mat(p);X=mat(x);T=seq(t);F=Bool.(seq(f));M=m=="-" ? [] : pairs.(mat(m));Y=mat(y);E=pairs(seq(e))
        @test finite_filtration_certificate(W,P,X,T)==(refining=F[1],adapted=F[2],martingale=F[3],stoppingTime=F[4],nextMeans=M,stopped=Y,stoppedAdapted=F[5],stoppedMartingale=F[6],initialExpectation=E[1],terminalExpectation=E[2],stoppedExpectation=E[3])
        if length(P)>1;@test finite_conditional_mean_exact(W,X[2],P[1])==M[1];end
    end
end
@testset "350-digit distribution references" begin
    lines=fixture("standard-distributions.tsv");@test length(lines)==136
    for line in lines
        k,a,b,y...=split(line,'\t');a=parse(Float64,a);want=map(v->v=="-" ? nothing : parse(Float64,v),y)
        got=k=="Q" ? [exponential_quantile_reference(a,parse(Float64,b))] : collect(values(k=="E" ? exponential_distribution_reference(a,parse(Float64,b)) : geometric_distribution_reference(a,parse(Int,b))))
        for (i,(v,w)) in enumerate(zip(got,want))
            if w===nothing;@test v===nothing
            else;@test abs(v-w)<=max(k!="Q"&&i in (4,5) ? 1e-13 : nextfloat(0.0),abs(w)*5e-12);end
        end
    end
end
@testset "Range, shape, normalized Julia values" begin
    w=[1,1];p=[[0,0],[0,1]];x=[[0,0],[-1,1]]
    @test finite_conditional_mean_exact([1,2],[1,0],[0,0])==[[1,3],[1,3]]
    c=finite_filtration_certificate(w,p,x,[1,1]);@test c.martingale&&c.stoppingTime&&c.stoppedMartingale;@test c.stoppedExpectation==[0,1]
    @test !finite_filtration_certificate(w,p,x,[0,1]).stoppingTime
    for W in [[],[0,1],[-1,1],Any[1,true],Any[1,1.2],[1,10^6+1],fill(1,129),UInt64[1,typemax(UInt64)]]
        @test_throws ArgumentError finite_filtration_certificate(W,p,x,[1,1])
    end
    for P in [[],[[0,0],[0,2]],[[0,0],Any[0,true]],fill([0,0],33)]
        @test_throws ArgumentError finite_filtration_certificate(w,P,x,[1,1])
    end
    for X in [[[0,0],[0,1.2]],[[0,0],[0,10^6+1]],[[0,0],[1]],[[0,0],Any[0,true]]]
        @test_throws ArgumentError finite_filtration_certificate(w,p,X,[1,1])
    end
    for T in [[0,2],[1,-1],Any[false,1],[0,0.5]]
        @test_throws ArgumentError finite_filtration_certificate(w,p,x,T)
    end
    for r in Any[0,-1,1e-110,1e101,Inf,NaN,true]
        @test_throws ArgumentError exponential_distribution_reference(r,0)
    end
    for a in Any[1e-110,1e101,Inf,true,big"1e-400"]
        @test_throws ArgumentError exponential_distribution_reference(1,a)
    end
    for u in Any[-1,1,1.1,1e-110,true,big"0.999999999999999999999999999"]
        @test_throws ArgumentError exponential_quantile_reference(1,u)
    end
    for a in Any[0,1.1,1e-110,true]
        @test_throws ArgumentError geometric_distribution_reference(a,0)
    end
    for k in Any[-1,10^6+1,0.5,true,typemax(UInt64)]
        @test_throws ArgumentError geometric_distribution_reference(0.5,k)
    end
    @test exponential_distribution_reference(1e100,8e-98).survival==0
    @test exponential_distribution_reference(1e100,8e-98).pdf>0
    @test geometric_distribution_reference(1e-100,0).cdf>0
    @test finite_conditional_mean_exact(UInt8[250,250],Int8[120,-120],UInt8[0,0])==[[0,1],[0,1]]
    @test finite_filtration_certificate(UInt8[1,1],[[UInt8(0),UInt8(0)],[UInt8(0),UInt8(1)]],[Int8[0,0],Int8[-1,1]],UInt8[1,1]).stoppedMartingale
end
