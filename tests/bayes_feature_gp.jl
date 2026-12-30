using Test
include("../julia/bayes_feature_gp.jl")
using .BayesFeatureGP
seq(s)=parse.(Int,split(s,','))
mat(s)=seq.(split(s,';'))
flat(x)=x===nothing ? "-" : x isa AbstractVector ? join(flat.(x),",") : string(x)
fixture(n)=readlines(joinpath(@__DIR__,"fixtures",n))
@testset "Exact finite Bayes and predictive" begin
    A=fixture("finite-bayes.tsv");B=fixture("beta-binomial.tsv");@test length(A)==66;@test length(B)==72
    for l in A
        p,q,w...=split(l,'\t');g=finite_bayes_exact(seq(p),seq(q));@test flat.(collect(values(g)))==w
    end
    for l in B
        p,w...=split(l,'\t');g=beta_binomial_exact(seq(p)...);@test flat.(collect(values(g)))==w
    end
end
@testset "Exact SPD and feature Gaussian" begin
    S=fixture("spd-conditioning.tsv");G=fixture("feature-gp.tsv");@test length(S)==59;@test length(G)==60
    for l in S
        a,b,w...=split(l,'\t');g=exact_spd_conditioning_solve(mat(a),seq(b));@test flat.(collect(values(g)))==w
    end
    for l in G
        x,u,y,n,w...=split(l,'\t');g=exact_feature_gaussian(mat(x),mat(u),seq(y),parse(Int,n));@test flat.(collect(values(g)))==w
    end
end
@testset "Domain, SPD and normalized Julia scalar guards" begin
    @test finite_bayes_exact([1,0],[0,10000])==(evidence=[0,1],prior=[[1,1],[0,1]],posterior=nothing)
    @test beta_binomial_exact(1,1,1,1,2)==(posterior=[2,1],countEvidence=[1,2],mean=[2,3],variance=[1,18],predictive=[[1,6],[1,3],[1,2]])
    g=exact_feature_gaussian([[1]],[[1],[0],[-1]],[2],1);@test g.posteriorMean==[[1,1],[0,1],[-1,1]]
    @test g.posteriorCovariance==[[[1,2],[0,1],[-1,2]],[[0,1],[0,1],[0,1]],[[-1,2],[0,1],[1,2]]]
    for (p,l) in Any[([],[]),([0],[1]),([1],[1,2]),([1],[10001]),([true],[1]),([1],[false]),([1.5],[1]),(fill(1,129),fill(1,129)),(UInt64[typemax(UInt64)],[1])]
        @test_throws ArgumentError finite_bayes_exact(p,l)
    end
    for a in Any[[0,1,1,1,1],[1,17,1,1,1],[1,1,17,1,1],[1,1,1,2,1],[1,1,1,1,17],Any[true,1,1,1,1]]
        @test_throws ArgumentError beta_binomial_exact(a...)
    end
    for H in Any[[],[[0]],[[1,1],[1,1]],[[1,2],[2,1]],[[1,2],[3,1]],[[4097]],[[true]],[[1,2],[3]],[[typemax(UInt64)]]]
        @test_throws ArgumentError exact_spd_conditioning_solve(H,fill(1,length(H)))
    end
    large=[[4001,7,11,13,17,19],[7,4013,23,29,31,37],[11,23,4021,41,43,47],[13,29,41,4027,53,59],[17,31,43,53,4049,61],[19,37,47,59,61,4051]]
    @test_throws ArgumentError exact_spd_conditioning_solve(large,fill(1,6))
    for a in Any[([],[[1]],[1],1),([[1]],[[]],[1],1),([[1]],[[1]],[1],0),([[1]],[[1]],[1],65),([[9]],[[1]],[1],1),([[1]],[[true]],[1],1),([[1]],[[1]],[65],1),([[1]],[[1]],[],1),([[1,2,3,4,5]],[[1]],[1],1),([[1]],[[1]],[1],true)]
        @test_throws ArgumentError exact_feature_gaussian(a...)
    end
    @test finite_bayes_exact(UInt8[250,250],UInt8[250,250]).evidence==[1,40]
    @test beta_binomial_exact(UInt8(16),UInt8(16),UInt8(16),UInt8(8),UInt8(16))==beta_binomial_exact(16,16,16,8,16)
    @test exact_spd_conditioning_solve([UInt8[250,1],UInt8[1,250]],Int8[120,-120]).solution==[[40,83],[-40,83]]
    @test exact_feature_gaussian([Int8[8,8],Int8[-8,-8]],[UInt8[8,8]],Int8[64,-64],UInt8(1))==exact_feature_gaussian([[8,8],[-8,-8]],[[8,8]],[64,-64],1)
end
