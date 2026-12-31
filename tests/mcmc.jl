using Test
include("../julia/mcmc.jl")
using .FiniteMcmc
const rows=[split(l,'\t') for p in sort(filter(x->startswith(basename(x),"mcmc-fixtures-"),readdir(@__DIR__;join=true))) for l in eachline(p) if !startswith(l,"#")]
ns(s)=s=="-" ? Float64[] : [x=="null" ? nothing : parse(Float64,x) for x in split(s,',')]
ints(s)=s=="-" ? Int[] : parse.(Int,split(s,','))
mat(s)=[ns(r) for r in split(s,';')]
imat(s)=[ints(r) for r in split(s,';')]
at(s)=parse(Int,s)
function near(x,y,rel=false)
    @test y===nothing ? x===nothing : x!==nothing && abs(x-y)<=2e-11*(rel ? max(1e-300,abs(y)) : max(1,abs(y)))
end
function cmp(a,b)
    @test length(a)==length(b)
    for (x,y) in zip(a,b);near(x,y);end
end
function matrix(a,b)
    @test length(a)==length(b)
    for (x,y) in zip(a,b);cmp(x,y);end
end
function grid(a,b,n)
    @test length(a)==length(b)
    for (x,y) in zip(a,b);@test x==y||(n>0&&abs(x-y)<=1);end
end
function grids(a,b,n)
    @test length(a)==length(b)
    for (x,y) in zip(a,b);grid(x,y,n);end
end
function cls(a,b,n)
    c=[Int(a.irreducible),a.period===nothing ? -1 : a.period,a.aperiodic===nothing ? -1 : Int(a.aperiodic)]
    @test c==b||n>0
end
@testset "285 independent exact MCMC fixtures" begin
    @test length(rows)==285
    for z in rows
        t=z[1];a=z[2:end]
        if t=="M"
            r=mh_kernel(ns(a[1]),mat(a[2]));cmp(r.target,ns(a[3]));matrix(r.proposal,mat(a[4]));matrix(r.kernel,mat(a[5]));matrix(r.acceptance,mat(a[6]));grids(r.proposalGridCounts,imat(a[7]),r.nearProposalGridBoundaries);grids(r.acceptGridCounts,imat(a[8]),r.nearAcceptanceGridBoundaries);matrix(r.gridKernel,mat(a[9]));cls(r.idealClass,ints(a[10]),r.nearBalancePairs);cls(r.gridClass,ints(a[11]),r.nearProposalGridBoundaries+r.nearAcceptanceGridBoundaries)
        elseif t=="H"
            r=mh_sample(ns(a[1]),mat(a[2]),at.(a[3:5])...);@test r.states==ints(a[6]);@test r.proposals==ints(a[7]);@test r.accepted==ints(a[8]);@test [r.acceptCount,r.moveCount,r.seed]==at.(a[9:11])
        elseif t=="G"
            r=gibbs_kernel(mat(a[1]));cmp(r.target,ns(a[2]));matrix(r.kernel,mat(a[3]));matrix(r.gridKernel,mat(a[4]));cls(r.idealClass,ints(a[5]),0);cls(r.gridClass,ints(a[6]),r.nearConditionalGridBoundaries)
            for (x,s) in [(r.conditionalYGridCounts,a[7]),(r.conditionalXGridCounts,a[8])]
                y=split(s,';');@test length(x)==length(y)
                for (u,v) in zip(x,y);if v=="-";@test u===nothing;else;grid(u,ints(v),r.nearConditionalGridBoundaries);end;end
            end
        elseif t=="T"
            r=gibbs_sample(mat(a[1]),at.(a[2:4])...);@test r.states==ints(a[5]);@test r.updates==ints(a[6]);@test [r.moveCount,r.seed]==at.(a[7:8])
        elseif t=="R"
            r=rejection_reference(ns(a[1]),ns(a[2]));cmp(r.target,ns(a[6]));cmp(r.proposal,ns(a[7]));near(r.envelope,parse(Float64,a[8]),true);cmp(r.acceptance,ns(a[9]));grid(r.proposalGridCounts,ints(a[10]),r.nearProposalGridBoundaries);grid(r.acceptGridCounts,ints(a[11]),r.nearAcceptanceGridBoundaries);near(r.gridAcceptance,parse(Float64,a[12]))
            q=rejection_samples(ns(a[1]),ns(a[2]),at.(a[3:5])...);@test q.complete==(a[13]=="1");@test q.values==ints(a[14]);@test [q.seed,q.attempts,q.acceptedBeforeExhaustion]==at.(a[15:17])
        elseif t=="X"
            r=exact_kernel_certificate(ints(a[1]),imat(a[2]),at(a[3]));@test [r.detailedBalance,r.invariant,r.maxBalanceNumerator,r.maxInvarianceNumerator]==at.(a[4:7])
        elseif t=="A"
            @test collect(exact_mh_acceptance(ints(a[1]),imat(a[2]),at(a[3]),at(a[4])))==at.(a[5:6])
        elseif t=="D"
            r=mcmc_diagnostics(ns(a[1]),at.(a[2:4])...);@test r.count==at(a[5]);near(r.mean,parse(Float64,a[6]),true);near(r.variance,parse(Float64,a[7]),true);cmp(r.autocorrelation,ns(a[8]));cmp([r.tau,r.ess],ns(a[9]));@test [r.usedLags,r.windowExhausted,r.negativeCorrelation,r.constant]==at.(a[10:13])
        else
            error("fixture type")
        end
    end
end
@testset "adversarial and typed replay" begin
    q=[[0,1],[1,0]];r=mh_kernel([1,2.0^-399],q);@test r.kernel[1][2]>0&&r.gridKernel[1][2]==0&&r.idealClass.irreducible&&!r.gridClass.irreducible
    h=mh_kernel([1,nextfloat(1.)],q);@test h.kernel[2][2]>0&&h.gridKernel[2][2]==0&&h.idealClass.period==1&&h.gridClass.period==2&&h.lostHolds>0&&h.nearBalancePairs>0&&h.lostRejectionBins>0
    @test mh_kernel([4,6],[[3,2],[0,1]]).kernel==[[1.,0.],[0.,1.]]
    @test_throws ArgumentError mh_kernel([1,2.0^-401],q)
    @test_throws ArgumentError mh_sample([1,0],q,1,42,1)
    w=UInt8[1,2,3];Q=[Int8[1,2,3],Int8[3,1,2],Int8[1,1,1]]
    a=mh_sample(w,Q,UInt8(0),UInt8(42),Int8(30));b=mh_sample(w,Q,0,42,10);c=mh_sample(w,Q,last(b.states),b.seed,20);@test [b.states;c.states[2:end]]==a.states;@test [b.proposals;c.proposals]==a.proposals;@test c.seed==a.seed
    W=[[1,2],[3,4]];a=gibbs_sample(W,0,42,30);b=gibbs_sample(W,0,42,10);c=gibbs_sample(W,last(b.states),b.seed,20);@test [b.states;c.states[2:end]]==a.states;@test [b.updates;c.updates]==a.updates;@test c.seed==a.seed
    f=rejection_samples([1,1],[1,1],42,4,2);@test !f.complete&&isempty(f.values)&&f.seed==42&&f.attempts==2&&f.acceptedBeforeExhaustion==2
    @test_throws ArgumentError rejection_reference([1,1],[1,0])
    c=exact_kernel_certificate([1,1,1],[[0,4,0],[0,0,4],[4,0,0]],4);@test c.invariant&&!c.detailedBalance
    @test_throws ArgumentError exact_kernel_certificate([1,1],[[2,3],[2,2]],4)
    @test_throws ArgumentError exact_mh_acceptance([0,1],[[1,1],[1,1]],0,1)
    @test_throws ArgumentError mh_sample([1],[[1]],typemin(Int64),42,1)
    @test_throws ArgumentError mh_sample([1],[[1]],0,typemax(UInt64),1)
    @test_throws ArgumentError mh_sample([1],[[1]],0,42,true)
    @test_throws ArgumentError mh_kernel([true],[[1]])
    d=mcmc_diagnostics([0,1,0,1,0,1],0,4);@test d.ess==6&&d.negativeCorrelation&&!d.windowExhausted
    @test mcmc_diagnostics([.1,.1,.1],0,2).ess===nothing
    @test_throws ArgumentError mcmc_diagnostics([1,2],0,2)
end
