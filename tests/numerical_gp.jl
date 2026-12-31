using Test
include("../julia/numerical_gp.jl")
using .NumericalGP
const rows=[split(l,'\t') for f in sort(filter(x->startswith(basename(x),"numerical-gp-"),readdir(joinpath(@__DIR__,"fixtures");join=true))) for l in eachline(f) if !startswith(l,"#")]
vec(s)=Float64.(parse.(BigFloat,split(s,',')))
mat(s)=[vec(r) for r in split(s,';')]
function near(x,y,s=1.,tol=3e-8)
    @test isfinite(x)&&abs(x/s-y/s)<=tol*max(1,abs(y/s))
end
function kn(x,y)
    @test y==0 ? x==0 : abs(x-y)<=max(8*nextfloat(0.),2e-11*abs(y))
end
function cmp(a,b,s,tol)
    @test length(a)==length(b)
    for (x,y) in zip(a,b);near(x,y,s,tol);end
end
@testset "285 independent 100 digit GP fixtures" begin
    @test length(rows)==285;accepted=refused=0
    for z in rows
        t=z[1];a=z[2:end];kind=a[1];l=parse(Float64,a[2]);v=parse(Float64,a[3]);s=sqrt(v)
        if t=="K"
            r=covariance_kernel(mat(a[4]),mat(a[5]),kind,l,v)
            for (p,q) in zip(r,mat(a[6])),(x,y) in zip(p,q);kn(x,y);end
        elseif t in ("C","G")
            train=mat(a[5]);y=vec(a[6]);r=gaussian_process_condition(train,y,mat(a[7]),kind,l,v,parse(Float64,a[4]))
            if t=="G";@test !r.resolved;refused+=1;continue;end
            @test r.resolved;accepted+=1;tol=max(3e-8,2e-12*maximum(abs,y)/s);cmp(r.mean,vec(a[8]),s,tol);q=mat(a[9])
            for (i,z) in enumerate(q);cmp(r.latentCovariance[i],z,v,2e-10);@test z[i]>0 ? abs(r.latentVariance[i]/z[i]-1)<=2e-5 : r.latentVariance[i]==0;end
            cmp(r.observationVariance,vec(a[10]),v,2e-10);near(r.logMarginalLikelihood,parse(Float64,a[11]),1.,2e-7)
            @test r.minPivotRelative>0&&max(r.reconstructionResidual,r.solveResidual)<=64*length(train)*eps()&&max(r.conditionIndicator,r.meanSensitivity,r.likelihoodSensitivity,r.varianceSensitivity)<=1e-3
        elseif t=="P"
            r=gaussian_prior_draw(mat(a[4]),kind,l,v,vec(a[5]));@test r.resolved;cmp(r.draw,vec(a[6]),s,3e-8)
        elseif t=="S"
            r=gaussian_posterior_draw(mat(a[5]),vec(a[6]),mat(a[7]),kind,l,v,parse(Float64,a[4]),vec(a[8]));@test r.resolved;cmp(r.draw,vec(a[9]),s,3e-8)
        else;error(t);end
    end
    @test accepted>100&&refused>=15
end
@testset "conditioning, physical tails, singular draws and typed guards" begin
    for y in (1.,1e6);@test !gaussian_process_condition([[0],[0]],[y,-y],[[1]],"rbf",1,1,2.0^-40).resolved;end
    r=gaussian_process_condition([[0],[0]],[1e6,-1e6],[[1]],"rbf",1,1,1e-4);@test r.resolved&&abs(r.mean[1])<1e-5
    for (k,d) in (("rbf",40),("matern12",800));kn(covariance_kernel([[0]],[[d]],k,1,1e100)[1][1],3.667874584177687e-248);@test !gaussian_process_condition([[0]],[1],[[d]],k,1,1e100,1e99).resolved;end
    @test !gaussian_prior_draw([[0],[0]],"rbf",1,1,[0,1]).resolved
    @test !gaussian_posterior_draw([[0]],[1],[[0],[0]],"rbf",1,1,.1,[0,1]).resolved
    r=gaussian_process_condition([UInt8[0]],UInt8[0],[Int8[0]],"linear",1,1,1);@test r.resolved&&r.mean==[0]&&r.latentVariance==[0]&&r.observationVariance==[1]
    @test !gaussian_prior_draw([[0]],"linear",1,1,[0]).resolved
    @test_throws ArgumentError covariance_kernel([[0]],[[0,1]],"rbf",1,1)
    @test_throws ArgumentError covariance_kernel([[2.0^-201]],[[1]],"linear",1,1)
    @test_throws ArgumentError gaussian_process_condition([[0]],[1],[[0]],"rbf",1,1,0)
    @test_throws ArgumentError gaussian_process_condition([[0]],[1],[[0]],"rbf",1,1,2.0^-41)
    @test_throws ArgumentError gaussian_process_condition([[0]],[2.0^-201],[[0]],"rbf",1,1,1)
    @test_throws ArgumentError gaussian_process_condition([[true]],[1],[[0]],"rbf",1,1,1)
    @test_throws ArgumentError gaussian_process_condition([[typemin(Int64)]],[1],[[0]],"rbf",1,1,1)
    @test_throws ArgumentError covariance_kernel([[0]],[[typemax(UInt64)]],"rbf",1,1)
    @test_throws ArgumentError gaussian_posterior_draw([[0],[0]],[1,-1],[[1]],"rbf",1,1,2.0^-40,[])
    @test_throws ArgumentError gaussian_prior_draw([[0]],"rbf",1,1,[Inf])
end
