using Test
include("../julia/ou_sde.jl")
using .OuSde
num(s)=parse(Float64,s)
int(s)=parse(Int,s)
ns(s)=[x=="null" ? nothing : num(x) for x in split(s,',')]
function near(a,b,rel=false)
    if b===nothing;@test a===nothing
    else;@test a!==nothing&&abs(a-b)<=2e-11*(rel ? max(1e-300,abs(b)) : max(1,abs(b)));end
end
function cmp(a,b,rel=false)
    @test length(a)==length(b)
    for (x,y) in zip(a,b);near(x,y,rel);end
end
co(a)=[getproperty(a,k) for k in (:h,:decay,:relaxation,:c,:v,:s,:integralVariance,:covariance,:conditionalVariance)]
fb(r)=[r.fine.increments,r.fine.path,[r.fine.quadraticVariation],r.coarse.increments,r.coarse.path,[r.coarse.quadraticVariation]]
fp(r)=[fb(r.brownian)...,r.fine.integrals,r.fine.exact,r.fine.euler,r.coarse.integrals,r.coarse.exact,r.coarse.euler]
function allrefs(a,b)
    @test length(a)==length(b)
    for (x,y) in zip(a,b);cmp(x,ns(y));end
end
@testset "160 high precision OU references" begin
for i=1:5,line in eachline(joinpath(@__DIR__,"ou-reference-fixtures-$i.tsv"))
    startswith(line,"#")&&continue;a=split(line,'\t');t=a[1]
    if t=="C";cmp(co(ou_coefficients(num(a[2]),num(a[3]))),ns(a[4]),true)
    elseif t=="M";r=ou_moments(num.(a[2:6])...);near(r.mean,num(a[7]));near(r.variance,num(a[8]),true)
    elseif t=="S";r=ou_coupled_step(num.(a[2:8])...);e=ns(a[9]);near(r.dw,e[1],true);near(r.integral,e[2],true);near(r.exact,e[3],0<abs(e[3])<1e-6);near(r.euler,e[4])
    elseif t=="B";allrefs(fb(brownian_trace(ns(a[2]),num(a[3]),int(a[4]))),a[5:end])
    elseif t=="R";r=seeded_brownian(int(a[2]),int(a[3]),num(a[4]),int(a[5]));@test r.seed==int(a[6]);cmp(r.normals,ns(a[7]));allrefs(fb(r),a[8:end])
    elseif t=="P";r=coupled_ou_path(num.(a[2:6])...,ns(a[8]),ns(a[9]),int(a[7]));allrefs(fp(r),a[10:end])
    elseif t=="T";r=seeded_ou_path(num.(a[2:6])...,int.(a[7:9])...);@test r.seed==int(a[10]);cmp(r.normals,ns(a[11]));cmp(r.bridges,ns(a[12]));allrefs(fp(r),a[13:end])
    elseif t=="E"
        r=ou_ensemble(num.(a[2:6])...,int(a[7]),int(a[8]),int.(split(a[9],',')),int(a[10]));@test r.seed==int(a[11]);cmp([r.exactMean,r.exactVariance,r.sampleMean,r.sampleVariance,r.sampleMeanSe],ns(a[12]));e=ns(a[13])
        for (j,l) in enumerate(r.levels),(i,k) in enumerate((:block,:dt,:strongRmse,:meanError,:weakSe,:rmseSe))
            v=e[6*(j-1)+i];x=getproperty(l,k)
            if k==:rmseSe&&v===nothing&&l.strongRmse<2e-13&&x!==nothing;@test x<2e-13;else;near(x,v);end
        end
    elseif t=="G";r=gbm_drift_conversion(num(a[2]),num(a[3]),a[4]);cmp([r.itoDrift,r.stratonovichDrift,r.correction],ns(a[5]),true)
    else;error("unknown fixture");end
end
end
@testset "coupling centered stats replay and strict guards" begin
    a=ou_coefficients(2.0^-40,2.0^-20);@test a.s>0&&a.conditionalVariance>0;s=ou_coupled_step(0,2.0^-40,0,1,2.0^-20,0,1);@test s.dw==0;@test s.integral>0;near(s.exact,s.integral,true)
    b=seeded_brownian(UInt32(42),UInt8(16),1/16,Int8(4));p=seeded_brownian(42,8,1/16,2);q=seeded_brownian(p.seed,8,1/16,2);@test b.fine.path[end]==b.coarse.path[end];@test vcat(p.normals,q.normals)==b.normals;@test q.seed==b.seed
    r=seeded_ou_path(1,2,3,.5,1/16,42,16,4);p=seeded_ou_path(1,2,3,.5,1/16,42,8,2);q=seeded_ou_path(p.exactFinal,2,3,.5,1/16,p.seed,8,2);@test vcat(p.normals,q.normals)==r.normals;@test vcat(p.bridges,q.bridges)==r.bridges;@test q.seed==r.seed;@test q.exactFinal==r.exactFinal;near(r.coarseExactFinal,r.exactFinal)
    large=seeded_ou_path(1e6,0,0,1000,1,1000,1,1);@test large.exactFinal>1e6;next=seeded_ou_path(large.exactFinal,0,0,1000,1,large.seed,1,1);whole=seeded_ou_path(1e6,0,0,1000,1,1000,2,1);@test next.exactFinal==whole.exactFinal;@test next.seed==whole.seed
    near(ou_ensemble(1e6,0,0,1e-10,1,42,1,[1],32).sampleVariance,1.1790152152910665e-20,true)
    for (sig,e) in ((1e-10,2.9822551779098574e-11),(1e-11,2.3464258260496857e-11));near(ou_ensemble(1e6,1,0,sig,1,153,2,[2],16).levels[1].rmseSe,e,true);end
    for (x,n) in ((.1,3),(nextfloat(1e6),5),(1e99,3));@test ou_ensemble(x,0,0,0,0,42,1,[1],n).sampleMean==x;end
    z=ou_ensemble(2,0,3,0,0,42,4,[1,4],2);@test z.sampleVariance==0;@test z.levels[1].strongRmse==0;@test z.levels[1].rmseSe===nothing
    @test_throws ArgumentError ou_coefficients(-1,1)
    @test_throws ArgumentError ou_coefficients(1,2.0^-21)
    @test_throws ArgumentError ou_coefficients(2.0^-41,1)
    @test_throws ArgumentError ou_coefficients(64,2)
    @test_throws ArgumentError ou_coupled_step(0,1,0,1,.1,NaN,1)
    @test_throws ArgumentError brownian_trace([1,2,3],1,2)
    @test_throws ArgumentError coupled_ou_path(0,1,0,1,.1,[1],[1,2],1)
    @test_throws ArgumentError ou_ensemble(0,1,0,1,.01,42,64,[1],512)
    @test_throws ArgumentError ou_ensemble(0,1,0,1,.01,42,4,[1,1],1)
    @test_throws ArgumentError ou_moments(1e-200,1,0,1,1)
    @test_throws ArgumentError gbm_drift_conversion(1,1,"bad")
    for v in (true,typemin(Int),typemax(UInt),1.0)
        @test_throws ArgumentError seeded_brownian(42,v,1,1)
        @test_throws ArgumentError seeded_ou_path(0,1,0,1,.1,42,4,v)
        @test_throws ArgumentError ou_ensemble(0,1,0,1,.1,42,4,[1],v)
    end
end
