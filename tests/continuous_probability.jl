using Test
include("../julia/continuous_probability.jl")
using .ContinuousProbability
near(x,y)=@test abs(x-y)<=max(5e-323,1e-11*abs(y))
absnear(x,y)=@test abs(x-y)<=2e-13
num(s)=parse(Float64,s)
int(s)=parse(Int,s)
@testset "continuous probability oracle" begin
for line in eachline(joinpath(@__DIR__,"continuous-probability-fixtures.tsv"))
    startswith(line,"#") && continue
    a=split(line,'\t');t=a[1]
    if t=="N"||t=="P"
        r=t=="N" ? normal_law(num(a[2])) : poisson_law(num(a[2]),int(a[3]));k=t=="N" ? 3 : 4
        near(t=="N" ? r.pdf : r.pmf,num(a[k]));near(r.cdf,num(a[k+1]));near(r.survival,num(a[k+2]))
    elseif t=="Q"
        near(normal_quantile(num(a[2])),num(a[3]));near(normal_quantile(num(a[2]),true),-num(a[3]))
    elseif t=="K"
        @test poisson_quantile(num(a[2]),num(a[3]))==int(a[4])
    elseif t=="U"
        u=open_uniform(int(a[2]));@test u.value==num(a[3]);@test u.seed==int(a[4])
    elseif t=="S"
        kind=a[2];seed=int(a[3]);n=int(a[4]);l=num(a[5]);r=continuous_samples(kind,seed,n,l)
        @test r.seed==int(a[7])
        for (x,y) in zip(r.values,num.(split(a[6],',')));absnear(x,y);end
        u=continuous_samples(kind,seed,3,l);v=continuous_samples(kind,u.seed,n-3,l)
        @test vcat(u.values,v.values)==r.values;@test v.seed==r.seed
    elseif t=="C"
        r=mean_coverage(int(a[2]),int(a[3]),int(a[4]),num(a[5]));@test r.seed==int(a[6]);@test r.hits==int(a[7])
        for (x,y) in zip((r.coverage,r.mc_se,r.bias,r.rmse,r.standard_error,r.critical,r.half_width),num.(a[8:14]));absnear(x,y);end
        for (x,y) in zip(r.estimates,num.(split(a[15],',')));absnear(x,y);end
    else
        error("unknown fixture")
    end
end
end
@testset "guards and exact open endpoints" begin
    p=exp(-.5)
    for q in (p,prevfloat(p),nextfloat(p));@test_throws ArgumentError poisson_quantile(.5,q);end
    @test poisson_quantile(.5,p-1e-10)==0
    @test poisson_quantile(.5,p+1e-10)==1
    for p in (0,1,NaN,Inf,1e-301,true);@test_throws ArgumentError normal_quantile(p);@test_throws ArgumentError poisson_quantile(1,p);end
    for l in (-1,.124,65,NaN);@test_throws ArgumentError poisson_law(l,0);end
    @test_throws ArgumentError normal_law(39)
    @test_throws ArgumentError poisson_law(1,257)
    @test_throws ArgumentError mean_coverage(0,256,4096)
    @test_throws ArgumentError continuous_samples("normal",0,0,false)
    for n in (typemin(Int),typemax(UInt),true,1.0)
        @test_throws ArgumentError poisson_law(1,n)
        @test_throws ArgumentError continuous_samples("normal",0,n)
        @test_throws ArgumentError mean_coverage(0,n,1)
    end
    @test continuous_samples("normal",UInt32(42),UInt8(0))==(values=Float64[],seed=42)
    @test poisson_law(1,Int8(127))==poisson_law(1,127)
    @test poisson_law(1,UInt8(255))==poisson_law(1,255)
    for s in (0,2^32-1)
        prev=Int(mod((BigInt(s)-1013904223)*4276115653,BigInt(2)^32));u=open_uniform(prev)
        @test u.seed==s;@test u.value==(s+.5)/2^32
    end
end
