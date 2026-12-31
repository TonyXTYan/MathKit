using Test
include("../julia/probability.jl")
using .Probability
num(t)=parse(Float64,t)
nums(t)=[x=="null" ? nothing : num(x) for x in split(t,",")]
mat(t)=[nums(r) for r in split(t,";")]
near(a,b)=isnothing(a)||isnothing(b) ? a===b : isapprox(a,b;atol=1e-12,rtol=1e-12)
vecnear(a,b)=length(a)==length(b)&&all(near(x,y) for (x,y) in zip(a,b))
@testset "Shared exact probability fixtures" begin
    for line in readlines(joinpath(@__DIR__,"probability-fixtures.tsv"))
        (isempty(line)||startswith(line,"#"))&&continue
        r=split(line,'\t');kind=r[1]
        if kind=="pmf"
            s,w=nums(r[2]),nums(r[3])
            @test vecnear(finite_pmf(s,w),nums(r[4]))
            @test vecnear(finite_cdf(s,w),nums(r[5]))
            @test vecnear(finite_moments(s,w),num.(r[6:7]))
            @test near(cdf_at(s,w,num(r[8])),num(r[9]))
            @test near(quantile(s,w,num(r[10])),num(r[11]))
        elseif kind=="sample"
            v,z=seeded_samples(nums(r[2]),nums(r[3]),parse(Int,r[4]),parse(Int,r[5]))
            @test v==nums(r[6])
            @test z==parse(Int,r[7])
        elseif kind=="bin"
            n=parse(Int,r[2]);s,p=binomial_pmf(n,num(r[3]))
            @test s==collect(0:n)
            @test vecnear(p,nums(r[4]))
        elseif kind=="chain"
            p=mat(r[2]);n=parse(Int,r[4])
            @test vecnear(markov_propagate(p,nums(r[3]),n),nums(r[5]))
            period=r[6]=="null" ? nothing : parse(Int,r[6])
            @test classify_markov(p)==(period!==nothing,period,period===nothing ? nothing : period==1)
            if r[7]=="null"
                @test_throws ArgumentError stationary_distribution(p)
            else
                q=stationary_distribution(p)
                @test vecnear(q,nums(r[7]))
                @test vecnear(markov_step(p,q),q)
            end
            @test vecnear(hitting_times(p,parse(Int,r[8])),nums(r[9]))
        elseif kind=="path"
            v,z=markov_path(mat(r[2]),parse(Int,r[3]),parse(Int,r[4]),parse(Int,r[5]))
            @test v==nums(r[6])
            @test z==parse(Int,r[7])
        elseif kind=="stats"
            @test vecnear(sample_statistics(nums(r[2])),[num(r[3]),num(r[4]),nums(r[5]*","*r[6])...])
        else
            @test false
        end
    end
end
@testset "Uncertainty, scale, rare transitions and invalid inputs" begin
    @test vecnear(finite_pmf([0,1],[1e308,1e308]),[.5,.5])
    @test vecnear(finite_moments([-1e150,1e150],[1,1]),[0,1e300])
    s,p=binomial_pmf(100,.4)
    @test vecnear(finite_moments(s,p),[40,24])
    v,z=seeded_samples([0,1],[1,3],42,20000);n,m,var,e=sample_statistics(v)
    @test sum(v)==14979
    @test z==3974182858
    @test abs(m-.75)<=5sqrt(.75*.25/n)
    @test near(e,sqrt(var/n))
    @test vecnear(markov_propagate([.8 .2;.3 .7],[1,0],100),[.6,.4])
    @test vecnear(hitting_times([1. 1e-20;0 1.],1),[1e20,0])
    @test quantile([0,1],[1,1e-16],1)==1
    @test seeded_samples([0,1],[1,0],7,0)==(Float64[],7)
    @test_throws ArgumentError finite_pmf([0,0],[1,1])
    @test_throws ArgumentError finite_pmf([1,0],[1,1])
    @test_throws ArgumentError finite_pmf([0,1],[0,0])
    @test_throws ArgumentError finite_pmf([0,1],[-1,1])
    @test_throws ArgumentError finite_pmf([0,1],[NaN,1])
    @test_throws ArgumentError finite_pmf([0,1],[nextfloat(0.0),1e308])
    @test_throws ArgumentError finite_moments([-1e308,1e308],[1,1])
    @test_throws ArgumentError quantile([1],[1],1.1)
    @test_throws ArgumentError next_seed(2^32)
    @test_throws ArgumentError seeded_samples([1],[1],1,1000001)
    @test_throws ArgumentError sample_statistics([])
    @test_throws ArgumentError binomial_pmf(513,.5)
    @test_throws ArgumentError binomial_pmf(5,1.1)
    @test_throws ArgumentError markov_step([.1 .2;.3 .7],[1,0])
    @test_throws ArgumentError markov_step([1 0;0 1],[1,1])
    @test_throws ArgumentError markov_step([[1,0],[0]],[1,0])
    @test_throws ArgumentError markov_step([1 0;0 -1],[1,0])
    @test_throws ArgumentError markov_propagate([[1]],[1],10001)
    @test_throws ArgumentError markov_path([[1]],1,0,1)
    @test_throws ArgumentError hitting_times([[1]],1)
end

@testset "Centred moments and under-resolution" begin
    a,b=1e16,1e16+2
    @test near(finite_moments([a,b],[1,1])[2],1)
    @test near(finite_moments([a,b],[1,3])[2],.75)
    @test near(finite_moments([-1e308,a,b,1e308],[0,1,1,0])[2],1)
    for values in ([a,b],[b,a])
        _,_,v,e=sample_statistics(values)
        @test near(v,2)
        @test near(e,1)
    end
    @test sample_statistics([a,a])[3:4]==(0.,0.)
    m,v=finite_moments([0,1e150],[1,1e-20])
    @test abs(m/1e130-1)<1e-12
    @test near(v,1e280)
    for tiny in (nextfloat(0.0),3*nextfloat(0.0))
        @test_throws ArgumentError finite_pmf([0,1],[2,tiny])
        @test_throws ArgumentError finite_moments([0,1e162],[2,tiny])
    end
    @test_throws ArgumentError binomial_pmf(1,nextfloat(0.0))
    @test_throws ArgumentError finite_moments([0,1e-162],[1,1])
    @test_throws ArgumentError sample_statistics([0,1e-162])
end
