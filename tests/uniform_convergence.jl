using Test
include("../julia/uniform_convergence.jl")
using .UniformConvergenceBackend
function close(a,b)
    if b=="-";@test a===nothing
    else;v=parse(Float64,b);@test a!==nothing&&abs(a-v)<=3e-12*max(abs(v),1e-300);end
end
function checkfrac(a,b)
    @test (a===nothing ? "-" : join(a,"/"))==b
end
ints(s)=s=="-" ? Int64[] : parse.(Int64,split(s,":"))
@testset "uniform convergence" begin
    for line in readlines(joinpath(@__DIR__,"fixtures/uniform-convergence.txt"))
        k,raw,out=split(line,"|");a=split(raw,",");b=split(out,",");n(i)=parse(Int,a[i]);f(i)=parse(Float64,a[i])
        if k=="L"
            r=uniform_mean_law(n(1),n(2),n(3))
            for (key,v) in zip((:cdfExact,:survivalExact,:pdfExact,:varianceExact),b);checkfrac(getproperty(r,key),v);end
            close(r.normal.cdf,b[5]);close(r.normal.survival,b[6])
        elseif k=="A"
            r=affine_uniform_law(f(1),f(2),f(3),f(4))
            for (key,v) in zip((:pdf,:cdf,:survival,:mean,:variance,:quantile),b);close(getproperty(r,key),v);end
            for (key,v) in zip((:quantileInteriorResolved,:cdfEndpointRounded,:survivalEndpointRounded),b[7:end]);@test getproperty(r,key)==(v=="1");end
        elseif k=="T"
            r=uniform_mean_tail(n(1),n(2),n(3),a[4])
            for (key,v) in zip((:varianceExact,:chebyshevExact,:tailExact),b);checkfrac(getproperty(r,key),v);end
        elseif k=="S"
            r=seeded_uniform_trace(n(1),n(2));@test r.seed==parse(Int,b[1]);@test r.numerators==ints(b[2]);@test r.prefixNumerators==ints(b[3])
        elseif k=="E"
            r=uniform_mean_experiment(n(1),n(2),n(3),n(4),n(5),a[6]);@test r.seed==parse(Int,b[1]);@test r.hits==parse(Int,b[2]);@test r.draws==parse(Int,b[3]);checkfrac(r.idealCdfExact,b[4]);@test r.meanNumerators==ints(b[5])
        else;error(k);end
    end
    all=seeded_uniform_trace(42,100);a=seeded_uniform_trace(42,37);b=seeded_uniform_trace(a.seed,63)
    @test vcat(a.numerators,b.numerators)==all.numerators
    @test b.seed==all.seed
    e=uniform_mean_experiment(42,64,12,1,2,"copied");f=uniform_mean_experiment(42,1,12,1,2)
    @test e.meanNumerators==64 .* f.meanNumerators
    @test e.seed==f.seed
    @test e.idealVariance==1/12
    @test e.normal===nothing
    @test !affine_uniform_law(1,nextfloat(1.),1,.5).quantileInteriorResolved
    for n in (UInt8(10),Int8(10),big(10));@test uniform_mean_law(n,UInt8(63),UInt8(64))==uniform_mean_law(10,63,64);end
    for n in (true,typemin(Int64),typemax(UInt64),big(2)^100)
        @test_throws ArgumentError uniform_mean_law(n,1,2)
        @test_throws ArgumentError seeded_uniform_trace(42,n)
    end
    @test_throws ArgumentError affine_uniform_law(1,1,0,.5)
    @test_throws ArgumentError affine_uniform_law(0,1,0,BigFloat("1e-1000"))
    @test_throws ArgumentError uniform_mean_law(11,1,2)
    @test_throws ArgumentError uniform_mean_tail(3,0,1)
    @test_throws ArgumentError seeded_uniform_trace(1,4097)
    @test_throws ArgumentError uniform_mean_experiment(1,512,33,1,2)
end
