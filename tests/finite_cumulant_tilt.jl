using Test
include("../julia/finite_cumulant_tilt.jl")
using .FiniteCumulantTilt
vals(s)=parse.(Float64,split(s,','))
ints(s)=parse.(Int64,split(s,','))
rel(x,y)=y==0 ? x==0 : abs(x-y)<=2e-10abs(y)
@testset "Independent 360-digit tilt" begin
 for line in eachline(joinpath(@__DIR__,"fixtures/finite-cumulant-tilt.tsv"))
    f=split(line,'|');xs,ws=ints(f[2]),ints(f[3]);theta=parse(Float64,f[4])
    if f[1]=="m"
        v=finite_cumulant(xs,ws,theta);r=vals(f[6]);@test collect(v.baseMeanRational)==ints(f[5])
        for (x,y) in ((v.centeredCgf,r[1]),(v.meanShift,r[4]),(v.variance,r[5]),(v.rate,r[6]),(v.anchorOffset,r[7]));@test rel(x,y);end
        @test abs(v.cgf-r[2])<=2e-12*(abs(theta*v.baseMean)+r[1]+nextfloat(0.))
        @test abs(v.mean-r[3])<=2e-12max(1,abs(r[3]))
        for (a,b) in ((v.probabilities,vals(f[7])),(v.logProbabilities,vals(f[8])));for (x,y) in zip(a,b);@test rel(x,y);end;end
    else
        v=finite_tilt_for_mean(xs,ws,theta);@test v.status=="resolved";@test rel(v.theta,parse(Float64,f[5]));@test rel(v.rate,parse(Float64,f[6]));@test v.meanResidual<=v.meanTolerance;@test v.bracket[1]<=v.theta<=v.bracket[2]
    end
 end
 v=finite_cumulant(Int16[0,10],UInt32[1,1],50);@test v.probabilities[2]==1;@test rel(v.logProbabilities[2],-exp(-500.))
 @test finite_cumulant([-1,0,1],[1,2,1],1e-140).rate>0
 @test finite_tilt_for_mean([0,1],[1,1],.5).status=="base-mean"
 @test finite_tilt_for_mean([0,1],[1,2],2/3).status=="unresolved-target"
 @test finite_tilt_for_mean([0,1],[1,2],1).status=="endpoint"
 @test finite_tilt_for_mean([0,1],[1,2],prevfloat(1.)).status=="unresolved-target"
 @test finite_tilt_for_mean([0,1],[1,2],2).status=="outside-support"
 @test finite_tilt_for_mean([5,5],[1,1],5).status=="base-mean"
 @test finite_tilt_for_mean([-1000,999,1000],[1,1,1],999.9).status=="tilt-limit"
 @test_throws ArgumentError finite_cumulant([],[],0)
 @test_throws ArgumentError finite_cumulant([1],[0],0)
 @test_throws ArgumentError finite_cumulant([0,1],[1,1],1e-141)
 @test_throws ArgumentError finite_cumulant([0,1000],[1,1],1)
 @test_throws ArgumentError finite_cumulant([typemin(Int128)],[1],0)
 @test_throws ArgumentError finite_cumulant([1],[typemax(UInt128)],0)
 @test_throws ArgumentError finite_cumulant([true],[1],0)
end
