using Test
include("../julia/reducible_markov.jl")
using .ReducibleMarkov
v(s)=isempty(s) ? String[] : String.(split(s,","))
ints(s)=parse.(Int,v(s))
rows(s)=isempty(s) ? [] : v.(split(s,";"))
@testset "65 independent exact chains and prefixes" begin
for line in eachline(joinpath(@__DIR__,"probability/reducible-markov-fixtures.txt"))
    w,m,k,c,t,b,h,e,a,p,g,d,ca,pa,l=split(line,"|";keepempty=true)
    W=reduce(vcat,permutedims.(ints.(split(w,";"))));M=ints(m)
    x=reducible_markov(W,M);y=exact_markov_prefix(W,M,parse(Int,k))
    @test join([join(z.states,",")*":"*string(something(z.period,0)) for z in x.classes],";")==c
    for (q,r) in [(x.transientStates,ints(t)),(x.stationaryBasis,rows(b)),(x.absorption,rows(h)),(x.expectedStepsToClosed,v(e)),(x.classWeights,v(a)),(x.stationaryMixture,v(p)),(y.distributions,rows(d)),(y.cesaroAverage,v(ca)),(y.postStepAverage,v(pa))]
        @test q==r
    end
    @test x.pointwiseConvergenceGuaranteed==(g=="1")
    @test y.commonRowDenominator==l
    @test x.certificateValid&&y.certificateValid
end
end
@testset "Domain" begin
@test absorbing_walk(UInt8(6),Int8(2),UInt16(1),Int8(1)).expectedStepsToClosed==["0","78/31","141/31","174/31","147/31","0"]
for w in [zeros(Int,0,0),[0;;],[17;;],[1.5;;],[true;;],[1 0],[typemax(UInt);;],[typemin(Int);;]]
    @test_throws ArgumentError reducible_markov(w)
end
@test_throws ArgumentError exact_markov_prefix([1;;],[1],9)
@test_throws ArgumentError reducible_markov([1;;],[0])
end
@testset "Capacity" begin
W=[min(16,max(0,s-16*i)) for s in [89,83,79,73,71,67],i in 0:5]
@test_throws ArgumentError exact_markov_prefix(W,ones(Int,6),8)
end
