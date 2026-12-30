using Test
include("../julia/information_tail.jl")
using .InformationTail
seq(s)=parse.(Int,split(s,','))
fixture(n)=readlines(joinpath(@__DIR__,"fixtures",n))
numbers(v)=map(a->a=="-" ? nothing : parse(Float64,a),v)
close(a,b,tol=5e-11)=b===nothing ? a===nothing : abs(a-b)<=max(nextfloat(0.0),abs(b)*tol)
@testset "High precision information" begin
    lines=fixture("finite-information.tsv");@test length(lines)==76
    for l in lines
        p,q,h,c,d,s=split(l,'\t');g=finite_information_metrics(seq(p),seq(q))
        for (a,b) in zip([g.entropy,g.crossEntropy,g.klDivergence],numbers([h,c,d]));@test close(a,b,5e-12);end
        @test g.supportMismatch==(s=="1")
    end
end
@testset "Huffman exact code and message" begin
    lines=fixture("huffman.tsv");@test length(lines)==72
    for l in lines
        w,s,c,cost,total,avg,b=split(l,'\t');W=seq(w);S=s=="-" ? Int[] : seq(s);bits=b=="-" ? "" : b;codes=map(v->v=="-" ? nothing : v,split(c,','))
        @test huffman_codebook_exact(W)==(codes=codes,weightedBits=parse(Int,cost),totalWeight=parse(Int,total),averageBits=seq(avg))
        @test huffman_encode_exact(W,S)==bits;@test huffman_decode_exact(W,bits)==S
    end
end
@testset "CGF and binomial tails" begin
    C=fixture("bernoulli-cgf.tsv");T=fixture("binomial-tail.tsv");@test length(C)==71;@test length(T)==79
    for l in C
        p,t,w...=split(l,'\t');g=bernoulli_cgf_reference(parse(Int,p),parse(Float64,t))
        for (a,b) in zip(values(g),numbers(w));@test close(a,b);end
    end
    for l in T
        n,k,p,w...=split(l,'\t');g=binomial_tail_rate_reference(parse(Int,n),parse(Int,k),parse(Int,p))
        for (a,b) in zip(values(g),numbers(w));@test close(a,b);end
    end
end
@testset "Domain and narrow/unsigned validation" begin
    @test finite_information_metrics([1,2],[2,4]).klDivergence==0
    @test finite_information_metrics([1,0],[0,1]).klDivergence===nothing
    @test finite_information_metrics([1000000,999999],[999999,999998]).klDivergence>0
    @test huffman_codebook_exact([0,5])==(codes=[nothing,"0"],weightedBits=5,totalWeight=5,averageBits=[1,1])
    for w in Any[[],[0],[true],[1.2],[-1],[1000001],fill(1,129),[typemax(UInt64)]]
        @test_throws ArgumentError huffman_codebook_exact(w)
    end
    @test_throws ArgumentError finite_information_metrics([1],[1,1])
    for s in Any[[0],[2],[false],[0.5],fill(1,4097),[typemax(UInt64)]]
        @test_throws ArgumentError huffman_encode_exact([0,1],s)
    end
    for b in ["1","x","0"^4097,"0"^65537];@test_throws ArgumentError huffman_decode_exact([0,1],b);end
    @test_throws ArgumentError huffman_decode_exact([1,1,1],"1")
    fib=[1,1];while fib[end]+fib[end-1]<=10^6;push!(fib,fib[end]+fib[end-1]);end
    @test_throws ArgumentError huffman_encode_exact(fib,fill(0,4096))
    for (p,t) in Any[(-1,0),(1000001,0),(true,0),(1,1001),(1,NaN),(1,true),(1,big"1e-400")]
        @test_throws ArgumentError bernoulli_cgf_reference(p,t)
    end
    for (n,k,p) in Any[(0,0,1),(4097,1,1),(1,-1,1),(1,3,1),(1,1,-1),(1,1,1000001),(1,1,true),(1,0.5,1),(1,1,typemax(UInt64))]
        @test_throws ArgumentError binomial_tail_rate_reference(n,k,p)
    end
    @test binomial_tail_rate_reference(4096,4096,1).logTail < -50000
    @test finite_information_metrics(UInt8[250,250],UInt8[250,249])==finite_information_metrics([250,250],[250,249])
    @test huffman_decode_exact(UInt8[250,250],huffman_encode_exact(UInt8[250,250],UInt8[0,1,0]))==[0,1,0]
    @test binomial_tail_rate_reference(UInt16(4096),UInt16(2049),UInt32(500000))==binomial_tail_rate_reference(4096,2049,500000)
end
