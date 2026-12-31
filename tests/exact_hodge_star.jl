using Test
include("../julia/exact_hodge_star.jl")
using .ExactHodgeStar
vals(s)=parse.(Int64,split(s,','))
@testset "Exact permutation Hodge reference" begin
 for l in eachline(joinpath(@__DIR__,"fixtures/exact-hodge-star.tsv"))
    f=split(l,'|')
    if f[1]=="s"
        sig,o,k,a,b=vals(f[2]),parse(Int,f[3]),parse(Int,f[4]),vals(f[5]),vals(f[6]);v=hodge_star(sig,o,k,a);p=hodge_metric_pairing(sig,o,k,a,b)
        @test v.star==vals(f[7]);@test v.starSquared==vals(f[8]);@test v.starSquaredSign==parse(Int,f[9]);@test p.metricInner==parse(Int,f[10]);@test p.wedgeTop==parse(Int,f[11]);@test p.expectedTop==p.wedgeTop;@test [[z.mask,z.complement,z.sign,z.metricSign] for z in v.basis]==vals.(split(f[12],';'));@test all(iszero,p.wedgeProduct[1:end-1])
    else
        v=hodge_four_decompose(parse(Int,f[2]),vals(f[3]));@test v.star==vals(f[4]);@test v.selfDualNumerator==vals(f[5]);@test v.antiSelfDualNumerator==vals(f[6]);@test v.normSquared==parse(Int,f[7]);@test v.selfNormNumerator==parse(Int,f[8]);@test v.antiNormNumerator==parse(Int,f[9]);@test v.denominator==2;@test v.normDenominator==4;@test v.dotNumerators==0
    end
 end
 a=zeros(Int8,16);a[4]=1
 @test hodge_star(Int8[-1,1,1,1],UInt8(1),UInt8(2),a).starSquaredSign==-1
 @test hodge_star([-1,1,1,1],1,2,a).star[13]==-1
 @test hodge_metric_pairing([-1,1,1,1],-1,2,a,a).wedgeTop==1
 @test_throws ArgumentError hodge_star([],1,0,[1])
 @test_throws ArgumentError hodge_star([typemin(Int128),1],1,1,[0,1,0,0])
 @test_throws ArgumentError hodge_star([1,1],1,typemax(UInt128),[0,1,0,0])
 @test_throws ArgumentError hodge_star([1,1],1,1,[0,typemax(UInt128),0,0])
 @test_throws ArgumentError hodge_star((1,true),1,1,[0,1,0,0])
 @test_throws ArgumentError hodge_star([1,1],1,0,[0,1,0,0])
 @test_throws ArgumentError hodge_four_decompose(1,[0,1,0,0])
end
