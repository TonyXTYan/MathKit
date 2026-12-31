using Test
include("../julia/finite_rank_operators.jl")
using .FiniteRankOperators
const fields=[:weights,:inputNormSquared,:testNormSquared,:action,:adjointAction,:retainedAction,:residualAction,:pairing,:adjointPairing,:selfAdjointMismatch,:retainedSelfAdjoint,:hilbertSchmidtSquared,:retainedHilbertSchmidtSquared,:residualHilbertSchmidtSquared,:actionNormSquared,:residualActionNormSquared,:actionBoundSquared,:residualBoundSquared,:actionBoundSlack,:residualBoundSlack,:rowCauchySlacks,:residualRowCauchySlacks,:truncationResidualHilbertSchmidtSquared]
const vectors=Set([1,4,5,6,7,21,22,23])
ints(s)=parse.(Int,split(s,","))
rat(s)=Tuple(parse.(Int128,split(s,"/")))
@testset "96 exact polynomial integrations" begin
for k in 1:3,line in eachline(joinpath(@__DIR__,"finite-rank-operators-$k.txt"))
    fs=split(line,"|");n,m=parse.(Int,fs[1:2]);a=ints(fs[3]);C=[a[(i-1)*n+1:i*n] for i in 1:n];r=finite_rank_operator(C,ints(fs[4]),ints(fs[5]),m);e=fs[6:end]
    for (j,field) in enumerate(fields)
        expected=j in vectors ? rat.(split(e[j],",")) : j==10 ? (e[j]=="-" ? nothing : ints(e[j])) : j==11 ? e[j]=="-" : rat(e[j])
        @test getproperty(r,field)==expected
    end
    @test r.selfAdjoint==(e[10]=="-");@test r.dimension==n;@test r.retained==m;@test r.certificateValid
end
end
@testset "Bounds and types" begin
for args in (([],[],[],0),([[1,2]],[1],[1],0),([[1]],[1,2],[1],1),([[1001]],[1],[1],1),([[1]],[true],[1],0),([[1]],[1],[1],2),([[1]],[1],[1],.5),([[typemin(Int)]],[1],[1],0),([[typemax(UInt)]],[1],[1],0),([[1]],[1],[1],typemax(UInt)))
 @test_throws ArgumentError finite_rank_operator(args...)
end
@test finite_rank_operator([[Int8(1)]],[UInt8(2)],[Int8(-3)],UInt8(1)).pairing==(-6,1)
r=finite_rank_operator([fill(1000,8) for _ in 1:8],fill(1000,8),fill(1000,8),8)
@test r.actionBoundSlack==(0,1);@test r.residualBoundSquared==(0,1)
end
