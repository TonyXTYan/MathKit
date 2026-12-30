using Test
include("../julia/exact_tensors.jl")
using .ExactTensors
parsemat(s)=[parse.(Int,split(row,',')) for row in split(s,';')]
flat(x::Integer)=[x]
flat(x)=reduce(vcat,flat.(x);init=Int[])
@testset "Exact tensor shared fixtures" begin
    for line in eachline(joinpath(@__DIR__,"fixtures/exact-tensors.tsv"))
        op,aa,bb,scale,want=split(line,'|';keepempty=true);a=parsemat(aa)
        got=if op=="contract";exact_tensor_contract(a,parsemat(bb))
        elseif op=="kron";exact_tensor_kronecker(a,parsemat(bb))
        elseif op=="commutator";values(exact_operator_commutator(a,parsemat(bb)))
        elseif op=="reduction";values(exact_bipartite_reduction(a))
        else
            r=exact_real_kraus_channel(a,parsemat.(split(bb,'!')),parse(Int,scale))
            @test sum(r.out[i][i] for i in eachindex(r.out))==r.denominator
            values(r)
        end
        @test flat(got)==parse.(Int,split(want,','))
    end
end
@testset "Exact domains" begin
    for a in ([],[[true]],[[17]],[[0.5]],[[1],[1,2]],[[0]],[[typemax(UInt64)]]);@test_throws ArgumentError exact_bipartite_reduction(a);end
    @test_throws ArgumentError exact_tensor_contract([[1,2]],[[1]])
    @test_throws ArgumentError exact_operator_commutator([[1,2]],[[1,2]])
    @test_throws ArgumentError exact_real_kraus_channel([[1]],[[[1]]],2)
    @test exact_bipartite_reduction([[Int8(16),Int8(16)]]).denominator==512
    @test exact_real_kraus_channel([[Int8(16)]],[[[Int8(1)]]],UInt8(1)).denominator==256
end
