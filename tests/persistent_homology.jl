using Test
include("../julia/persistent_homology.jl")
using .PersistentHomologyBackend
function sig(r)
    isempty(r.intervals)&&return "-"
    join([join([z.dimension,z.birthIndex,z.birthLevel,something(z.deathIndex,-1),something(z.deathLevel,-1001)],",")*":"*join(z.representative,",")*":"*(z.boundingWitness===nothing ? "-" : join(z.boundingWitness,",")) for z in r.intervals],";")
end
@testset "persistence" begin
    for line in readlines(joinpath(@__DIR__,"fixtures/persistent-homology.txt"))
        inp,expected=split(line,"|")
        f=inp=="-" ? [] : [[parse.(Int,split(split(s,":")[1],",")),parse(Int,split(s,":")[2])] for s in split(inp,";")]
        r=persistent_simplicial_homology(f)
        @test sig(r)==expected
        @test persistent_simplicial_homology(reverse(f))==r
    end
    for bad in (nothing,[nothing],[[[],0]],[[[1,1],0]],[[[0],true]],[[[0],1001]],[[[32],0]],[[[0],typemin(Int64)]])
        @test_throws ArgumentError persistent_simplicial_homology(bad)
    end
    @test_throws ArgumentError persistent_simplicial_homology([[[i,mod(i+1,32),mod(i+4,32)],0] for i in 0:31])
end
