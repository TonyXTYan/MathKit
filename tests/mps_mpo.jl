using Test
include("../julia/mps_mpo.jl");using .MPSMPO
flat(x)=x isa AbstractVector||x isa Tuple ? join(flat.(x),",") : string(x)
encode(c)=join(flat.(c),";")
function readsites(c)
    [begin v=parse.(Int,split(t,","));(v[1],v[2],[v[i:i+1] for i in 3:2:length(v)]) end for t in split(c,";")]
end
@testset "exact MPS/MPO path and dense references" begin
 for n in 2:4,line in eachline(joinpath(@__DIR__,"fixtures","mps-mpo-$n.tsv"))
   s=split(line,'\t');z=mps_mpo_exact(readsites(s[1]),readsites(s[2]))
   sch=z.schmidt===nothing ? "null" : flat([z.schmidt.rank,z.schmidt.normSquared,z.schmidt.determinantNumerator])
   fields=[flat(z.amplitudes),flat(z.denseOperator),encode(z.appliedSites),flat(z.appliedAmplitudes),string(z.normSquared),flat(z.expectation),z.normalizedExpectation===nothing ? "null" : flat(z.normalizedExpectation),string(Int(z.hermitian)),z.schmidtStatus,sch,flat(values(z.complexProductCounts))]
   @test fields==s[3:end];@test z.appliedAmplitudes==z.denseApplied
   if z.schmidt!==nothing
      v=z.schmidt;t=v.normSquared;det=v.determinantNumerator;@test abs(v.probabilities[2]-det/(t*(t+sqrt(t*t-4*det))/2))<1e-14
   end
 end
 x=(1,1,[[1,0],[0,0]]);i=(1,1,[[1,0],[0,0],[0,0],[1,0]])
 for m in [[],[x],fill(x,5),[(0,1,[]),x],[(1,2,fill([1,0],4)),x],[x,(1,2,[])],[x,(1,1,[[3,0],[0,0]])],[x,(1,1,Any[Any[false,0],[0,0]])],[x,(1,1,[[typemin(Int),0],[0,0]])],[x,(typemax(UInt),1,[])]]
   @test_throws ArgumentError mps_mpo_exact(m,[i,i])
 end
 @test_throws ArgumentError mps_mpo_exact([x,x],[i,i,i])
 @test mps_mpo_exact([(UInt8(1),Int8(1),[Int8[1,0],Int8[0,0]]),x],[i,i]).amplitudes==mps_mpo_exact([x,x],[i,i]).amplitudes
end
