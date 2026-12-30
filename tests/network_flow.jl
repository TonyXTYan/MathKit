using Test
include("../julia/network_flow.jl")
using .NetworkFlow
ints(s)=s=="-" ? Int64[] : parse.(Int64,split(s,","))
rows(s,n)=[collect(x) for x in Iterators.partition(ints(s),n)]
csv(a)=isempty(a) ? "-" : join(a,",")
encode(a)=isempty(a) ? "-" : join([join([csv(x.path),csv(x.edgeIds),csv(x.directions),string(x.bottleneck)],"~") for x in a],"/")
@testset "Exact flow and cut fixtures" begin
 lines=readlines(joinpath(@__DIR__,"fixtures","network-flow.txt"));@test length(lines)==130
 for line in lines
    a=split(line,"|");n,s,t=ints(a[1]);e=rows(a[2],3);r=max_flow_certificate(n,e,s,t)
    @test r.flows==ints(a[3]);@test [r.value,r.cutCapacity]==ints(a[4]);@test r.sourceSide==ints(a[5]);@test r.cutEdges==ints(a[6]);@test encode(r.augmentations)==a[7]
    @test verify_max_flow_certificate(n,e,s,t,r.flows,r.sourceSide,r.value)
    @test !verify_max_flow_certificate(n,e,s,t,r.flows,r.sourceSide,r.value+1)
 end
end
@testset "Guards, reverse and parallel edges" begin
 e=[[0,1,1],[0,2,1],[1,3,1],[1,4,1],[2,3,1],[3,5,1],[4,5,1]];r=max_flow_certificate(6,e,0,5)
 @test r.value==2;@test any(-1 in x.directions for x in r.augmentations);@test r.flows[3]==0
 p=[[0,1,3],[0,1,5],[1,0,16]];r=max_flow_certificate(2,p,0,1);@test (r.value,r.flows)==(8,[3,5,0])
 for a in [(1,[],0,0),(11,[],0,1),(2,[],0,0),(2,[[0,0,1]],0,1),(2,[[0,1,17]],0,1),(2,[[0,1,-1]],0,1),(2,[(0,1,true)],0,1),(2,[[0,2,1]],0,1),(2,fill([0,1,1],33),0,1),(2,[[0,1,1.5]],0,1),(typemax(UInt64),[],0,1),(2,[(0,typemin(Int8),1)],0,1)]
    @test_throws ArgumentError max_flow_certificate(a...)
 end
 for a in [(2,p,0,1,[4,4,0],[0],8),(2,p,0,1,[3,5,0],[1],8),(2,p,0,1,[3,5,0],[0,0],8),(2,p,0,1,[3,5],[0],8),(2,p,0,1,[3,5,0],[0],7),(2,p,0,1,[3,5,-1],[0],9),(2,p,0,1,[3,5,0],[0],NaN),(3,[[0,1,3],[1,2,3]],0,2,[3,2],[0],3)]
    @test !verify_max_flow_certificate(a...)
 end
 @test max_flow_certificate(UInt8(2),[(UInt8(0),Int8(1),UInt8(3))],UInt8(0),Int8(1))==max_flow_certificate(2,[[0,1,3]],0,1)
 @test max_flow_certificate(2,fill([0,1,16],32),0,1).value==512
end
