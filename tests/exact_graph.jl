using Test
include("../julia/exact_graph.jl")
using .ExactGraph
seq(s)=parse.(Int,split(s,','))
rows(v,n)=[v[i:i+n-1] for i in 1:n:length(v)]
@testset "Independent symbolic graph fixtures" begin
    data=readlines(joinpath(@__DIR__,"fixtures","exact-graph.tsv"));@test length(data)==100
    for line in data
        g,x,b,v,d,a,r=split(line,'\t');g=seq.(split(g,';'));x=seq(x);v=seq(v);d=rows(seq(d),length(x));r=rows(seq(r),2)
        @test exact_graph_forward(g,x)==(values=v,gradients=d,value=v[end],gradient=d[end])
        @test exact_graph_reverse(g,x)==(values=v,adjoints=seq(a),value=v[end],gradient=d[end])
        @test exact_graph_intervals(g,rows(seq(b),2))==(intervals=r,interval=r[end])
    end
end
@testset "Brackets and integrals" begin
    g=[[1,0,0],[4,0,0],[0,2,0],[3,1,2]]
    @test exact_graph_root_bracket(g,1,2)==(endpointValues=[-1,2],bracket=true,excluded=false,interval=[-1,2])
    @test exact_graph_root_bracket(g,2,3)==(endpointValues=[2,7],bracket=false,excluded=true,interval=[2,7])
    @test exact_graph_root_bracket(g,-2,2)==(endpointValues=[2,2],bracket=false,excluded=false,interval=[-6,2])
    @test exact_graph_integral_bounds(g,[0,1,2])==[-3,1]
    @test exact_graph_root_bracket([[1,0,0],[3,0,0]],0,0).bracket
end
@testset "Range and shape" begin
    M=2^53-1
    for g in [[],[[2,0,0]],[[1,1,0]],[[0,1,1]],[[5,0,0]],[[0,0,0],[5,0,1]],[[6,0,0]],[[0,0,.5]],[Any[0,true,0]],[[0,M+1,0]],[[0,1]],[[0,0,0],[2,-1,0]],fill([0,0,0],129)]
        @test_throws ArgumentError exact_graph_forward(g,[1])
        @test_throws ArgumentError exact_graph_reverse(g,[1])
        @test_throws ArgumentError exact_graph_intervals(g,[[0,1]])
    end
    for x in [[],[true],[1.2],[Inf],fill(0,17),[typemax(UInt64)]]
        @test_throws ArgumentError exact_graph_forward([[0,1,0]],x)
    end
    for b in [[[2,1]],[Any[0,true]],[[0,M+1]],[[UInt64(0),typemax(UInt64)]]]
        @test_throws ArgumentError exact_graph_intervals([[1,0,0]],b)
    end
    g=[[0,M,0],[0,1,0],[2,0,1]]
    @test_throws ArgumentError exact_graph_forward(g,[0])
    @test_throws ArgumentError exact_graph_reverse(g,[0])
    @test_throws ArgumentError exact_graph_intervals(g,[[0,1]])
    g=[[1,0,0],[0,M,0],[4,0,1],[2,2,2]]
    @test_throws ArgumentError exact_graph_forward(g,[0])
    @test_throws ArgumentError exact_graph_reverse(g,[0])
    @test_throws ArgumentError exact_graph_intervals([[1,0,0],[4,0,0]],[[-M,M]])
    @test_throws ArgumentError exact_graph_integral_bounds([[0,1,0]],[0,0])
    @test_throws ArgumentError exact_graph_integral_bounds([[0,1,0]],[-M,M])
    @test_throws ArgumentError exact_graph_root_bracket([[1,0,0]],true,1)
    @test_throws ArgumentError exact_graph_integral_bounds([[1,0,0]],Any[false,2])
    @test exact_graph_forward([UInt8[1,0,0],UInt8[4,0,0]],Int8[3]).gradient==[6]
    @test exact_graph_intervals([UInt16[1,0,0]],[[Int8(-1),Int8(3)]]).interval==[-1,3]
end
