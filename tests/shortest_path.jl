using Test
include("../julia/ShortestPath.jl")
using .ShortestPath
vec(s)=[x=="-" ? nothing : parse(Int,x) for x in split(s,',')]
@testset "directed shortest paths" begin
    for l in readlines(joinpath(@__DIR__,"fixtures/shortest-path.tsv"))
        ns,es,ds,ps,os=split(l,'\t');n,s=vec(ns);e=es=="-" ? [] : vec.(split(es,';'));r=shortest_path_certificate(n,e,s)
        @test r.distances==vec(ds)
        @test r.parents==vec(ps)
        @test r.settledOrder==vec(os)
        @test verify_shortest_path_certificate(n,e,s,r.distances,r.parents)
        for (v,p) in enumerate(r.paths)
            if p===nothing
                @test r.distances[v]===nothing;continue
            end
            @test (first(p.vertices),last(p.vertices))==(s,v-1)
            @test length(unique(p.vertices))==length(p.vertices)
            @test [e[i+1][1:2] for i in p.edgeIds]==[p.vertices[j:j+1] for j in 1:length(p.edgeIds)]
            @test sum((e[i+1][3] for i in p.edgeIds);init=0)==r.distances[v]
        end
    end
    e=[(0,1,0),(0,2,0),(1,2,0),(2,1,0),(1,1,0)];d=[0,0,0,nothing]
    @test verify_shortest_path_certificate(4,e,0,d,[nothing,0,2,nothing])
    for p in ([nothing,3,2,nothing],[nothing,4,1,nothing],[nothing,9,1,nothing])
        @test !verify_shortest_path_certificate(4,e,0,d,p)
    end
    @test !verify_shortest_path_certificate(4,e,0,[0,nothing,0,nothing],[nothing,nothing,1,nothing])
    for args in ((0,[],0),(33,[],0),(2,[(0,1,-1)],0),(2,[(0,1,1000001)],0),(2,[(0,1,true)],0),(2,[(0,1,typemin(Int))],0),(2,[(0,1,typemax(UInt))],0),(2,[(0,1,0)],2))
        @test_throws ArgumentError shortest_path_certificate(args...)
    end
    @test shortest_path_certificate(UInt8(3),[(Int8(0),UInt8(1),Int8(5)),(UInt8(1),Int8(2),Int16(3))],Int8(0)).distances==[0,5,8]
end
