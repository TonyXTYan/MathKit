using Test
include("../julia/DelaunayVoronoi.jl")
using .DelaunayVoronoi
csv(x)=join(x,",")
function encode(r)
    !r.valid&&return r.witness.kind*":"*csv(r.witness.indices)
    t=join([csv(t.sites)*"@"*csv([join(x,"/") for x in (t.center.x,t.center.y,t.radiusSquared)]) for t in r.triangles],";")
    e=join([csv(e.sites)*"@"*csv(e.triangles) for e in r.edges],";")
    v=join([csv(v.sites)*"@"*(v.type=="segment" ? "s:"*csv(v.vertices) : "r:"*csv([v.vertex;v.direction])) for v in r.voronoiEdges],";")
    join([t,e,csv(r.hull),v],"|")
end
@testset "exact Delaunay/Voronoi" begin
    for l in readlines(joinpath(@__DIR__,"fixtures/delaunay-voronoi.tsv"))
        p,e=split(l,'\t');@test encode(delaunay_voronoi([parse.(Int,split(v,',')) for v in split(p,';')]))==e
    end
    for p in (nothing,[],((0,0),(1,1),(true,2)),[[0,0],[1,1],[100001,2]],[[0,0],[1,1],[1.2,2]],[(typemin(Int),0),(1,1),(2,3)],[(typemax(UInt),0),(1,1),(2,3)])
        @test_throws ArgumentError delaunay_voronoi(p)
    end
    @test encode(delaunay_voronoi([(Int8(0),Int8(0)),(UInt8(3),UInt8(0)),(Int16(1),Int16(1))]))==encode(delaunay_voronoi([(0,0),(3,0),(1,1)]))
end
