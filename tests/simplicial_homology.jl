using Test
include("../julia/simplicial_homology.jl")
using .SimplicialHomologyBackend
csv(v)=join(v,",")
group(v)=isempty(v) ? "-" : join(csv.(v),";")
groups(v)=join(group.(v),"/")
matrix(v)=isempty(v) ? "-" : join(group.(v),"~")
rows(r)=[groups(r.simplices),join(matrix.(r.boundaryMatrices),"/"),csv(r.ranks),csv(r.betti),string(r.euler),groups(r.cycleBasis),groups(r.boundaryBasis),groups(r.homologyRepresentatives)]
drows(r)=[csv(r.steps),csv(r.edgeCoefficients),string(r.degree),string(r.collapsedEdges),string(r.netSteps)]
ints(s)=parse.(Int64,split(s,","))
@testset "120 independent verified certificates" begin
 lines=readlines(joinpath(@__DIR__,"fixtures","simplicial-homology.txt"));@test length(lines)==120
 for line in lines
  f=split(line,"|")
  if f[1]=="H"
   @test rows(simplicial_homology(f[2]=="-" ? [] : ints.(split(f[2],";"))))==f[3:end]
  else
   @test drows(simplicial_circle_degree(parse(Int,f[2]),ints(f[3])))==f[4:end]
  end
 end
end
@testset "Bounds and integer representations" begin
 H=simplicial_homology;D=simplicial_circle_degree
 for f in ([[1,1]],[[1,2,3,4]],[Int[]],[[true]],[[NaN]],[[32]],[[1.5]],fill([0],33),[[typemin(Int64)]],[[typemax(UInt128)]],[[big(10)^100]])
  @test_throws ArgumentError H(f)
 end
 for p in ([0,1],[0,2,0],[0,0.5,0],[true,true],[0,4,0],fill(0,258),[typemin(Int64),0],UInt128[typemax(UInt128),0])
  @test_throws ArgumentError D(4,p)
 end
 for n in (2,33,true,3.5,typemin(Int64),typemax(UInt128))
  @test_throws ArgumentError D(n,[0,0])
 end
 @test H([]).betti==[0,0,0]
 @test H([[0,1],[1,2],[2,0]]).betti==[1,1,0]
 @test H([[0,1,2]]).betti==[1,0,0]
 @test D(3,[0,1,2,0]).degree==1
 @test D(3,[0,2,1,0]).degree==-1
 @test D(3,[0,0]).collapsedEdges==1
 for ty in (UInt8,UInt128,Int8,Int128,BigInt)
  @test H([ty[0,1,2]])==H([[0,1,2]])
  @test D(ty(3),ty[0,1,2,0])==D(3,[0,1,2,0])
 end
end
