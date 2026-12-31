using Test
include("../julia/smooth_ad.jl")
using .SmoothAD
vector(s)=parse.(Float64,split(s,','))
@testset "smooth AD" begin
 for row in eachline(joinpath(@__DIR__,"fixtures-smooth-ad.txt"))
     n,x,o,d,w,e=split(row,'|');nodes=Tuple[]
     for s in split(n,';')
         op,a,b=split(s,',');op=parse(Int,op);push!(nodes,(op,op==0 ? parse(Float64,a) : parse(Int,a),parse(Int,b)))
     end
     r=smooth_graph(nodes,vector(x),parse.(Int,split(o,',')),vector(d),vector(w))
     got=vcat(r.values,r.tangent,r.second,r.outputValues,r.jvp,r.directionalSecond,r.vjp,r.hvp,r.weightedValue,r.weightedDirectionalSecond);want=vector(e)
     @test length(got)==length(want)
     for (a,b) in zip(got,want);@test abs(a-b)<=2e-10*max(1,abs(b));end
 end
 r=smooth_graph([(1,0,0),(9,0,0)],[-230],[1],[1],[1])
 for a in (r.outputValues[1],r.jvp[1],r.vjp[1],r.hvp[1],r.directionalSecond[1]);@test abs(a/exp(-230)-1)<1e-13;end
 r=smooth_graph([(1,0,0)],[1],[0,0,0],[1],[1e100,1.,-1e100]);@test r.vjp==[1.];@test r.weightedValue==1.
 r=smooth_graph([(1,0,0),(12,0,0),(12,0,2)],[0],[1,2],[2],[1,1]);@test r.directionalSecond==[0.,8.]
 for (op,b,x) in ((6,0,0),(10,0,0),(11,0,0),(12,-1,0),(7,0,1048577),(9,0,231),(12,9,1),(13,0,1));@test_throws ArgumentError smooth_graph([(1,0,0),(op,0,b)],[x],[1],[1],[1]);end
 for (a,b) in ((1e-200,1e-100),(1e100,2.));@test_throws ArgumentError smooth_graph([(0,a,0),(0,b,0),(4,0,1)],[1],[2],[1],[1]);end
 @test_throws ArgumentError smooth_graph([(2,0,0)],[1],[0],[1],[1])
 @test_throws ArgumentError smooth_graph([(1,0,0)],[1],[1],[1],[1])
 @test_throws ArgumentError smooth_graph([(1,typemax(UInt),0)],[1],[0],[1],[1])
 @test_throws ArgumentError smooth_graph([(1,typemin(Int),0)],[1],[0],[1],[1])
 @test_throws ArgumentError smooth_graph([(1,false,0)],[1],[0],[1],[1])
 @test_throws ArgumentError smooth_graph([(1,0,0)],[true],[0],[1],[1])
 @test_throws ArgumentError smooth_graph([(1,0,0),(12,0,typemax(UInt))],[1],[1],[1],[1])
 @test smooth_graph([(UInt8(1),UInt8(0),UInt8(0))],[1],UInt8[0],[1],[1]).vjp==[1.]
end
