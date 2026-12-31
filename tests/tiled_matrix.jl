using Test
include("../julia/tiled_matrix.jl")
using .TiledMatrix
vec(s)=parse.(Float64,split(s,','))
@testset "tiled matrix and scan" begin
 for i=1:7,row in eachline(joinpath(@__DIR__,"fixtures-tiled-matrix-$i.txt"))
  f=split(row,'|');key,a,b,c=f[1:4]
  if key=="M"
   m,k,n,t=parse.(Int,split(a,','));A=vec(b);B=vec(c);r=tiled_matmul(A,B,m,k,n,t);want=vec(f[5])
   @test r.products==m*k*n
   for (u,v) in zip(r.values,want);@test abs(u-v)<=2e-13*max(1e-300,abs(v));end
   for tile in (1,3,7,32,64);s=tiled_matmul(A,B,m,k,n,tile);@test s.values==r.values;@test s.recovered==r.recovered;end
  elseif key=="R"
   r=deterministic_reduction(vec(a));v=vec(b);@test r.sequential==v[1];@test r.tree==v[2];@test abs(r.accurate-v[3])<=2e-13*max(1e-300,abs(v[3]));@test r.treeAdds==parse(Int,c)
  else
   r=deterministic_scan(vec(a));@test r.tree==vec(b);for (u,v) in zip(r.accurate,vec(c));@test abs(u-v)<=2e-13*max(1e-300,abs(v));end;@test r.treeAdds==parse(Int,f[5])
  end
 end
 r=tiled_matmul([2.0^450,1.,-2.0^450],[2.0^450,1.,2.0^450],1,3,1);@test r.values==[1.];@test r.recovered==1
 x=[1e100,1.,-1e100,1.];r=deterministic_reduction(x);s=deterministic_scan(x);@test r.tree==0;@test s.tree[end]==1;@test r.accurate==2;@test s.accurate[end]==2
 @test tiled_matmul([2.0^-450],[2.0^-450],UInt8(1),UInt8(1),UInt8(1),UInt8(1)).values==[2.0^-900]
 @test_throws ArgumentError tiled_matmul([1.],[1.],typemax(UInt),1,1)
 @test_throws ArgumentError tiled_matmul([1.],[1.],1,typemin(Int),1)
 @test_throws ArgumentError tiled_matmul([1.],[1.],1,1,1,true)
 @test_throws ArgumentError tiled_matmul([1.],[1.],1,1,1,65)
 @test_throws ArgumentError tiled_matmul([NaN],[1.],1,1,1)
 @test_throws ArgumentError tiled_matmul([2.0^-451],[1.],1,1,1)
 @test_throws ArgumentError tiled_matmul([2.0^451],[1.],1,1,1)
 @test_throws ArgumentError tiled_matmul([true],[1.],1,1,1)
 @test_throws ArgumentError deterministic_scan([])
 @test_throws ArgumentError deterministic_reduction([Inf])
end
