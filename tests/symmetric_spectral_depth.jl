using Test
include("../julia/random_matrices.jl")
using .RandomMatrices
arr(s)=isempty(s) ? Float64[] : parse.(Float64,split(s,','))
mat(v,n)=permutedims(reshape(v,n,n))
flat(a)=vec(permutedims(a))
close(a,b,s)=length(a)==length(b) && all(abs.(a.-b).<=5e-12*s+nextfloat(0.))
@testset "spectral independent fixtures" begin
 for f in readdir(joinpath(@__DIR__,"fixtures"),join=true)
   startswith(basename(f),"symmetric-spectral-depth-") || continue
   for l in eachline(f)
     x=split(l,'|';keepempty=true)
     if x[1]=="E"
       A=mat(arr(x[2]),2);g=real_eigen2(A);s=maximum(abs,A);s=s==0 ? 1. : s
       @test g.kind==x[3]
       if g.values!==nothing
         @test close(vcat(g.values...),arr(x[4]),s)
       else
         @test x[3]=="unresolved"
       end
       continue
     end
     n=parse(Int,x[2]);A=mat(arr(x[3]),n);s=maximum(abs,A);s=s==0 ? 1. : s
     if x[1]=="S"
       g=symmetric_eigen(A);@test close(g.values,arr(x[4]),s);@test sqrt(sum(abs2,g.residualsScaled))<5e-13;@test g.orthogonalityResidual<5e-13
     elseif x[1]=="P"
       g=spectral_projector(A,arr(x[4])...);@test g.rank==parse(Int,x[5]);@test close(flat(g.projector),arr(x[6]),1.)
     elseif x[1]=="R"
       g=symmetric_resolvent(A,parse(Float64,x[4]));v=arr(x[5]);s=maximum(abs,v);@test close(flat(g.matrix),v,s==0 ? 1. : s);@test g.residual<1e-10
     end
   end
 end
end
@testset "spectral guards and cap" begin
 A=[i==j ? 2 : xor(i-1,1)==j-1 ? 1 : 0 for i in 1:32,j in 1:32];e=symmetric_eigen(A)
 @test close(e.values,vcat(fill(1.,16),fill(3.,16)),1.);@test spectral_projector(A,0,2).rank==16;@test symmetric_resolvent(A,0).residual<1e-10
 for A in (zeros(0,0),[1 2],reshape([true],1,1),reshape([Inf],1,1),reshape([1e101],1,1),reshape([1e-201],1,1),[1 0;0 1e-101],[1 2;3 1],zeros(33,33))
   @test_throws ArgumentError symmetric_eigen(A)
 end
 @test_throws ArgumentError spectral_projector(ones(1,1),1,2)
 @test_throws ArgumentError spectral_projector(ones(1,1),2,0)
 @test_throws ArgumentError symmetric_resolvent(ones(1,1),1)
 @test_throws ArgumentError symmetric_resolvent(ones(1,1),Inf)
 @test real_eigen2([2^53 1;0 2^53+1]).kind=="defective"
 a=5e99;d=-prevfloat(a);g=real_eigen2([a 9e99;-1e100 d]);@test g.kind=="complex";@test g.values[1][1]==a/2+d/2
 @test real_eigen2([1e100 1e100;-1e100 -1e100]).kind=="unresolved"
 @test real_eigen2([1e100 1e100;1e100 1e100]).kind=="unresolved"
 @test symmetric_eigen(reshape([typemin(Int64)],1,1)).values==[Float64(typemin(Int64))]
 @test symmetric_eigen(reshape([typemax(UInt64)],1,1)).values==[Float64(typemax(UInt64))]
 @test symmetric_eigen(UInt8[2 1;1 2]).values≈[1.,3.]
 @test_throws ArgumentError symmetric_eigen(reshape([big(10)^101],1,1))
 A=[1. 2e-15;2e-15 1+1e-13];mid=(A[1,1]+A[2,2])/2
 @test_throws ArgumentError spectral_projector(A,.5,mid)
 c=spectral_projector([1. 2e-15 0.;2e-15 1+1e-13 0.;0. 0. 3.],.5,1.5)
 @test c.rank==2;@test close(flat(c.projector),[1,0,0,0,1,0,0,0,0],1.);@test c.sensitivity<1e-6
 @test spectral_projector(A,.5,1.5).projector==[1. 0.;0. 1.]
 @test spectral_projector(A,-1,0).projector==zeros(2,2)
end
