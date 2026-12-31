using Test
include("../julia/svd.jl")
using .SmallSVD
arr(s)=isempty(s) ? Float64[] : parse.(Float64,split(s,','))
mat(v,m,n)=permutedims(reshape(v,n,m))
flat(a)=vec(permutedims(a))
sc(v)=maximum(abs,v)==0 ? 1. : maximum(abs,v)
close(a,b,s)=length(a)==length(b)&&all(abs.(a.-b).<=5e-11*s+nextfloat(0.))
ortho(a,p)=maximum(abs,[sum(a[:,i].*a[:,j])-Float64(i==j) for i in 1:p,j in 1:p])<1e-10
@testset "wide SVD/PCA independent fixtures" begin
 for f in readdir(joinpath(@__DIR__,"fixtures"),join=true)
   startswith(basename(f),"wide-svd-pca-depth-")||continue
   for l in eachline(f)
     x=split(l,'|');m,n=parse(Int,x[2]),parse(Int,x[3]);p=min(m,n);A=mat(arr(x[4]),m,n);s=sc(A)
     if x[1]=="S"
       rt,k=parse(Float64,x[5]),parse(Int,x[6]);g=economy_svd(A,rt);t=truncated_economy_svd(A,k,rt)
       @test size(g.left)==(m,p);@test size(g.right)==(n,p);@test ortho(g.left,p);@test ortho(g.right,p)
       @test close(g.singularValues,arr(x[9]),s);@test g.rankAmbiguous==(x[8]=="1")
       if !g.rankAmbiguous;@test g.rank==parse(Int,x[7]);end
       @test all(==(0),g.effectiveSingularValues[g.rank+1:end]);@test t.componentsUsed==min(k,g.rank)
       residual=foldl(hypot,A./s.-t.matrix./s;init=0.);target=parse(Float64,x[10]);@test close([residual,t.residualNorm/s],[target,target],1.);@test t.energyDiscrepancy<1e-10
     else
       g=economy_pca(A,parse(Int,x[6]),x[5]=="1");std=arr(x[9]);v=arr(x[11]);cov=arr(x[12]);s2=parse(Float64,x[14])
       @test g.rank==parse(Int,x[7]);@test close(g.mean,arr(x[8]),s);@test close(g.standardDeviation,std,sc(std));@test g.constantColumns==Bool.(arr(x[10]));@test close(g.explainedVariance,v,sc(v));@test close(flat(g.covariance),cov,sc(cov));@test size(g.components)==(n,p);@test ortho(g.components,p);@test close([g.residualNorm/s2],[parse(Float64,x[13])],1.);@test g.energyDiscrepancy<1e-10
     end
   end
 end
end
@testset "cap and typed guards" begin
 A=[j==i||j==i+16 ? 17-i : 0 for i in 1:16,j in 1:128];g=economy_svd(A);t=truncated_economy_svd(A,UInt8(3));@test g.rank==16;@test g.transposed;@test ortho(g.left,16);@test ortho(g.right,16);@test close(g.singularValues,[sqrt(2)*(17-i) for i in 1:16],32);@test t.energyDiscrepancy<1e-10
 h=economy_svd(permutedims(A));@test !h.transposed;@test close(h.singularValues,g.singularValues,32)
 z=economy_svd(zeros(2,3));@test z.rank==0;@test ortho(z.left,2);@test ortho(z.right,2)
 @test economy_svd([1. 0 0;0 1e-12 0]).rankAmbiguous
 x=economy_pca([1 2 8 0;2 6 8 1;3 10 8 2],1,true);@test x.constantColumns==[false,false,true,false];@test close([x.covariance[i,i] for i in 1:4],[1,1,0,1],1);@test close(x.standardDeviation,[1,4,0,1],4)
 y=economy_pca([1e-160 2e-160 4e-160;2e-160 3e-160 4e-160;3e-160 4e-160 4e-160],1,true);@test close([y.covariance[i,i] for i in 1:3],[1,1,0],1)
 for a in (zeros(0,0),reshape([Inf],1,1),reshape([true],1,1),reshape([1e101],1,1),reshape([1e-201],1,1),[1 1e-101],zeros(17,17),zeros(1,129))
    @test_throws ArgumentError economy_svd(a)
 end
 @test_throws ArgumentError economy_svd(ones(1,1),1e-13)
 @test_throws ArgumentError truncated_economy_svd([1 2],2)
 @test_throws ArgumentError truncated_economy_svd([1 2],typemin(Int))
 @test_throws ArgumentError truncated_economy_svd([1 2],typemax(UInt))
 @test_throws ArgumentError economy_pca([1 2],0)
 @test_throws ArgumentError economy_pca(reshape([1,2],2,1),1,1)
 @test_throws ArgumentError economy_pca(reshape([1e-160,2e-160],2,1),1,false)
 @test economy_svd(reshape([typemin(Int64)],1,1)).singularValues==[abs(Float64(typemin(Int64)))]
 @test economy_svd(reshape([typemax(UInt64)],1,1)).singularValues==[Float64(typemax(UInt64))]
 @test_throws ArgumentError economy_svd(reshape([big"1e-300"],1,1))
 repeated=[2 0 0;0 2 0];@test economy_svd(repeated).basisAmbiguous;@test truncated_economy_svd(repeated,1).selectionAmbiguous
 image=[1+i*j+i*i*(j%7) for i in 0:15,j in 0:63];low=truncated_economy_svd(image,1);full=truncated_economy_svd(image,3)
 @test full.rank==3;@test full.relativeResidual<1e-10;@test low.relativeResidual>full.relativeResidual+1e-4
end
