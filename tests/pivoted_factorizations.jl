using Test,LinearAlgebra
include("../julia/pivoted_factorizations.jl");using .PivotedFactorizations
arr(s)=parse.(Float64,split(s,','));rows(a,n)=[a[i:i+n-1] for i in 1:n:length(a)]
matrix(A)=reduce(vcat,permutedims.(A))
near(a,b,t)=norm(a-b)<=t*max(1.,norm(b))
function verify(A,f,qr)
    S=matrix(A)./f.scale;m,n=size(S);k=min(m,n);L=matrix(qr ? f.Q : f.L);U=matrix(qr ? f.R : f.U);p=f.permutation.+1
    @test sort(p)==collect(1:(qr ? n : m))
    @test near(L*U,qr ? S[:,p] : S[p,:],2e-12)
    @test f.factorResidual<2e-12
    if qr;@test near(L'*L,Matrix{Float64}(I,k,k),2e-12);@test f.orthogonalityResidual<2e-12;end
end
@testset "Independent fixture factors and solves" begin
 cases=0
 for f in readdir(joinpath(@__DIR__,"fixtures"),join=true)
    startswith(basename(f),"pivoted-factorizations-")||continue
    for line in eachline(f)
        cases+=1;p=split(line,'|');m,n=parse(Int,p[2]),parse(Int,p[3]);tol=parse(Float64,p[4]);A=rows(arr(p[5]),n)
        if p[1]=="q"
            g=pivoted_qr(A,tol);verify(A,g,true);@test g.ambiguous==(p[7]=="1");if !g.ambiguous;@test g.rank==parse(Int,p[6]);end
        elseif p[1]=="u"
            g=pivoted_lu(A,tol);verify(A,g,false);@test g.fullRank==(p[6]=="1");@test g.ambiguous==(p[7]=="1")
        else
            b=arr(p[6]);g=p[7]=="ls" ? least_squares_qr(A,b,tol) : solve_pivoted_lu(A,b,tol);ref=arr(p[8]);bs=maximum(abs,b);bs==0&&(bs=1.);ratio=bs/g.factor.scale
            @test near(g.coefficients./ratio,ref./ratio,parse(Float64,p[9]))
            S=matrix(A)./g.factor.scale;B=b./bs;xs=g.coefficients./ratio;r=B-S*xs;den=norm(S)*norm(xs)+norm(B)
            @test abs(g.normalizedResidual-(den==0 ? 0. : norm(r)/den))<2e-12
        end
    end
 end
 @test cases==163
end
@testset "bounds and cancellation" begin
 p=Int64(2)^53
 for sg in (1,-1)
    a=[[sg*p,0],[0,sg*(p+1)]];f=pivoted_qr(a)
    @test f.permutation==[0,1];@test f.scale==Float64(p);@test near(least_squares_qr(a,[p+1,-p]).coefficients,[sg,-sg],1e-12)
 end
 ort=least_squares_qr([[1],[0]],[0,1]);@test ort.normalizedResidual==1;@test ort.backwardError===nothing;@test ort.orthogonalityResidual==0
 for n in (16,32,64)
    a=[[j==n||i==j ? 1 : i>j ? -1 : 0 for j in 1:n] for i in 1:n];b=sum.(a)
    @test pivoted_lu(a).growthFactor==2.0^(n-1)
    if n==16;@test near(solve_pivoted_lu(a,b).coefficients,ones(n),1e-8);else;@test_throws ArgumentError solve_pivoted_lu(a,b);end
 end

 i=[[1,0],[0,1]];@test pivoted_qr(i).permutation==[0,1]
 @test pivoted_qr(((UInt8(1),Int8(0)),(Int8(0),UInt8(1)))).permutation==[0,1]
 @test_throws ArgumentError least_squares_qr([[1,1],[2,2],[3,3]],[1,2,3])
 @test_throws ArgumentError least_squares_qr([[1] for _ in 1:4],[1e100,1,1,-1e100])
 @test solve_pivoted_lu([[1,1],[0,1]],[1,1]).cancellationRisk
 @test least_squares_qr(i,[0,0]).coefficients==[0,0]
 for (sa,sb) in ((1e-100,1e100),(1e100,1e-100)), solve in (solve_pivoted_lu,least_squares_qr)
    @test near(solve([[sa,0],[0,sa]],[sb,-sb]).coefficients./(sb/sa),[1.,-1.],1e-12)
 end
 for a in ([],[[1],[2,3]],[[NaN]],[[Inf]],[[nextfloat(0.)]],[[1e100,1e-100]],[[1] for _ in 1:129],((true,),))
    @test_throws ArgumentError pivoted_qr(a)
 end
 for t in (0,-1,NaN,.51);@test_throws ArgumentError pivoted_qr(i,t);end
 A=[[i==j ? 1. : j==i+1 ? .125 : i==j+1 ? -.125 : 0. for j in 1:128] for i in 1:128]
 verify(A,pivoted_qr(A),true);verify(A,pivoted_lu(A),false)
end
