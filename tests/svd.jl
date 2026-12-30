using Test
include("../julia/svd.jl")
using .SmallSVD
rowflat(a)=vec(permutedims(a))
mag(a)=maximum(abs,a;init=1e-300)
near(a,b,scale,tol=5e-9)=isfinite(a)&&abs(a-b)<=tol*max(1e-300,abs(b),scale)
matched(a,b,scale)=length(a)==length(b)&&all(near.(a,b,scale))
normc(a)=foldl(hypot,a;init=0.)
dotc(a,b)=sum(a.*b;init=0.)
function orth(a,n)
    all(near(dotc(a[:,i],a[:,j]),i==j ? 1. : 0.,1.,1e-10) for i in 1:n,j in 1:n)
end
function runfixture(k,a,e)
    m,n=Int.(a[1:2]);start=k in ("truncate","pca") ? 5 : 4
    x=permutedims(reshape(a[start:start+m*n-1],n,m));rest=a[start+m*n:end];scale=normc(x);j=1
    take(n)=begin v=e[j:j+n-1];j+=n;v end
    scalar()=only(take(1))
    if k=="svd"
        r=small_svd(x,a[3]);@test r.rank==scalar();want=take(n);spec=mag(want)
        @test matched(r.singularValues,want,spec)
        @test near(r.rankThreshold,a[3]*r.singularValues[1],spec)
        @test (r.rank==0 ? r.conditionEstimate===nothing : near(r.conditionEstimate,r.singularValues[1]/r.singularValues[r.rank],1))
        @test orth(r.left,r.rank)&&orth(r.right,n)
        @test r.sweeps<64&&near(r.orthogonalityError,0,1,1e-10)
        @test all(near(dotc(x[i,:],r.right[:,p]),r.left[i,p]*r.singularValues[p],spec,1e-10) for i in 1:m,p in 1:r.rank)
        approx=[sum((r.left[i,p]*r.singularValues[p]*r.right[j,p] for p in 1:r.rank);init=0.) for i in 1:m,j in 1:n]
        res=normc(x.-approx);@test near(r.residualNorm,res,spec,1e-10)
        @test near(res,normc(want[r.rank+1:end]),spec,1e-10)
    elseif k=="truncate"
        r=truncated_svd(x,Int(a[3]),a[4]);@test r.rank==scalar();@test r.componentsUsed==scalar()
        @test matched(r.singularValues,take(n),scale)
        @test near(r.residualNorm,scalar(),scale)
        @test near(r.tailEnergy,scalar(),scale^2)
        @test near(normc(x.-r.matrix),r.residualNorm,scale)
    elseif k=="pca"
        r=principal_components(x,Int(a[3]),a[4]);@test r.rank==scalar();@test r.componentsUsed==scalar()
        mean=take(n);cov=take(n*n);variance=take(n);ratio=take(n);res=scalar()
        @test matched(r.mean,mean,mag(mean))
        @test matched(rowflat(r.covariance),cov,mag(cov))
        @test matched(r.explainedVariance,variance,mag(variance))
        @test matched(r.explainedVarianceRatio,ratio,1)
        @test near(r.residualNorm,res,sqrt(m*maximum(variance;init=0.)))
        @test r.zeroVariance==Bool(scalar())
        @test orth(r.components,n)&&near(r.orthogonalityError,0,1,1e-10)
        @test all(near(dotc(r.covariance[i,:],r.components[:,j]),r.explainedVariance[j]*r.components[i,j],mag(cov),1e-9) for i in 1:n,j in 1:n)
        @test near(sum(r.explainedVariance),sum(r.covariance[i,i] for i in 1:n),mag(variance))
    elseif k=="fit"
        r=least_squares_fit(x,rest,a[3]);@test r.rank==scalar();c=take(n);f=take(m);res=take(m);rn=scalar()
        @test matched(r.coefficients,c,mag(c))
        @test matched(r.fitted,f,mag(rest))
        @test matched(r.residual,res,mag(rest))
        @test near(r.residualNorm,rn,normc(rest))
        s=small_svd(x,a[3]);@test all(near(dotc(r.coefficients,s.right[:,j]),0,mag(c),1e-10) for j in s.rank+1:n)
        @test near(normc(r.normalResidual),0,scale*normc(rest),1e-9)
    elseif k=="step"
        r=least_squares_step(x,rest[1:m],rest[m+1:end],a[3])
        @test matched(r.gradient,take(n),max(1,mag(r.gradient)))
        @test matched(r.next,take(n),max(1,mag(r.next)))
        @test near(r.loss,scalar(),1)
        @test near(r.nextLoss,scalar(),1)
        safe=scalar()
        @test (safe==-1 ? r.safeMaxRate===nothing : near(r.safeMaxRate,safe,safe))
        @test r.safeStep==Bool(scalar())
        @test !r.safeStep||r.nextLoss<=r.loss+1e-12
    else
        error(k)
    end
end
@testset "Independent numerical fixtures" begin
    for line in eachline(joinpath(@__DIR__,"linear-algebra/svd-fixtures.txt"))
        k,a,e=split(line,"|");runfixture(k,parse.(Float64,split(a,",")),parse.(Float64,split(e,",")))
    end
end
@testset "Rank, descent and domain" begin
    s=small_svd([1. 0.;0. 1e-10]);@test s.rank==2;@test near(s.singularValues[2],1e-10,1e-10,1e-12)
    @test small_svd([1. 0.;0. 1e-13]).rank==1
    r=least_squares_fit([1. 2.;2. 4.;3. 6.],[1.,2.,3.]);@test matched(r.coefficients,[.2,.4],1)
    a=[1. 1.;1. 2.;1. 3.];b=[3.,5.,7.];w=[0.,0.];prev=Inf;monotonic=true
    for _ in 1:1000
        r=least_squares_step(a,b,w,.15);monotonic&=(r.nextLoss<=r.loss+1e-12&&r.loss<=prev+1e-12);prev=r.loss;w=r.next
    end
    @test monotonic
    @test matched(w,[1.,2.],1)
    r=least_squares_step(a,b,[0.,0.],1.);@test r.nextLoss>r.loss
    @test_throws ArgumentError small_svd(zeros(0,0))
    @test_throws ArgumentError small_svd([1. 2.])
    @test_throws ArgumentError small_svd([NaN;;])
    @test_throws ArgumentError small_svd([1e101;;])
    @test_throws ArgumentError small_svd([1e-101;;])
    @test_throws ArgumentError small_svd([1.;;],1e-13)
    @test_throws ArgumentError truncated_svd([1.;;],2)
    @test_throws ArgumentError principal_components([1.;;],1)
    @test_throws ArgumentError least_squares_fit([1.;;],[])
    @test_throws ArgumentError least_squares_step([1.;;],[1.],[0.],-1.)
    @test_throws ArgumentError least_squares_step([1e-101;;],[0.],[0.],0.)
    @test_throws ArgumentError least_squares_step([1e100;;],[1.],[1e100],1.)
    p=principal_components([1e16 0.;1e16+2 2.;1e16+4 4.],1)
    @test matched(rowflat(p.covariance),[4.,4.,4.,4.],4)
    @test p.rank==1
    p=principal_components([2. 3.;2. 3.],1)
    @test p.zeroVariance&&p.rank==0
end

@testset "Cancellation-sensitive moments and residuals" begin
    a=ones(3,1);z=1e100
    strict(x,y)=isapprox(x,y;rtol=1e-14,atol=0)
    for b in ([z,1.,-z],[z,-z,1.],[1.,z,-z],[1.,-z,z],[-z,z,1.],[-z,1.,z])
        f=least_squares_fit(a,b);g=least_squares_step(a,b,[0.],.5)
        @test strict(f.coefficients[1],1/3);@test abs(f.normalResidual[1])<1e-14
        @test strict(g.gradient[1],-1/3);@test strict(g.next[1],1/6)
        x=reshape(b,3,1);p=principal_components(x,1)
        @test strict(p.mean[1],1/3);@test strict(p.scores[findfirst(==(1.),b),1],2/3)
        @test p.reconstructed==x;@test p.residualNorm==0
    end
    g=least_squares_step(a,[z,0.,-z],[1.],.5);@test g.gradient==[1.];@test g.next==[.5]
    d=2.0^-27;h=least_squares_step(reshape([1+d,1.],2,1),[1-d,-1.],[0.],.5)
    @test strict(h.gradient[1],2.0^-55);@test strict(h.next[1],-2.0^-56)
    p=principal_components([z 0.;1. 1.;-z 0.],2)
    @test strict(p.covariance[1,2],1/3);@test strict(p.covariance[2,1],1/3);@test p.reconstructed[2,1]==1
    x=reshape([1e16,1e16+2],2,1);@test principal_components(x,1).reconstructed==x
    @test strict(small_svd([z 0.;0. 1e-300]).residualNorm,1e-300)
    @test_throws ArgumentError least_squares_step([1.;;],[1e-300],[0.],1.)
end
