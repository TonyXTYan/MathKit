using Test
include("../julia/integral_equations.jl")
using .IntegralEquations
arr(s)=parse.(Float64,split(s,","))
mat(s)=arr.(split(s,";"))
normc(a)=maximum(abs,a;init=0.)
near(a,b,s,tol=5e-10)=length(a)==length(b)&&normc(a.-b)<=tol*max(s,1e-300)
@testset "74 independent stored-input second-kind references" begin
 count=0
 for p in filter(x->startswith(x,"integral-equations-"),readdir("tests/fixtures")),line in readlines(joinpath("tests/fixtures",p))
  q=split(line,"|");causal=q[1]=="V";T=parse(Float64,q[2]);lam=parse(Float64,q[3]);K=mat(q[4]);f=arr(q[5]);u=arr(q[6]);c=arr(q[7]);cq,cond=arr(q[8]);diag=arr(q[9]);z=(causal ? volterra_trapezoid : fredholm_trapezoid)(K,f,T,lam);count+=1
  @test z.resolved;@test near(z.values,u,normc(u));@test near(z.correction,c,normc(c));@test near([z.contractionQ],[cq],abs(cq));@test near([r[i] for (i,r) in enumerate(z.matrix)],diag,normc(diag));@test z.conditionMetric>=cond*(1-1e-8)
  if !causal&&z.weakIterations==0&&z.conditionMetricKind!="exact-identity";@test near([z.conditionMetric],[cond],cond,1e-7);end
  @test z.backwardResidual<=64*length(f)*eps(Float64);@test (z.contractiveErrorIndicator!==nothing)==(cq<1-64*length(f)*eps(Float64))
 end
 @test count==74
end
function manufactured(n,causal)
 x=[i/n for i in 0:n];K=[[a+2*b+a*b for b in (causal ? x[1:i] : x)] for (i,a) in enumerate(x)]
 f=[begin e=causal ? v : 1.;A=e+e*e/2+e^3/3;B=e*e/2+e^3/3+e^4/4;1+v+v*v-.125*(v*A+(2+v)*B) end for v in x]
 K,f,[1+v+v*v for v in x]
end
@testset "manufactured continuum refinement and causal exponential" begin
 for causal in (false,true)
  prev=Inf
  for n in [4,8,16,32,64]
   K,f,ex=manufactured(n,causal);z=(causal ? volterra_trapezoid : fredholm_trapezoid)(K,f,1,.125);@test z.resolved;er=normc(z.values.-ex);@test prev>3.5*er;prev=er
  end
  @test prev<1e-4
 end
 prev=Inf
 for n in [4,8,16,32,64]
  z=volterra_trapezoid([ones(i) for i in 1:n+1],ones(n+1),1,.5);er=abs(z.values[end]-exp(.5));@test prev>3.5*er;prev=er
 end
 @test prev<1e-5
end
@testset "exact identity, weak contraction and typed guards" begin
 f=[1e99,1e-100,-1e99,0.];k=[ones(4) for _ in f]
 for z in (fredholm_trapezoid(k,f,1,0),volterra_trapezoid([r[1:i] for (i,r) in enumerate(k)],f,1,0));@test z.values==f;@test z.residualInfinity==0;end
 z=fredholm_trapezoid([fill(1e-100,5) for _ in 1:5],fill(1e100,5),1,1e-100);@test z.resolved;@test z.weakIterations==3;@test !z.correctionVisible;@test near(z.correction,fill(1e-100,5),1e-100,2e-15);@test z.residualInfinity==1e-100
 k=[zeros(3) for _ in 1:3];k[1][1]=2.0^-30;@test fredholm_trapezoid(k,ones(3)).weakIterations==3;k[1][1]=nextfloat(2.0^-30);@test fredholm_trapezoid(k,ones(3)).weakIterations==0;k[1][1]=2.0^-30;k[1][2]=1e-100;@test !fredholm_trapezoid(k,ones(3)).resolved
 @test !fredholm_trapezoid([ones(5) for _ in 1:5],ones(5),1,1).resolved;k=[zeros(i) for i in 1:5];k[3][3]=8;@test !volterra_trapezoid(k,ones(5)).resolved
 @test_throws ArgumentError fredholm_trapezoid([ones(3) for _ in 1:3],ones(3),1,1e-101)
 for t in (true,typemax(UInt64),typemin(Int64))
  @test_throws ArgumentError fredholm_trapezoid([ones(3) for _ in 1:3],ones(3),t,1)
 end
 @test fredholm_trapezoid([ones(3) for _ in 1:3],ones(3),UInt8(1),Int8(0)).resolved
end
