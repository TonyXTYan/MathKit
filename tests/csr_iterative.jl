using Test
include("../julia/csr_iterative.jl")
using .CsrIterative
v(s)=isempty(s) ? Float64[] : parse.(Float64,split(s,','))
vi(s)=isempty(s) ? Int[] : parse.(Int,split(s,','))
normv(x)=foldl(hypot,x;init=0.)
function csr(a)
    p=[0];c=Int[];v=Float64[]
    for row in a
      for (j,x) in enumerate(row);if x!=0;push!(c,j-1);push!(v,x);end;end;push!(p,length(v))
    end
    (rows=length(a),cols=length(a[1]),rowPtr=p,columns=c,values=v)
end
@testset "sparse iterative depth" begin
 for line in eachline(joinpath(@__DIR__,"fixtures-csr-iterative.txt"))
    k,n,p,c,a,b,re,mi,tol,pre,status,ref=split(line,'|';keepempty=true);n=parse(Int,n)
    m=(rows=n,cols=n,rowPtr=vi(p),columns=vi(c),values=v(a));rhs=v(b)
    r=k=="G" ? csr_gmres(m,rhs,parse(Int,re),parse(Int,mi),parse(Float64,tol),pre) : csr_stationary(m,rhs,pre,parse(Int,mi),parse(Float64,tol))
    if status=="converged"
      @test r.status==status;x=v(ref);@test normv((r.solution.-x)./max(1e-300,normv(x)))<2e-6;@test r.trace[end].relativeResidual<=parse(Float64,tol)
      @test r.matvecs==(k=="G" ? 2 : 1)*r.iterations;@test length(r.trace)==r.iterations+1
    else;@test r.status!="converged";end
    @test abs(normv(r.residualVector)-r.trace[end].residual)<=2e-15*max(1e-290,r.trace[end].residual)
    if !isnothing(r.arnoldi)
     V,Z,H=r.arnoldi.basis,r.arnoldi.preconditionedBasis,r.arnoldi.hessenberg;@test length(Z)==length(H)
     sc=ldexp(1.,floor(Int,log2(maximum(abs,m.values;init=0.)==0 ? 1. : maximum(abs,m.values))))
     for (j,h) in enumerate(H)
      av=[sum((m.values[k]/sc*Z[j][m.columns[k]+1] for k=m.rowPtr[i]+1:m.rowPtr[i+1]),init=0.) for i=1:n]
      rec=[sum(h[i]*V[i][k] for i=1:min(length(h),length(V))) for k=1:n]
      @test normv(av.-rec)<=2e-10*max(1e-200,normv(av))
     end
     for i=1:length(V),j=1:i;@test abs(sum(V[i].*V[j])-(i==j ? 1 : 0))<1e-9;end
    end
 end
 @test csr_matvec_real(csr([[1e100,1,-1e100],[0,.25,0]]),[1,1,1])==[1.,.25]
 a=csr([[3.]]);r=csr_gmres(a,[1],1,4,1e-12);@test r.status=="converged";@test r.residualVector==[2.0^-54]
 z=csr([[0,0],[0,0]]);@test csr_gmres(z,[0,0]).status=="converged";@test csr_gmres(z,[1,0]).status=="breakdown"
 s=csr([[1,1],[1,1]]);@test csr_gmres(s,[2,2],2,20,1e-12).status=="converged";@test csr_gmres(s,[1,2],2,20,1e-12).status!="converged"
 d=csr([[-3,0],[0,2]]);@test csr_gmres(d,[1,2],UInt8(2),UInt8(20),1e-12,"diagonal").status=="converged";@test csr_gmres(d,[1,2],2,0).status=="iterationLimit"
 nd=csr([[0,1],[1,0]]);@test_throws ArgumentError csr_gmres(nd,[1,2],2,20,1e-8,"diagonal");@test_throws ArgumentError csr_stationary(nd,[1,2])
 @test_throws ArgumentError csr_gmres(csr([[1e-20,1],[1,1]]),[1,2],2,20,1e-8,"diagonal")
 @test_throws ArgumentError canonical_real_csr(merge(a,(values=[0.],)))
 @test_throws ArgumentError canonical_real_csr(merge(a,(values=[true],)))
 @test_throws ArgumentError csr_gmres(a,[1],typemax(UInt))
 @test_throws ArgumentError csr_gmres(a,[1],1,typemin(Int))
 @test_throws ArgumentError csr_gmres(a,[1],true)
 @test_throws ArgumentError csr_gmres(a,[1],1,1,0.)
end
