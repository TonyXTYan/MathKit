module SolverDifferentiation
include("pivoted_factorizations.jl")
using .PivotedFactorizations: solve_pivoted_lu
export differentiate_linear_solve
const EPS=eps(Float64)
function input(x)
 x isa Real && !(x isa Bool) && isfinite(x) && abs(x)<=1e50 && (iszero(x)||abs(x)>=1e-50) || throw(ArgumentError("bounded binary64 input"))
 y=Float64(x);isfinite(y)&&abs(y)<=1e50&&(y==0||abs(y)>=1e-50)||throw(ArgumentError("bounded stored input"));y
end
function vec(v,n)
 v isa AbstractVector && length(v)==n||throw(ArgumentError("matching vector"));Float64[input(x) for x in v]
end
function mat(a,n)
 a isa AbstractVector && length(a)==n||throw(ArgumentError("square matching matrix"));[vec(r,n) for r in a]
end
checked(x)=isfinite(x)&&abs(x)<=1e200&&(x==0||abs(x)>=1e-200) ? x : throw(ArgumentError("unresolved numerical intermediate"))
output(x)=isfinite(x)&&abs(x)<=1e100&&(x==0||abs(x)>=1e-100) ? x : throw(ArgumentError("unresolved numerical output"))
maxabs(v)=maximum(abs,v;init=0.)
norminf(a)=maximum(sum(abs,r) for r in a)
transpose(a)=[[r[i] for r in a] for i in eachindex(a[1])]
function terms(pairs)
 exact=big(0)//1;mass=0.
 for (a,b) in pairs
  p=checked(a*b);a!=0&&b!=0&&p==0&&throw(ArgumentError("underflow product"))
  exact+=Rational{BigInt}(a)*Rational{BigInt}(b);mass=checked(mass+abs(p))
 end
 checked(Float64(exact)),mass
end
residual(A,x,b)=[terms(vcat([(b[i],1.)],[(-v,z) for (v,z) in zip(r,x)])) for (i,r) in enumerate(A)]
function estimate(A)
 n=length(A);scale=maximum(maxabs(r) for r in A);scale>0||throw(ArgumentError("zero matrix"));S=[r./scale for r in A]
 B=transpose([output.(solve_pivoted_lu(S,[i==j ? 1. : 0. for i in 1:n]).coefficients) for j in 1:n]);ST=transpose(S);BT=transpose(B)
 defect(X,Y)=norminf([[terms(vcat([(i==j ? 1. : 0.,1.)],[(-v,z) for (v,z) in zip(r,c)]))[1] for (j,c) in enumerate(transpose(Y))] for (i,r) in enumerate(X)])
 e,et=defect(S,B),defect(ST,BT);cond=max(norminf(S)*norminf(B),norminf(ST)*norminf(BT))
 isfinite(cond)&&cond<=1e6&&e<=1e-7&&et<=1e-7||throw(ArgumentError("unresolved matrix conditioning"))
 (;conditionIndicator=cond,inverseResidual=e,transposeInverseResidual=et,inverseNorm=norminf(B)/scale,transposeInverseNorm=norminf(BT)/scale)
end
function checkedsolve(A,b,condition,invnorm,invres,rhserr=0.)
 n=length(A);r=solve_pivoted_lu(A,b);x=output.(r.coefficients);res=residual(A,x,b);rn=maxabs(first.(res));mass=maximum(last.(res))
 err=checked(invnorm/(1-invres)*(rn+8n*EPS*mass+rhserr)+64n*EPS*condition*maxabs(x))
 err>0&&err>1e-4maxabs(x)&&throw(ArgumentError("unresolved solve forward sensitivity"))
 (;x,error=err,relativeResolved=abs.(x).>100err,backwardError=r.backwardError,growthFactor=r.factor.growthFactor,residualInf=rn,cancellationRisk=r.cancellationRisk)
end
function direction(dA,x,db,xe)
 n=length(x);rr=residual(dA,x,db);rhs=output.(first.(rr));err=checked(maximum(8n*EPS*p[2] for p in rr)+norminf(dA)*xe)
 err>0&&err>1e-5maxabs(rhs)&&throw(ArgumentError("unresolved directional RHS cancellation"))
 (;rhs,error=err,relativeResolved=abs.(rhs).>100err)
end
function objective(g,x,e)
 z,m=terms(zip(g,x));ind=checked(sum(abs,g)*e+8length(g)*EPS*m)
 (;value=output(z),absoluteIndicator=ind,relativeResolved=abs(z)>100ind)
end
function differentiate_linear_solve(A,b,g,dA,db)
 A isa AbstractVector&&1<=length(A)<=16||throw(ArgumentError("dimension 1–16"));n=length(A);A=mat(A,n);b=vec(b,n);g=vec(g,n);dA=mat(dA,n);db=vec(db,n)
 AT=transpose(A);dAT=transpose(dA);c=estimate(A);ce=c.conditionIndicator;inn=c.inverseNorm;itn=c.transposeInverseNorm;ir=c.inverseResidual;itr=c.transposeInverseResidual
 x=checkedsolve(A,b,ce,inn,ir);l=checkedsolve(AT,g,ce,itn,itr);rhs=direction(dA,x.x,db,x.error);dx=checkedsolve(A,rhs.rhs,ce,inn,ir,rhs.error)
 lr=direction(dAT,l.x,zeros(n),l.error);dl=checkedsolve(AT,lr.rhs,ce,itn,itr,lr.error);xx,ll,ddx,ddl=x.x,l.x,dx.x,dl.x;xe,le,dxe,dle=x.error,l.error,dx.error,dl.error
 ga=[[output(-a*b) for b in xx] for a in ll];ge=[[checked(abs(a)*xe+abs(b)*le+le*xe+2EPS*abs(a*b)) for b in xx] for a in ll]
 hv=[[terms([(-ddl[i],xx[j]),(-ll[i],ddx[j])]) for j in 1:n] for i in 1:n];hvv=[output.(first.(r)) for r in hv]
 hve=[[checked(abs(ddl[i])*xe+abs(xx[j])*dle+dle*xe+abs(ll[i])*dxe+abs(ddx[j])*le+le*dxe+8n*EPS*hv[i][j][2]) for j in 1:n] for i in 1:n]
 ov,od,dual=objective(g,xx,xe),objective(g,ddx,dxe),objective(ll,rhs.rhs,0.)
 di=checked(dual.absoluteIndicator+maxabs(rhs.rhs)*n*le+maxabs(ll)*n*rhs.error+od.absoluteIndicator)
 flags(v,e)=[abs.(r).>100 .*s for (r,s) in zip(v,e)]
 (;dimension=n,condition=c,primal=x,adjoint=l,tangent=dx,adjointTangent=dl,tangentRhs=rhs,adjointTangentRhs=lr,objective=ov,directionalObjective=od,dualDirectionalObjective=dual.value,dualResidual=checked(od.value-dual.value),dualAbsoluteIndicator=di,
 gradientB=ll,gradientBAbsoluteIndicator=le,gradientBRelativeResolved=abs.(ll).>100le,gradientA=ga,gradientAAbsoluteIndicators=ge,gradientARelativeResolved=flags(ga,ge),
 hessianVectorB=ddl,hessianVectorBAbsoluteIndicator=dle,hessianVectorBRelativeResolved=abs.(ddl).>100dle,hessianVectorA=hvv,hessianVectorAAbsoluteIndicators=hve,hessianVectorARelativeResolved=flags(hvv,hve))
end
end
