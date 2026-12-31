"""Checked differentiation through the actual bounded pivoted LU solver."""
import math,sys
from fractions import Fraction
from .pivoted_factorizations import solve_pivoted_lu
EPS=sys.float_info.epsilon
def _input(x):
    if type(x) not in (int,float) or abs(x)>1e50 or not math.isfinite(x) or (x and abs(x)<1e-50):raise ValueError("bounded binary64 input")
    return float(x)
def _vec(v,n):
    if not isinstance(v,(list,tuple)) or len(v)!=n:raise ValueError("matching vector")
    return [_input(x) for x in v]
def _mat(a,n):
    if not isinstance(a,(list,tuple)) or len(a)!=n:raise ValueError("square matching matrix")
    return [_vec(r,n) for r in a]
def _checked(x):
    if not math.isfinite(x) or abs(x)>1e200 or (x!=0 and abs(x)<1e-200):raise ValueError("unresolved numerical intermediate")
    return x
def _output(x):
    if not math.isfinite(x) or abs(x)>1e100 or (x!=0 and abs(x)<1e-100):raise ValueError("unresolved numerical output")
    return x
def _maxabs(v):return max(map(abs,v),default=0.)
def _norm(A):return max(sum(map(abs,r)) for r in A)
def _transpose(A):return [list(r) for r in zip(*A)]
def _terms(pairs):
    # Exact stored binary64 product sums, converted once; same bounded domain.
    exact=Fraction(0);mass=0.
    for a,b in pairs:
        p=_checked(a*b)
        if a and b and p==0:raise ValueError("underflow product")
        exact+=Fraction(a)*Fraction(b);mass=_checked(mass+abs(p))
    return _checked(float(exact)),mass
def _residual(A,x,b):return [_terms([(b[i],1.)]+[(-v,z) for v,z in zip(r,x)]) for i,r in enumerate(A)]
def _estimate(A):
    n=len(A);scale=max(_maxabs(r) for r in A)
    if scale==0:raise ValueError("zero matrix")
    S=[[v/scale for v in r] for r in A];B=_transpose([list(map(_output,solve_pivoted_lu(S,[float(i==j) for i in range(n)])['coefficients'])) for j in range(n)]);ST=_transpose(S);BT=_transpose(B)
    def defect(X,Y):
        return _norm([[_terms([(float(i==j),1.)]+[(-v,z) for v,z in zip(r,c)])[0] for j,c in enumerate(_transpose(Y))] for i,r in enumerate(X)])
    e,et=defect(S,B),defect(ST,BT);cond=max(_norm(S)*_norm(B),_norm(ST)*_norm(BT))
    if not math.isfinite(cond) or cond>1e6 or e>1e-7 or et>1e-7:raise ValueError("unresolved matrix conditioning")
    return dict(conditionIndicator=cond,inverseResidual=e,transposeInverseResidual=et,inverseNorm=_norm(B)/scale,transposeInverseNorm=_norm(BT)/scale)
def _solve(A,b,condition,invnorm,invres,rhs_error=0.):
    n=len(A);r=solve_pivoted_lu(A,b);x=list(map(_output,r['coefficients']));res=_residual(A,x,b);rn=_maxabs([z[0] for z in res]);mass=max(z[1] for z in res)
    err=_checked(invnorm/(1-invres)*(rn+8*n*EPS*mass+rhs_error)+64*n*EPS*condition*_maxabs(x))
    if err>0 and err>1e-4*_maxabs(x):raise ValueError("unresolved solve forward sensitivity")
    return dict(x=x,error=err,relativeResolved=[abs(v)>100*err for v in x],backwardError=r['backwardError'],growthFactor=r['factor']['growthFactor'],residualInf=rn,cancellationRisk=r['cancellationRisk'])
def _rhs(dA,x,db,xe):
    n=len(x);rr=[_terms([(db[i],1.)]+[(-v,z) for v,z in zip(r,x)]) for i,r in enumerate(dA)];rhs=[_output(v) for v,_ in rr]
    err=_checked(max(8*n*EPS*m for _,m in rr)+_norm(dA)*xe)
    if err>0 and err>1e-5*_maxabs(rhs):raise ValueError("unresolved directional RHS cancellation")
    return dict(rhs=rhs,error=err,relativeResolved=[abs(v)>100*err for v in rhs])
def _objective(g,x,e):
    z,m=_terms(zip(g,x));ind=_checked(sum(map(abs,g))*e+8*len(g)*EPS*m)
    return dict(value=_output(z),absoluteIndicator=ind,relativeResolved=abs(z)>100*ind)
def differentiate_linear_solve(A,b,g,dA,db):
    if not isinstance(A,(list,tuple)) or not 1<=len(A)<=16:raise ValueError("dimension 1–16")
    n=len(A);A=_mat(A,n);b=_vec(b,n);g=_vec(g,n);dA=_mat(dA,n);db=_vec(db,n)
    AT=_transpose(A);dAT=_transpose(dA);c=_estimate(A);ce=c['conditionIndicator'];inn=c['inverseNorm'];intn=c['transposeInverseNorm'];ir=c['inverseResidual'];itr=c['transposeInverseResidual']
    x=_solve(A,b,ce,inn,ir);l=_solve(AT,g,ce,intn,itr);rhs=_rhs(dA,x['x'],db,x['error']);dx=_solve(A,rhs['rhs'],ce,inn,ir,rhs['error'])
    lr=_rhs(dAT,l['x'],[0.]*n,l['error']);dl=_solve(AT,lr['rhs'],ce,intn,itr,lr['error']);xx,ll,ddx,ddl=x['x'],l['x'],dx['x'],dl['x'];xe,le,dxe,dle=x['error'],l['error'],dx['error'],dl['error']
    ga=[[_output(-a*b) for b in xx] for a in ll];ge=[[_checked(abs(a)*xe+abs(b)*le+le*xe+2*EPS*abs(a*b)) for b in xx] for a in ll]
    hv=[[_terms([(-ddl[i],xx[j]),(-ll[i],ddx[j])]) for j in range(n)] for i in range(n)];hvv=[[_output(z) for z,m in r] for r in hv]
    hve=[[_checked(abs(ddl[i])*xe+abs(xx[j])*dle+dle*xe+abs(ll[i])*dxe+abs(ddx[j])*le+le*dxe+8*n*EPS*hv[i][j][1]) for j in range(n)] for i in range(n)]
    ov,od,dual=_objective(g,xx,xe),_objective(g,ddx,dxe),_objective(ll,rhs['rhs'],0.)
    di=_checked(dual['absoluteIndicator']+_maxabs(rhs['rhs'])*n*le+_maxabs(ll)*n*rhs['error']+od['absoluteIndicator'])
    def flags(v,e):return [[abs(x)>100*y for x,y in zip(r,s)] for r,s in zip(v,e)]
    return dict(dimension=n,condition=c,primal=x,adjoint=l,tangent=dx,adjointTangent=dl,tangentRhs=rhs,adjointTangentRhs=lr,objective=ov,directionalObjective=od,dualDirectionalObjective=dual['value'],dualResidual=_checked(od['value']-dual['value']),dualAbsoluteIndicator=di,
      gradientB=ll,gradientBAbsoluteIndicator=le,gradientBRelativeResolved=[abs(v)>100*le for v in ll],gradientA=ga,gradientAAbsoluteIndicators=ge,gradientARelativeResolved=flags(ga,ge),
      hessianVectorB=ddl,hessianVectorBAbsoluteIndicator=dle,hessianVectorBRelativeResolved=[abs(v)>100*dle for v in ddl],hessianVectorA=hvv,hessianVectorAAbsoluteIndicators=hve,hessianVectorARelativeResolved=flags(hvv,hve))
