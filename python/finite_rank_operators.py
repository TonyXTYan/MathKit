"""Exact finite-rank polynomial integral operators in shifted Legendre coordinates."""
from math import gcd
D=45045;D2=D*D;D3=D2*D
def _int(x,a,b):
    if type(x) is not int or not a<=x<=b:raise ValueError("bounded integer")
    return x
def _vec(v,n):
    if not isinstance(v,(list,tuple)) or len(v)!=n:raise ValueError("matching vector")
    return [_int(x,-1000,1000) for x in v]
def _q(a,b=1):
    g=gcd(a,b);return [str(a//g),str(b//g)]
def _apply(C,f,w):return [sum(c*x*y for c,x,y in zip(r,f,w)) for r in C]
def _norm(v,w):return sum(x*x*y for x,y in zip(v,w))
def _inner(a,b,w):return sum(x*y*z for x,y,z in zip(a,b,w))
def _hs(C,w):return sum(w[i]*w[j]*c*c for i,r in enumerate(C) for j,c in enumerate(r))
def _mismatch(C):return next(([i,j] for i in range(len(C)) for j in range(i+1,len(C)) if C[i][j]!=C[j][i]),None)
def _truncate(C,m):return [[c if i<m and j<m else 0 for j,c in enumerate(r)] for i,r in enumerate(C)]
def _subtract(A,B):return [[x-y for x,y in zip(a,b)] for a,b in zip(A,B)]
def _rows(C,f,w,a,nf):
    rows=[]
    for i,r in enumerate(C):
        cross=sum(w[j]*w[k]*(r[j]*f[k]-r[k]*f[j])**2 for j in range(len(r)) for k in range(j+1,len(r)))
        slack=_norm(r,w)*nf-a[i]**2
        if slack<0 or slack!=cross:raise ArithmeticError("Cauchy certificate failure")
        rows.append(cross)
    return rows

def finite_rank_operator(C,f,g,retained):
    if not isinstance(C,(list,tuple)):raise ValueError("square kernel")
    n=_int(len(C),1,8);A=[_vec(r,n) for r in C];f=_vec(f,n);g=_vec(g,n);retained=_int(retained,0,n)
    w=[D//(2*i+1) for i in range(n)];B=list(zip(*A));T=_truncate(A,retained);R=_subtract(A,T)
    af,ag,tf,rf=_apply(A,f,w),_apply(B,g,w),_apply(T,f,w),_apply(R,f,w)
    nf,ng=_norm(f,w),_norm(g,w);lhs,rhs=_inner(g,af,w),_inner(ag,f,w);ha,ht,hr=_hs(A,w),_hs(T,w),_hs(R,w)
    na,nr=_norm(af,w),_norm(rf,w);rows,rrows=_rows(A,f,w,af,nf),_rows(R,f,w,rf,nf);sa,sr=ha*nf-na,hr*nf-nr
    truncation=[_hs(_subtract(A,_truncate(A,m)),w) for m in range(n+1)]
    if lhs!=rhs or ha!=ht+hr or any(v!=x+y for v,x,y in zip(af,tf,rf)) or sa!=_inner(rows,[1]*n,w) or sr!=_inner(rrows,[1]*n,w) or any(y>x for x,y in zip(truncation,truncation[1:])) or truncation[-1]!=0:raise ArithmeticError("operator certificate failure")
    diff,tdiff=_mismatch(A),_mismatch(T)
    return dict(dimension=n,basis="shifted-legendre-L2-0-1",retained=retained,weights=[_q(v,D) for v in w],inputNormSquared=_q(nf,D),testNormSquared=_q(ng,D),
      action=[_q(v,D) for v in af],adjointAction=[_q(v,D) for v in ag],retainedAction=[_q(v,D) for v in tf],residualAction=[_q(v,D) for v in rf],
      pairing=_q(lhs,D2),adjointPairing=_q(rhs,D2),selfAdjoint=diff is None,selfAdjointMismatch=diff,retainedSelfAdjoint=tdiff is None,
      hilbertSchmidtSquared=_q(ha,D2),retainedHilbertSchmidtSquared=_q(ht,D2),residualHilbertSchmidtSquared=_q(hr,D2),actionNormSquared=_q(na,D3),residualActionNormSquared=_q(nr,D3),
      actionBoundSquared=_q(ha*nf,D3),residualBoundSquared=_q(hr*nf,D3),actionBoundSlack=_q(sa,D3),residualBoundSlack=_q(sr,D3),
      rowCauchySlacks=[_q(v,D2) for v in rows],residualRowCauchySlacks=[_q(v,D2) for v in rrows],truncationResidualHilbertSchmidtSquared=[_q(v,D2) for v in truncation],certificateValid=True)
