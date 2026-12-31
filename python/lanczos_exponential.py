"""Exact bounded Taylor polynomial and symmetric reorthogonalized Krylov."""
from fractions import Fraction
from math import factorial,hypot,isfinite,frexp,ldexp
from sys import float_info
from .random_matrices import symmetric_eigen
def _integer(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi:raise ValueError("bounded integer")
    return x
def _rat(a,b=1):return str(Fraction(a,b))
def matrix_exp_taylor(A,p,q,degree):
    if not isinstance(A,(tuple,list)) or not 1<=len(A)<=4 or any(not isinstance(r,(tuple,list)) or len(r)!=len(A) for r in A):raise ValueError("bounded square matrix")
    a=[[_integer(x,-16,16) for x in r] for r in A];m=_integer(degree,0,12);P=_integer(p,-16,16);Q=_integer(q,1,16)
    if Q not in (1,2,4,8,16):raise ValueError("dyadic denominator")
    n=len(a);B=[[P*x for x in r] for r in a];M=max(sum(map(abs,r)) for r in B)
    if 2*M>Q:raise ValueError("argument infinity norm exceeds 1/2")
    D=Q**m*factorial(m);I=[[int(i==j) for j in range(n)] for i in range(n)];power=I;poly=[[D*x for x in r] for r in I];den=1
    for j in range(1,m+1):
        power=[[sum(x*B[k][i] for k,x in enumerate(r)) for i in range(n)] for r in power];den*=Q*j;c=D//den
        poly=[[x+c*power[i][k] for k,x in enumerate(r)] for i,r in enumerate(poly)]
    return dict(matrix=[[_rat(x,D) for x in r] for r in poly],argumentNormInfinity=_rat(M,Q),tailBound=_rat(M**(m+1)*(m+2),Q**m*factorial(m+1)*(Q*(m+2)-M)),degree=m)
EPS=float_info.epsilon
def _valid(x):
    return type(x) in (int,float) and abs(x)<=1e100 and (x==0 or abs(x)>=1e-200) and isfinite(x)
def _grow(e,x):
    q=x;out=[]
    for a in e:
        ss=q+a;b=ss-q;y=(q-(ss-b))+(a-b)
        if y!=0:out.append(y)
        q=ss
    if q!=0:out.append(q)
    return out
def _product(a,b):
    if a==0 or b==0:return 0.,0.
    p=a*b
    if not isfinite(p) or abs(p)<2.**-800:raise ValueError("unresolved tiny Krylov product")
    ca=134217729*a;ah=ca-(ca-a);al=a-ah;cb=134217729*b;bh=cb-(cb-b);bl=b-bh
    return p,al*bl-(((p-ah*bh)-al*bh)-ah*bl)
def _dot(a,b,ea=0.,eb=0.):
    e=[]
    for x,y in [*zip(a,b),(ea,eb)]:
        p,r=_product(x,y)
        if p!=0:e=_grow(e,p)
        if r!=0:e=_grow(e,r)
    s=sum(e,0.)
    if not isfinite(s) or (e and s==0):raise ValueError("unresolved Krylov expansion")
    return s
def _pow2(x):return ldexp(1.,frexp(x)[1]-1) if x else 1.
def _norm(a):return hypot(*a)
def _matvec(A,v):return [_dot(r,v) for r in A]
def _orth(rows):return _norm([_dot(r,s)-int(i==j) for i,r in enumerate(rows) for j,s in enumerate(rows)])
def symmetric_lanczos(A,start,k):
    if not isinstance(A,(tuple,list)) or not 1<=len(A)<=32 or type(k) is not int or not 1<=k<=min(8,len(A)):raise ValueError("bounded Lanczos dimensions")
    n=len(A)
    if any(not isinstance(r,(tuple,list)) or len(r)!=n or not all(map(_valid,r)) for r in A):raise ValueError("bounded matrix")
    a=[list(map(float,r)) for r in A]
    if any(a[i][j]!=a[j][i] for i in range(n) for j in range(n)):raise ValueError("stored symmetric matrix required")
    if not isinstance(start,(tuple,list)) or len(start)!=n or not all(map(_valid,start)):raise ValueError("bounded start")
    start=list(map(float,start));scale=_pow2(max(abs(x) for r in a for x in r));s0=max(map(abs,start));sc=_pow2(s0)
    if s0==0:raise ValueError("nonzero start required")
    S=[[x/scale for x in r] for r in a];v=[x/sc for x in start]
    if any(x!=0 and abs(S[i][j])<1e-100 for i,r in enumerate(a) for j,x in enumerate(r)) or any(x!=0 and abs(v[i])<1e-100 for i,x in enumerate(start)):raise ValueError("unresolved scale")
    vn=_norm(v);Q=[[x/vn for x in v]];AQ=[];betas=[];stop="iteration-limit"
    for j in range(k):
        aq=_matvec(S,Q[j]);AQ.append(aq);w=aq[:]
        for _ in range(2):
            for q in Q:
                c=_dot(q,w);w=[_dot([x],[1.],-c,y) for x,y in zip(w,q)]
        beta=_norm(w);threshold=64*n*EPS*max(1,_norm(aq))
        if not isfinite(beta):raise ValueError("nonfinite Krylov residual")
        if beta==0:stop="computed-zero-residual";break
        if beta<=threshold:stop="near-breakdown";break
        if j+1==k:break
        betas.append(beta);Q.append([x/beta for x in w])
    m=len(Q);H=[[0.]*m for _ in Q];asym=defect=0.
    for i in range(m):
        for j in range(i,m):
            x,y=_dot(Q[i],AQ[j]),_dot(Q[j],AQ[i]);asym=max(asym,abs(x-y));H[i][j]=H[j][i]=x
            if j>i+1:defect=max(defect,abs(x))
    orth=_orth(Q);tol=128*n*m*EPS
    if not isfinite(orth) or orth>tol or asym>tol:raise ValueError("unresolved Krylov basis")
    e=symmetric_eigen(H);ritz=e["values"];Y=e["vectors"];QY=[[_dot([q[i] for q in Q],[r[j] for r in Y]) for i in range(n)] for j in range(m)]
    rorth=_orth(QY)
    if not isfinite(rorth) or rorth>tol:raise ValueError("unresolved Ritz vectors")
    residual=[_norm([_dot(row,q,-ritz[j],q[i]) for i,row in enumerate(S)]) for j,q in enumerate(QY)];rnorm=[_norm(q) for q in QY]
    values=[x*scale for x in ritz];near=[x/y for x,y in zip(residual,rnorm)]
    if any(not isfinite(x) or (ritz[i]!=0 and abs(x)<float_info.min) for i,x in enumerate(values)) or not all(map(isfinite,near)):raise ValueError("unresolved physical Ritz value")
    return dict(scale=scale,basisDimension=m,basis=[list(r) for r in zip(*Q)],projected=H,betas=betas,terminalBeta=beta,breakdownThreshold=threshold,stopReason=stop,basisOrthogonality=orth,projectedAsymmetry=asym,tridiagonalDefect=defect,
        values=values,valuesScaled=ritz,ritzVectors=[list(r) for r in zip(*QY)],ritzOrthogonality=rorth,ritzVectorNorms=rnorm,residualNormsScaled=residual,spectralNeighborhoodScaled=near)
