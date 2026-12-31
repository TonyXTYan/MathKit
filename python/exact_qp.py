"""Exact small strictly convex box/simplex QP, explicit #101 RREF."""
from fractions import Fraction as F
from math import lcm
import re
from .exact_linear import exact_linear_system
def integer(x,a,b):
    if type(x) is not int or not a<=x<=b:raise ValueError('bounded integer')
    return x
def vector(v,n,a,b):
    if not isinstance(v,(list,tuple)) or len(v)!=n:raise ValueError('vector shape')
    return [integer(x,a,b) for x in v]
def problem(Q,b):
    if not isinstance(Q,(list,tuple)):raise ValueError('matrix shape')
    n=integer(len(Q),1,5);A=[vector(r,n,-16,16) for r in Q];B=vector(b,n,-64,64)
    if any(A[i][j]!=A[j][i] for i in range(n) for j in range(n)):raise ValueError('symmetric matrix required')
    margin=min(A[i][i]-sum(abs(A[i][j]) for j in range(n) if i!=j) for i in range(n))
    if margin<=0:raise ValueError('strict positive Gershgorin margin required')
    return n,A,B,margin
def bounds(p,l,h):
    n=p[0];l=vector(l,n,-8,8);h=vector(h,n,-8,8);return l,h,next((i for i in range(n) if l[i]>h[i]),None)
def parse(s):
    if not isinstance(s,str) or len(s)>36 or not re.fullmatch(r'-?(0|[1-9][0-9]*)(/[1-9][0-9]*)?',s):raise ValueError('canonical rational string')
    z=F(s)
    if abs(z.numerator)>10**13 or z.denominator>10**9 or str(z)!=s:raise ValueError('canonical rational capacity')
    return z
def capacity(v):
    if lcm(*(z.denominator for z in v))>10**9:raise ValueError('common rational denominator capacity')
def candidate(x,n):
    if not isinstance(x,(list,tuple)) or len(x)!=n:raise ValueError('candidate shape')
    v=list(map(parse,x))
    if any(abs(z)>64 for z in v):raise ValueError('candidate magnitude capacity')
    capacity(v);return v
def unique(A,b):
    if not A:return []
    r=exact_linear_system(A,b)
    if r['rank']!=len(A) or r['particular'] is None or r['kernel']:raise ArithmeticError('unique KKT system expected')
    return list(map(parse,r['particular']))
def gradient(p,x):
    n,A,B,margin=p;return [F(B[i])+sum(A[i][j]*x[j] for j in range(n)) for i in range(n)]
def energies(p,x,g):
    n,A,B,margin=p;lin=sum(B[i]*x[i] for i in range(n));quad=sum(x[i]*(g[i]-B[i]) for i in range(n))/2
    return dict(objective=str(quad+lin),quadraticEnergy=str(quad),linearEnergy=str(lin))
def boxcheck(p,lo,hi,x):
    n,A,B,margin=p;g=gradient(p,x);L=[];U=[];state=[];feasible=True;stationary=True
    for i in range(n):
        atL=x[i]==lo[i];atU=x[i]==hi[i]
        if x[i]<lo[i] or x[i]>hi[i]:feasible=False
        state.append('fixed' if atL and atU else 'lower' if atL else 'upper' if atU else 'free')
        gl=g[i] if atL and g[i]>0 else F(0);gu=-g[i] if atU and g[i]<0 else F(0);L.append(gl);U.append(gu)
        if g[i]-gl+gu!=0 or gl*(x[i]-lo[i])!=0 or gu*(hi[i]-x[i])!=0:stationary=False
    return dict(certificateValid=feasible and stationary,feasible=feasible,stationary=stationary,convexityMargin=margin,x=list(map(str,x)),gradient=list(map(str,g)),lowerMultipliers=list(map(str,L)),upperMultipliers=list(map(str,U)),activeState=state,**energies(p,x,g))
def simplexcheck(p,mass,x,lam=None):
    n,A,B,margin=p;g=gradient(p,x);feasible=mass>=0 and all(v>=0 for v in x) and sum(x)==mass
    if lam is None:
        k=next((i for i,v in enumerate(x) if v>0),None);lam=-g[k] if k is not None else -min(g)
    mu=[v+lam for v in g];stationary=all(v>=0 and v*x[i]==0 for i,v in enumerate(mu))
    return dict(certificateValid=feasible and stationary,feasible=feasible,stationary=stationary,convexityMargin=margin,x=list(map(str,x)),gradient=list(map(str,g)),lambda_=str(lam),nonnegativeMultipliers=list(map(str,mu)),activeState=['zero' if v==0 else 'positive' if v>0 else 'negative' for v in x],**energies(p,x,g))
def simplex_result(c):
    c['lambda']=c.pop('lambda_');return c
def box_quadratic_certificate(Q,b,lo,hi,x):
    p=problem(Q,b);lo,hi,_=bounds(p,lo,hi);return boxcheck(p,lo,hi,candidate(x,p[0]))
def simplex_quadratic_certificate(Q,b,mass,x,lam=None):
    p=problem(Q,b);mass=integer(mass,-16,16);v=candidate(x,p[0]);l=None if lam is None else parse(lam)
    if l is not None:
        if abs(l)>10000:raise ValueError('lambda magnitude capacity')
        capacity(v+[l])
    return simplex_result(simplexcheck(p,mass,v,l))
def box_quadratic_program(Q,b,lo,hi):
    p=problem(Q,b);n,A,B,margin=p;lo,hi,bad=bounds(p,lo,hi)
    if bad is not None:return dict(status='infeasible',reason='lower exceeds upper',index=bad,convexityMargin=margin,certificateValid=True)
    movable=[i for i in range(n) if lo[i]<hi[i]];patterns=solves=0
    for code in range(3**len(movable)):
        word=code;state=['fixed']*n;fixed=lo[:];free=[]
        for i in movable:
            digit=word%3;word//=3;state[i]=('free','lower','upper')[digit]
            if digit==0:free.append(i)
            elif digit==2:fixed[i]=hi[i]
        patterns+=1;x=list(map(F,fixed))
        if free:
            a=[[A[i][j] for j in free] for i in free];rhs=[-B[i]-sum(A[i][j]*fixed[j] for j in range(n) if state[j]!='free') for i in free]
            v=unique(a,rhs);solves+=1
            for i,z in zip(free,v):x[i]=z
        c=boxcheck(p,lo,hi,x)
        if c['certificateValid']:return dict(status='optimal',patternsChecked=patterns,systemsSolved=solves,searchPattern=state,**c)
    raise ArithmeticError('no KKT candidate in feasible strict convex box')
def simplex_quadratic_program(Q,b,mass):
    p=problem(Q,b);n,A,B,margin=p;mass=integer(mass,-16,16)
    if mass<0:return dict(status='infeasible',reason='negative simplex mass',convexityMargin=margin,certificateValid=True)
    if mass==0:
        c=simplexcheck(p,mass,[F(0)]*n)
        if not c['certificateValid']:raise ArithmeticError('zero mass certificate')
        return dict(status='optimal',patternsChecked=1,systemsSolved=0,searchSupport=[],**simplex_result(c))
    for mask in range(1,2**n):
        free=[i for i in range(n) if mask&(1<<i)]
        a=[[A[i][j] for j in free]+[1] for i in free]+[[1]*len(free)+[0]]
        v=unique(a,[-B[i] for i in free]+[mass]);x=[F(0)]*n
        for i,z in zip(free,v):x[i]=z
        c=simplexcheck(p,mass,x,v[-1])
        if c['certificateValid']:return dict(status='optimal',patternsChecked=mask,systemsSolved=mask,searchSupport=free,**simplex_result(c))
    raise ArithmeticError('no KKT candidate in feasible strict convex simplex')
