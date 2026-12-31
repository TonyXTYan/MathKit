"""Bounded exact distinct polynomial root count and Sturm dyadic isolation."""
from math import gcd
CAP=2**35
def _int(x,a,b):
    if type(x) is not int or not a<=x<=b:raise ValueError("bounded integer")
    return x
def _q(a,b):
    g=gcd(a,b);return [str(a//g),str(b//g)]
def _trim(p):
    p=list(p)
    while len(p)>1 and p[-1]==0:p.pop()
    return p
def _zero(p):return p==[0]
def _prim(p,positive=False):
    p=_trim(p)
    if _zero(p):return p
    g=0
    for v in p:g=gcd(g,v)
    p=[v//g for v in p]
    if positive and p[-1]<0:p=[-v for v in p]
    if any(abs(v)>CAP for v in p):raise ValueError("primitive coefficient cap exceeded")
    return p
def _poly(p):
    if not isinstance(p,(list,tuple)) or not 1<=len(p)<=5:raise ValueError("degree at most four")
    c=_trim([_int(x,-1000,1000) for x in p])
    if _zero(c):raise ValueError("zero polynomial has infinitely many roots")
    return c
def _deriv(p):return [i*v for i,v in enumerate(p) if i] or [0]
def _sgn(v):return (v>0)-(v<0)
def _prem(a,b):
    if _zero(b):raise ArithmeticError("zero pseudo divisor")
    r=_prim(a);l=b[-1];s=_sgn(l);steps=0
    while not _zero(r) and len(r)>=len(b):
        k=len(r)-len(b);t=r[-1];out=[abs(l)*v for v in r]
        for j,v in enumerate(b):out[j+k]-=s*t*v
        n=_prim(out)
        if not _zero(n) and len(n)>=len(r):raise ArithmeticError("pseudo degree did not decrease")
        r=n;steps+=1
        if steps>5:raise ArithmeticError("pseudo remainder fuel")
    return r
def _gcd(a,b):
    a,b=_prim(a,True),_prim(b,True);steps=0
    while not _zero(b):
        a,b=b,_prim(_prem(a,b),True);steps+=1
        if steps>5:raise ArithmeticError("gcd fuel")
    return a
def _quot(a,b):
    r=list(a);out=[0]*max(1,len(a)-len(b)+1);l=b[-1];steps=0
    while not _zero(r) and len(r)>=len(b):
        k=len(r)-len(b);t=r[-1]
        if t%l:raise ArithmeticError("nonintegral square-free quotient")
        v=t//l;out[k]=v
        for j,x in enumerate(b):r[j+k]-=v*x
        r=_trim(r)
        if any(abs(x)>CAP for x in r):raise ValueError("square-free quotient intermediate cap exceeded")
        steps+=1
        if steps>5:raise ArithmeticError("quotient fuel")
    if not _zero(r):raise ArithmeticError("square-free remainder nonzero")
    return _prim(out,True)
def _prepare(c):
    original=_poly(c);p=_prim(original,True);g=_gcd(p,_deriv(p));sf=_quot(p,g);chain=[sf]
    if len(sf)>1:
        chain.append(_prim(_deriv(sf)))
        while len(chain[-1])>1:
            r=_prem(chain[-2],chain[-1])
            if _zero(r):raise ArithmeticError("unexpected zero square-free Sturm remainder")
            chain.append(_prim([-x for x in r]))
            if len(chain)>5:raise ArithmeticError("Sturm fuel")
    return original,sf,g,chain
def _eval(p,n,d):
    v=p[-1];power=d
    for c in reversed(p[:-1]):v=v*n+c*power;power*=d
    return v
def _side(p,n,d,side):
    k=0;v=_eval(p,n,d)
    while not v:
        p=_deriv(p);k+=1
        if _zero(p) or k>4:raise ArithmeticError("zero Sturm member")
        v=_eval(p,n,d)
    return _sgn(v)*(-1 if side<0 and k%2 else 1)
def _variation(chain,n,d,side):
    s=[_side(p,n,d,side) for p in chain];return s,sum(x!=y for x,y in zip(s,s[1:]))
def _endpoint(n,d):
    d=_int(d,1,65536);n=_int(n,-1048576,1048576)
    if abs(n)>16*d:raise ValueError("endpoint outside [-16,16]")
    return n,d
def _count(p,l,ld,r,rd):
    if l*rd>=r*ld:raise ValueError("strict endpoint order")
    _,sf,_,chain=p;ls,lv=_variation(chain,l,ld,1);rs,rv=_variation(chain,r,rd,-1);op=lv-rv;left=_eval(sf,l,ld)==0;right=_eval(sf,r,rd)==0
    if op<0 or op+left+right>len(sf)-1:raise ArithmeticError("Sturm count invariant failed")
    return dict(left=_q(l,ld),right=_q(r,rd),leftLimitSigns=ls,rightLimitSigns=rs,leftVariation=lv,rightVariation=rv,openCount=op,leftRoot=left,rightRoot=right,closedCount=op+left+right)
def _metadata(p):
    _,sf,g,chain=p;return dict(squareFreeCoefficients=list(map(str,sf)),gcdCoefficients=list(map(str,g)),gcdDegree=len(g)-1,sturmChain=[list(map(str,r)) for r in chain],distinctRoots=True)
def sturm_root_count(coefficients,ln,ld,rn,rd):
    p=_prepare(coefficients);l,ld=_endpoint(ln,ld);r,rd=_endpoint(rn,rd)
    return dict(**_metadata(p),**_count(p,l,ld,r,rd),certificateValid=True)
def _multiplicity(p,n,d):
    a=p[0];k=0
    while not _eval(a,n,d):
        a=_deriv(a);k+=1
        if _zero(a) or k>4:raise ArithmeticError("multiplicity fuel")
    return k
def isolate_sturm_roots(coefficients,left,right,depth):
    p=_prepare(coefficients);l=_int(left,-16,16);r=_int(right,-16,16);target=_int(depth,1,16);root=_count(p,l,1,r,1);points=[];intervals=[];visited=0
    def point(n,d):points.append(dict(point=_q(n,d),multiplicity=_multiplicity(p,n,d)))
    if root['leftRoot']:point(l,1)
    def visit(a,b,d,level,c):
        nonlocal visited
        if c['openCount']==0:return
        visited+=1
        if visited>4*(target+1):raise ArithmeticError("isolation fuel")
        if level==target:
            intervals.append(dict(**c,depth=level,status="isolated" if c['openCount']==1 else "unresolved-cluster"));return
        m=a+b;den=2*d;lo=2*a;hi=2*b;cl=_count(p,lo,den,m,den);cr=_count(p,m,den,hi,den);mid=cl['rightRoot']
        if mid!=cr['leftRoot'] or cl['openCount']+cr['openCount']+mid!=c['openCount']:raise ArithmeticError("split conservation failed")
        visit(lo,m,den,level+1,cl)
        if mid:point(m,den)
        visit(m,hi,den,level+1,cr)
    visit(l,r,1,0,root)
    if root['rightRoot']:point(r,1)
    if len(points)+sum(v['openCount'] for v in intervals)!=root['closedCount']:raise ArithmeticError("isolation count conservation failed")
    return dict(**_metadata(p),**root,depth=target,visited=visited,points=points,intervals=intervals,status="unresolved-clusters" if any(v['openCount']>1 for v in intervals) else "isolated",certificateValid=True)
