"""Exact bounded Grassmann product and rational Koszul complex."""
from math import comb
def integer(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi:raise ValueError("bounded integer")
    return x
def vector(a,n,lo,hi):
    if not isinstance(a,(list,tuple)) or len(a)!=n:raise ValueError("shape")
    return [integer(x,lo,hi) for x in a]
def cov(v):
    if not isinstance(v,(list,tuple)) or not 1<=len(v)<=4:raise ValueError("dimension")
    return vector(v,len(v),-16,16)
def sign(a,b):return (-1)**sum((b&((1<<i)-1)).bit_count() for i in range(4) if a&(1<<i))
def zero(n):return [0]*n
def unit(n,k):
    a=zero(n);a[k]=1;return a
def add(a,b):return [x+y for x,y in zip(a,b)]
def sub(a,b):return [x-y for x,y in zip(a,b)]
def scale(a,c):return [x*c for x in a]
def sparse(a):return [[i,v] for i,v in enumerate(a) if v]
def wedge(a,b):
    r=zero(len(a))
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            if not i&j:r[i|j]+=sign(i,j)*x*y
    return r
def graded_swap(a,b):
    r=zero(len(a))
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            if not i&j:r[i|j]+=(-1)**(i.bit_count()*j.bit_count())*sign(j,i)*x*y
    return r
def delta(a,v):
    r=zero(len(a))
    for m,x in enumerate(a):
        for i,c in enumerate(v):
            if m&(1<<i):r[m^(1<<i)]+=(-1)**(m&((1<<i)-1)).bit_count()*c*x
    return r
def parity(a):return [(-1)**i.bit_count()*x for i,x in enumerate(a)]
def grassmann_algebra(covector,left,right):
    v=cov(covector);d=1<<len(v);a=vector(left,d,-16,16);b=vector(right,d,-16,16)
    p=wedge(a,b);s=graded_swap(a,b);gc=sub(p,s);da=delta(a,v);db=delta(b,v);dp=delta(p,v)
    rhs=add(wedge(da,b),wedge(parity(a),db));dda=delta(da,v);ddb=delta(db,v)
    if any(gc) or dp!=rhs or any(dda) or any(ddb):raise ArithmeticError("graded differential certificate")
    return dict(product=p,gradedSwapped=s,gradedCommutator=gc,dLeft=da,dRight=db,dProduct=dp,leibnizRhs=rhs,dSquaredLeft=dda,dSquaredRight=ddb,berezin=[a[-1],b[-1],p[-1],da[-1],db[-1]])
def koszul_complex(covector):
    v=cov(covector);d=len(v);N=1<<d;pivot=next((i for i,x in enumerate(v) if x),None)
    grades=[[m for m in range(N) if m.bit_count()==k] for k in range(d+1)]
    differential=[[sparse(delta(unit(N,m),v)) for m in g] for g in grades]
    for m in range(N):
        if any(delta(delta(unit(N,m),v),v)):raise ArithmeticError("chain condition")
    h=None;hs=None
    if pivot is not None:
        e=unit(N,1<<pivot);hs=v[pivot];h=[[sparse(wedge(e,unit(N,m))) for m in g] for g in grades]
        for m in range(N):
            a=unit(N,m)
            if add(delta(wedge(e,a),v),wedge(e,delta(a,v)))!=scale(a,hs):raise ArithmeticError("contracting homotopy certificate")
    dimensions=list(map(len,grades));ranks=[comb(d-1,k-1) if pivot is not None and k>0 else 0 for k in range(d+1)]
    betti=[dimensions[k]-ranks[k]-(ranks[k+1] if k<d else 0) for k in range(d+1)]
    return dict(grades=grades,dimensions=dimensions,differential=differential,ranks=ranks,betti=betti,exact=not any(betti),euler=sum((-1)**k*x for k,x in enumerate(dimensions)),pivot=pivot,homotopyScale=hs,homotopyNumerators=h)
def arrow(a,d):
    if not isinstance(a,(list,tuple)) or len(a)!=d:raise ValueError("map shape")
    out=[]
    for p in a:
        if not isinstance(p,(list,tuple)) or len(p)!=2:raise ValueError("generator map")
        out.append([integer(p[0],0,d-1),integer(p[1],-4,4)])
    return out
def blade_map(g,m):
    mask=0;c=1
    for i,(j,f) in enumerate(g):
        if m&(1<<i):
            b=1<<j
            if not f or mask&b:return [0,0]
            c*=f*sign(mask,b);mask|=b
    return [mask,c]
def apply(a,g):
    r=zero(len(a))
    for m,x in enumerate(a):
        k,c=blade_map(g,m);r[k]+=x*c
    return r
def compatible(v,w,g):return all(x==g[i][1]*w[g[i][0]] for i,x in enumerate(v))
def koszul_chain_composition(source,middle,target,first,second):
    v=cov(source);d=len(v);w=vector(middle,d,-16,16);u=vector(target,d,-16,16);A=arrow(first,d);B=arrow(second,d);N=1<<d
    if not compatible(v,w,A) or not compatible(w,u,B):raise ValueError("incompatible differential")
    G=[[B[j][0],c*B[j][1]] for j,c in A];a=[blade_map(A,m) for m in range(N)];b=[blade_map(B,m) for m in range(N)];g=[blade_map(G,m) for m in range(N)]
    q=[[b[m][0],c*b[m][1]] if c*b[m][1] else [0,0] for m,c in a]
    for m in range(N):
        x=unit(N,m)
        if delta(apply(x,A),w)!=apply(delta(x,v),A) or delta(apply(x,B),u)!=apply(delta(x,w),B) or delta(apply(x,G),u)!=apply(delta(x,v),G) or g[m]!=q[m]:raise ArithmeticError("chain map/composition certificate")
    return dict(firstBladeMap=a,secondBladeMap=b,compositeGenerators=G,compositeBladeMap=g,sequentialBladeMap=q,commuting=True)
