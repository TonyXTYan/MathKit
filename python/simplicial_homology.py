"""Exact finite oriented simplicial boundaries and F2 homology certificates."""
from itertools import combinations
def integer(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi:raise ValueError("bounded integer")
    return x
def arr(x,lo,hi):
    if not isinstance(x,(list,tuple)) or not lo<=len(x)<=hi:raise ValueError("shape")
    return list(x)
def closure(facets):
    sets=[set() for _ in range(3)]
    for raw in arr(facets,0,32):
        f=sorted(integer(x,0,31) for x in arr(raw,1,3))
        if len(set(f))!=len(f):raise ValueError("duplicate vertex in simplex")
        for k in range(1,len(f)+1):sets[k-1].update(combinations(f,k))
    return [[list(v) for v in sorted(s)] for s in sets]
def boundary(domain,rng):
    indices={tuple(v):i for i,v in enumerate(rng)}
    return [sorted([[indices[tuple(v[:k]+v[k+1:])],1 if k%2==0 else -1] for k in range(len(v))]) for v in domain]
def check_chain(b1,b2,n):
    for col in b2:
        v=[0]*n
        for i,s in col:
            for j,t in b1[i]:v[j]+=s*t
        if any(v):raise ArithmeticError("integer boundary squared certificate")
def mask(col):return sum(1<<i for i,_ in col)
def support(v,n):return [i for i in range(n) if (v>>i)&1]
def insert(v,basis,n,combo=0):
    for p in range(n-1,-1,-1):
        if (v>>p)&1:
            if basis[p] is None:
                basis[p]=(v,combo);return True,combo
            w,c=basis[p];v^=w;combo^=c
    return False,combo
def reduction(columns,n):
    basis=[None]*n;image=[];kernel=[]
    for j,v in enumerate(columns):
        indep,combo=insert(v,basis,n,1<<j)
        (image if indep else kernel).append(v if indep else combo)
    return image,kernel
def simplicial_homology(facets):
    simplices=closure(facets);v,e,t=simplices;n=list(map(len,simplices))
    b1=boundary(e,v);b2=boundary(t,e);check_chain(b1,b2,n[0])
    red=[reduction([0]*n[0],0),reduction(list(map(mask,b1)),n[0]),reduction(list(map(mask,b2)),n[1]),reduction([],n[2])]
    H=[];C=[];B=[];betti=[]
    for k in range(3):
        piv=[None]*n[k];image=red[k+1][0];kernel=red[k][1];rep=[]
        for m in image:
            if not insert(m,piv,n[k])[0]:raise ArithmeticError("boundary basis certificate")
        for m in kernel:
            if insert(m,piv,n[k])[0]:rep.append(m)
        if len(rep)!=n[k]-len(red[k][0])-len(image):raise ArithmeticError("rank/nullity certificate")
        H.append([support(m,n[k]) for m in rep]);C.append([support(m,n[k]) for m in kernel]);B.append([support(m,n[k]) for m in image]);betti.append(len(rep))
    euler=n[0]-n[1]+n[2]
    if euler!=betti[0]-betti[1]+betti[2]:raise ArithmeticError("Euler certificate")
    return dict(simplices=simplices,boundaryMatrices=[b1,b2],ranks=[len(red[1][0]),len(red[2][0])],betti=betti,euler=euler,cycleBasis=C,boundaryBasis=B,homologyRepresentatives=H)
def simplicial_circle_degree(size,path):
    n=integer(size,3,32);p=[integer(x,0,n-1) for x in arr(path,2,257)]
    if p[0]!=p[-1]:raise ValueError("path must be explicitly closed")
    steps=[];coeff=[0]*n
    for a,b in zip(p,p[1:]):
        if a==b:steps.append(0)
        elif (a+1)%n==b:steps.append(1);coeff[a]+=1
        elif (b+1)%n==a:steps.append(-1);coeff[b]-=1
        else:raise ValueError("not a target edge")
    net=sum(steps);degree,rem=divmod(net,n)
    if rem or any(c!=degree for c in coeff):raise ArithmeticError("degree certificate")
    return dict(steps=steps,edgeCoefficients=coeff,degree=degree,collapsedEdges=steps.count(0),netSteps=net)
