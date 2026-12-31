"""Exact GF(2) persistence with chain-level witnesses."""
from .simplicial_homology import simplicial_homology, arr, integer
def support(m,n): return [i for i in range(n) if m>>i&1]
def top(m): return m.bit_length()-1
def apply(cols,m):
    r=0
    while m:
        i=top(m);r^=cols[i];m^=1<<i
    return r
def persistent_simplicial_homology(filtered_facets):
    facets=[]
    for raw in arr(filtered_facets,0,32):
        s,l=arr(raw,2,2)
        facets.append((sorted(integer(x,0,31) for x in arr(s,1,3)),integer(l,-1000,1000)))
    parent=simplicial_homology([s for s,l in facets])
    simplices=sorted((min(l for f,l in facets if all(x in f for x in s)),d,s,k) for d,ss in enumerate(parent["simplices"]) for k,s in enumerate(ss))
    n=len(simplices)
    if n>120: raise ValueError("global simplex cap")
    index={tuple(s):i for i,(_,_,s,_) in enumerate(simplices)}
    D=[]
    for j,(l,d,s,k) in enumerate(simplices):
        m=0
        if d:
            for i,_ in parent["boundaryMatrices"][d-1][k]:
                q=index[tuple(parent["simplices"][d-1][i])]
                if q>=j: raise ArithmeticError("filtration order")
                m^=1<<q
        D.append(m)
    R=[];V=[];pivot=[-1]*n
    for j,r in enumerate(D):
        v=1<<j;steps=0
        if apply(D,r):raise ArithmeticError("chain condition")
        while r and pivot[top(r)]!=-1:
            p=top(r);k=pivot[p];r^=R[k];v^=V[k];steps+=1
            if (r and top(r)>=p) or steps>n:raise ArithmeticError("pivot descent")
        if apply(D,v)!=r or top(v)!=j:raise ArithmeticError("companion certificate")
        if r:
            i=top(r)
            if i>=j or R[i]!=0 or simplices[i][1]+1!=simplices[j][1]:raise ArithmeticError("pair certificate")
            pivot[i]=j
        R.append(r);V.append(v)
    intervals=[]
    for i in range(n):
        if R[i]:continue
        j=pivot[i];l,d,s,k=simplices[i];finite=j!=-1;rep=R[j] if finite else V[i]
        if top(rep)!=i or apply(D,rep):raise ArithmeticError("cycle certificate")
        if not finite:
            r=rep
            while r and pivot[top(r)]!=-1:r^=R[pivot[top(r)]]
            if not r:raise ArithmeticError("nonboundary certificate")
        death=simplices[j][0] if finite else None
        intervals.append(dict(dimension=d,birthIndex=i,birthLevel=l,deathIndex=j if finite else None,deathLevel=death,status=("ephemeral" if death==l else "finite") if finite else "infinite",representative=support(rep,n),boundingWitness=support(V[j],n) if finite else None))
    levels=[]
    for l in sorted({s[0] for s in simplices}):
        betti=[sum(b["dimension"]==d and b["birthLevel"]<=l and (b["deathLevel"] is None or l<b["deathLevel"]) for b in intervals) for d in range(3)]
        if betti!=simplicial_homology([s for s,t in facets if t<=l])["betti"]:raise ArithmeticError("level Betti certificate")
        levels.append(dict(level=l,betti=betti))
    return dict(simplices=[dict(simplex=s,dimension=d,level=l) for l,d,s,k in simplices],boundaryColumns=[support(m,n) for m in D],reducedColumns=[support(m,n) for m in R],companionColumns=[support(m,n) for m in V],intervals=intervals,bettiAtLevels=levels)
