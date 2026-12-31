"""Exact bounded planar general-position Delaunay/Voronoi."""
from fractions import Fraction
from itertools import combinations
from math import gcd

def sub(a,b): return (a[0]-b[0],a[1]-b[1])
def cross(a,b): return a[0]*b[1]-a[1]*b[0]
def norm(a): return a[0]**2+a[1]**2
def orient(a,b,c): return cross(sub(b,a),sub(c,a))
def incircle(a,b,c,d):
    u,v,w=(sub(q,d) for q in (a,b,c))
    return norm(u)*cross(v,w)-norm(v)*cross(u,w)+norm(w)*cross(u,v)
def rat(n,d):
    f=Fraction(n,d)
    return [str(f.numerator),str(f.denominator)]
def check(b):
    if not b: raise ArithmeticError("internal geometry certificate failure")
def delaunay_voronoi(sites):
    if not isinstance(sites,(list,tuple)) or not 3<=len(sites)<=12: raise ValueError("3–12 sites required")
    if any(not isinstance(s,(list,tuple)) or len(s)!=2 or any(type(x) is not int or abs(x)>100000 for x in s) for s in sites):
        raise ValueError("bounded integer coordinate pair required")
    p=sites;n=len(p);ids=range(n)
    for k,kind in [(2,"duplicate"),(3,"collinear"),(4,"cocircular")]:
        for t in combinations(ids,k):
            q=[p[i] for i in t]
            if (norm(sub(*q)) if k==2 else orient(*q) if k==3 else incircle(*q))==0:
                return {"valid":False,"witness":{"kind":kind,"indices":list(t)}}
    triangles=[];em={}
    for i,j,k in combinations(ids,3):
        t=[i,j,k] if orient(p[i],p[j],p[k])>0 else [i,k,j]
        a,b,c=(p[q] for q in t)
        if any(incircle(a,b,c,p[q])>=0 for q in ids if q not in t):continue
        u,v=sub(b,a),sub(c,a);D=2*cross(u,v)
        x=norm(u)*v[1]-norm(v)*u[1];y=u[0]*norm(v)-v[0]*norm(u)
        X,Y=D*a[0]+x,D*a[1]+y;r=x*x+y*y
        check(D>0)
        for q in ids:
            gap=norm((D*p[q][0]-X,D*p[q][1]-Y))-r
            check(gap==0 if q in t else gap>0)
        ti=len(triangles)
        triangles.append({"sites":t,"center":{"x":rat(X,D),"y":rat(Y,D)},"radiusSquared":rat(r,D*D)})
        for a,b in zip(t,t[1:]+t[:1]):em.setdefault(tuple(sorted((a,b))),[]).append((a,b,ti))
    edges=[];dual=[];nxt={};used=set()
    for sites,arr in sorted(em.items()):
        used.update(sites);sites=list(sites);ts=[v[2] for v in arr]
        check(len(arr) in (1,2));edges.append({"sites":sites,"triangles":ts})
        if len(arr)==2:
            check(arr[0][:2]==arr[1][:2][::-1])
            dual.append({"sites":sites,"type":"segment","vertices":ts})
        else:
            a,b,t=arr[0];check(a not in nxt);nxt[a]=b
            check(all(q in (a,b) or orient(p[a],p[b],p[q])>0 for q in ids))
            dx,dy=sub(p[b],p[a]);g=gcd(dx,dy)
            dual.append({"sites":sites,"type":"ray","vertex":t,"direction":[dy//g,-dx//g]})
    check(len(used)==n and len(nxt)>=3)
    hull=[];first=cur=min(nxt)
    while True:
        check(cur in nxt and cur not in hull);hull.append(cur);cur=nxt[cur]
        if cur==first:break
    check(len(hull)==len(nxt) and len(triangles)==2*n-2-len(hull) and len(edges)==3*n-3-len(hull) and n-len(edges)+len(triangles)==1)
    for e,f in combinations(edges,2):
        a,b=e["sites"];c,d=f["sites"]
        if len({a,b,c,d})!=4:continue
        check(not (orient(p[a],p[b],p[c])*orient(p[a],p[b],p[d])<0 and orient(p[c],p[d],p[a])*orient(p[c],p[d],p[b])<0))
    return {"valid":True,"triangles":triangles,"edges":edges,"hull":hull,"voronoiEdges":dual}
