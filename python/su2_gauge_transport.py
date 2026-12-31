"""Exact bounded rational unit-quaternion SU(2) finite transport."""
from math import gcd
from functools import reduce
CAP=2**26
def _integer(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi:raise ValueError("bounded integer")
    return x
def _canonical(q):
    g=reduce(gcd,q,0)
    if not g:raise ValueError("zero homogeneous tuple")
    r=[x//g for x in q]
    if r[4]<=0 or any(abs(x)>CAP for x in r):raise ValueError("quaternion primitive cap")
    if sum(x*x for x in r[:4])!=r[4]**2:raise ValueError("not a unit quaternion")
    return r
def _quat(q):
    if not isinstance(q,(tuple,list)) or len(q)!=5:raise ValueError("five integers")
    return _canonical([_integer(x,1 if j==4 else -CAP,CAP) for j,x in enumerate(q)])
def _mul(p,q):
    a,b,c,d,s=p;e,f,g,h,t=q
    return _canonical([a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e,s*t])
def _inv(q):
    a,b,c,d,s=q;return [a,-b,-c,-d,s]
def _trace(q):
    a,b=2*q[0],q[4];g=gcd(a,b);return [a//g,b//g]
def su2_multiply(p,q):return _mul(_quat(p),_quat(q))
def su2_inverse(p):return _inv(_quat(p))
def _vertex(x):return _integer(x,0,15)
def _edges(edges):
    if not isinstance(edges,(list,tuple)) or len(edges)>64:raise ValueError("at most 64 edges")
    lookup={};canonical=[]
    for row in edges:
        if not isinstance(row,(list,tuple)) or len(row)!=3:raise ValueError("edge triple")
        u,v,q=_vertex(row[0]),_vertex(row[1]),_quat(row[2])
        if u==v or (u,v) in lookup:raise ValueError("self/duplicate edge")
        lookup[u,v]=q;lookup[v,u]=_inv(q);canonical.append([u,v,q])
    return lookup,canonical
def _path(p):
    if not isinstance(p,(list,tuple)) or not 1<=len(p)<=33:raise ValueError("path length")
    return [_vertex(v) for v in p]
def _transport(lookup,path):
    q=[1,0,0,0,1];factors=[]
    for u,v in zip(path,path[1:]):
        if (u,v) not in lookup:raise ValueError("missing oriented edge")
        a=lookup[u,v];q=_mul(a,q);factors.append(a.copy())
    closed=path[0]==path[-1]
    return dict(transport=q,steps=len(path)-1,closed=closed,trace=_trace(q) if closed else None,factors=factors)
def su2_transport(edges,path):
    lookup,_=_edges(edges);return _transport(lookup,_path(path))
def su2_gauge_certificate(edges,path,gauges):
    lookup,es=_edges(edges);vertices=_path(path)
    if not isinstance(gauges,(list,tuple)) or not 1<=len(gauges)<=16:raise ValueError("1..16 site gauges")
    gs=[_quat(q) for q in gauges]
    if any(v>=len(gs) for v in vertices) or any(u>=len(gs) or v>=len(gs) for u,v,q in es):raise ValueError("missing site gauge")
    tes=[[u,v,_mul(_mul(gs[v],q),_inv(gs[u]))] for u,v,q in es]
    original=_transport(lookup,vertices);transformed=su2_transport(tes,vertices)
    expected=_mul(_mul(gs[vertices[-1]],original["transport"]),_inv(gs[vertices[0]]))
    covariance=expected==transformed["transport"];trace_invariant=original["trace"]==transformed["trace"] if original["closed"] else None
    if not covariance or trace_invariant is False:raise ArithmeticError("exact covariance invariant")
    return dict(original=original,transformed=transformed,transformedEdges=tes,expected=expected,covariance=covariance,traceInvariant=trace_invariant)
def su2_cocycle(qab,qbc,qac):
    expected=_mul(_quat(qbc),_quat(qab));direct=_quat(qac)
    return dict(composed=expected,direct=direct,consistent=expected==direct)
