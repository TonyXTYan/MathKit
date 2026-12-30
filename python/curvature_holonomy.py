"""Exact bounded warped geometry and affine U(1) phase integrals."""
from fractions import Fraction

def integer(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi: raise ValueError("bounded integer")
    return x
def vector(a,n,bound=16):
    if not isinstance(a,(list,tuple)) or len(a)!=n: raise ValueError("shape")
    return [integer(x,-bound,bound) for x in a]
def coordinates(path,s):
    if not isinstance(path,(list,tuple)) or not 2<=len(path)<=33: raise ValueError("path length")
    return [vector(p,2,16*s) for p in path]
def rat(n,d=1):return str(Fraction(n,d))
def F(f,x,s):return f[0]*s*s+f[1]*x*s+f[2]*x*x
def D(f,x,s):return f[1]*s+2*f[2]*x
def positive_warp(f,xs,s):
    a,b=min(xs),max(xs)
    if F(f,a,s)<=0 or F(f,b,s)<=0:raise ValueError("warp not positive")
    c0,c1,c2=f
    if c2>0 and 2*c2*a<=-c1*s<=2*c2*b and 4*c2*c0-c1*c1<=0:raise ValueError("warp nonpositive inside path x interval")

def warped_metric(coefficients,numerator,scale):
    s=integer(scale,1,16);x=integer(numerator,-16*s,16*s);f=vector(coefficients,3);positive_warp(f,[x],s)
    w=F(f,x,s);d=D(f,x,s);e=2*f[2];ss=s*s;qq=ss*ss
    cross=rat(d*s,w);yy=rat(-w*d,s*ss);K=rat(-e*ss,w);R=rat(-e*w,ss)
    return dict(warp=rat(w,ss),warpPrime=rat(d,s),warpSecond=rat(e),metric=['1','0','0',rat(w*w,qq)],inverseMetric=['1','0','0',rat(qq,w*w)],
        christoffel=['0','0','0',yy,'0',cross,cross,'0'],riemannXYXY=R,ricci=[K,'0','0',R],gaussian=K,scalar=rat(-2*e*ss,w),
        metricYYDerivative=rat(2*w*d,s*ss),metricYYConnectionTerm=rat(2*w*d,s*ss))
def path_details(path):
    edges=list(zip(path,path[1:]));return path[0]==path[-1],edges,sum(p[0]*q[1]-p[1]*q[0] for p,q in edges)
def warped_parallel_transport(coefficients,path,scale):
    s=integer(scale,1,16);points=coordinates(path,s);f=vector(coefficients,3);positive_warp(f,[p[0] for p in points],s)
    closed,edges,area2=path_details(points);den=2*s*s
    phases=[-(D(f,p[0],s)+D(f,q[0],s))*(q[1]-p[1]) for p,q in edges]
    return dict(closed=closed,edgeAngles=[rat(n,den) for n in phases],angle=rat(sum(phases),den),
        signedArea=rat(area2,den) if closed else None,curvatureFlux=rat(-2*f[2]*area2,den) if closed else None)
def edge_phase(a,p,q,s):
    u,v=p[0]+q[0],p[1]+q[1]
    return (2*a[0]*s+a[1]*u+a[2]*v)*(q[0]-p[0])+(2*a[3]*s+a[4]*u+a[5]*v)*(q[1]-p[1])
def chi(g,p,s):
    x,y=p
    return g[0]*s*s+g[1]*x*s+g[2]*y*s+g[3]*x*x+g[4]*x*y+g[5]*y*y
def gauge_holonomy(connection,gauge,path,scale):
    s=integer(scale,1,16);points=coordinates(path,s);a=vector(connection,6);g=vector(gauge,6)
    b=[v+k for v,k in zip(a,[g[1],2*g[3],g[4],g[2],g[4],2*g[5]])];den=2*s*s
    closed,edges,area2=path_details(points);p=[edge_phase(a,x,y,s) for x,y in edges];q=[edge_phase(b,x,y,s) for x,y in edges];c=a[4]-a[2];d=b[4]-b[2]
    return dict(closed=closed,connectionAfter=[rat(v) for v in b],edgePhases=[rat(n,den) for n in p],gaugedEdgePhases=[rat(n,den) for n in q],phase=rat(sum(p),den),gaugedPhase=rat(sum(q),den),
        gaugeEndpointDifference=rat(chi(g,points[-1],s)-chi(g,points[0],s),s*s),curvature=rat(c),gaugedCurvature=rat(d),signedArea=rat(area2,den) if closed else None,curvatureFlux=rat(c*area2,den) if closed else None)
