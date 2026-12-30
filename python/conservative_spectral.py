"""Exact bounded nonlinear finite volume and modal aliases, analytic boundary layer."""
from math import gcd, exp, expm1
def integer(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi:raise ValueError("bounded integer")
    return x
def arr(a,lo,hi):
    if not isinstance(a,(list,tuple)) or not lo<=len(a)<=hi:raise ValueError("shape")
    return list(a)
def rat(a,b=1):
    g=gcd(a,b);a//=g;b//=g
    return str(a) if b==1 else f"{a}/{b}"
def tv(a):return sum(abs(a[i]-a[(i+1)%len(a)]) for i in range(len(a)))
def burgers_rusanov_step(numerators,scale,p,q):
    s=integer(scale,1,64);p=integer(p,0,64);q=integer(q,1,64)
    a=[integer(x,-8*s,8*s) for x in arr(numerators,2,128)];M=max(map(abs,a))
    if p*M>q*s:raise ValueError("CFL lambda M exceeds one")
    Q=[x*x+y*y-2*M*(y-x) for x,y in zip(a,a[1:]+a[:1])]
    D=4*q*s*s;U=[4*q*s*x-p*(Q[i]-Q[i-1]) for i,x in enumerate(a)]
    if sum(U)*s!=sum(a)*D or any(abs(x)*s>M*D for x in U):raise ArithmeticError("exact conservation/range certificate")
    return dict(maxSpeed=rat(M,s),courant=rat(p*M,q*s),fluxes=[rat(x,4*s*s) for x in Q],next=[rat(x,D) for x in U],
        massBefore=rat(sum(a),s),massAfter=rat(sum(U),D),entropyBefore=rat(sum(x*x for x in a),2*s*s),entropyAfter=rat(sum(x*x for x in U),2*D*D),
        totalVariationBefore=rat(tv(a),s),totalVariationAfter=rat(tv(U),D))
def spectral_product_alias(a,b,grid):
    a=arr(a,1,17);b=arr(b,len(a),len(a))
    if len(a)%2!=1:raise ValueError("odd modal length")
    K=(len(a)-1)//2;N=integer(grid,2*K+1,64)
    def clean(z):return [integer(x,-16,16) for x in arr(z,2,2)]
    A=list(map(clean,a));B=list(map(clean,b));full=[[0,0] for _ in range(4*K+1)]
    for i,(x,y) in enumerate(A):
        for j,(u,v) in enumerate(B):
            full[i+j][0]+=x*u-y*v;full[i+j][1]+=x*v+y*u
    retained=[z[:] for z in full[K:3*K+1]];aliased=[z[:] for z in retained];collisions=0
    for k in range(-K,K+1):
        for m in range(-2*K,2*K+1):
            if m!=k and (m-k)%N==0:
                aliased[k+K][0]+=full[m+2*K][0];aliased[k+K][1]+=full[m+2*K][1];collisions+=1
    difference=[[u-v for u,v in zip(z,r)] for z,r in zip(aliased,retained)]
    return dict(band=K,grid=N,full=full,retained=retained,aliased=aliased,difference=difference,collisionCount=collisions,safePadding=N>3*K,aliasFree=all(v==0 for z in difference for v in z))
def boundary_layer_profile(p,q,n):
    q=integer(q,1,1024);p=integer(p,1,q);n=integer(n,2,4096)
    den=-expm1(-q/p)
    samples=[0. if i==0 else 1. if i==n else exp(-((n-i)*q)/(n*p))*(-expm1(-(i*q)/(n*p)))/den for i in range(n+1)]
    return dict(epsilon=rat(p,q),layerStart=rat(q-p,q),cellsPerLayer=rat(n*p,q),fullCells=n*p//q,samples=samples)
