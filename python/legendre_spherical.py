"""Bounded Legendre, associated Legendre, spherical harmonics and Gauss rule."""
from math import comb,sqrt,sin,cos,pi,log,isfinite
MAX=16
POLE_SINE=2**-60
def order(l):
    if type(l) is not int or not 0<=l<=MAX:raise ValueError('order 0..16')
    return l
def degree(l,m):
    if type(m) is not int or abs(m)>l:raise ValueError('azimuthal order')
    return m
def real(x,a,b):
    if type(x) not in (int,float) or not a<=x<=b or not isfinite(x):raise ValueError('bounded finite real')
    return float(x)
def legendre_coefficients(l):
    l=order(l);c=[0]*(l+1)
    for k in range(l//2+1):c[l-2*k]=(-1)**k*comb(l,k)*comb(2*l-2*k,l)
    return dict(numerators=list(map(str,c)),denominator=str(1<<l))
def jets(l,x):
    if l==0:return 1.,0.,0.
    a=(1.,0.,0.);b=(x,1.,0.)
    for k in range(1,l):
        c=(((2*k+1)*x*b[0]-k*a[0])/(k+1),((2*k+1)*(b[0]+x*b[1])-k*a[1])/(k+1),((2*k+1)*(2*b[1]+x*b[2])-k*a[2])/(k+1));a,b=b,c
    return b
def legendre_jet(l,x):
    l=order(l);x=real(x,-1,1);p,d,dd=jets(l,x);return dict(value=p,derivative=d,secondDerivative=dd)
def assoc(l,m,c,s):
    p=1.;dp=0.
    for k in range(1,m+1):p,dp=-(2*k-1)*s*p,-(2*k-1)*(c*p+s*dp)
    if l==m:return p,dp
    a,da=p,dp;b=(2*m+1)*c*p;db=(2*m+1)*(-s*p+c*dp)
    for k in range(m+1,l):
        q=((2*k+1)*c*b-(k+m)*a)/(k-m+1);dq=((2*k+1)*(-s*b+c*db)-(k+m)*da)/(k-m+1)
        a,da,b,db=b,db,q,dq
    return b,db
def ratio(l,m):
    r=1.
    for k in range(l-m+1,l+m+1):r/=k
    return r
def associated_legendre(l,m,x):
    l=order(l);m=degree(l,m);x=real(x,-1,1);k=abs(m);s=sqrt((1-x)*(1+x));p,d=assoc(l,k,x,s)
    f=(-1 if k%2 else 1)*ratio(l,k) if m<0 else 1
    return dict(value=f*p,polarDerivative=f*d)
def phase(k,phi):
    for j in range(-4,5):
        if phi==j*pi/2:return [(1,0),(0,1),(-1,0),(0,-1)][k*j%4]
    return cos(k*phi),sin(k*phi)
def spherical_harmonic(l,m,theta,phi):
    l=order(l);m=degree(l,m);theta=real(theta,0,pi);phi=real(phi,-2*pi,2*pi)
    k=abs(m);pole=theta==0 or theta==pi;c=1. if theta==0 else -1. if theta==pi else cos(theta);s=0. if pole else sin(theta)
    if k>0 and not pole and s<POLE_SINE:raise ValueError('nonzero polar sine below supported range')
    p,d=assoc(l,k,c,s);normalization=sqrt(((2*l+1)/(4*pi))*ratio(l,k));sign=-1 if m<0 and k%2 else 1
    a=sign*normalization*p;da=sign*normalization*d;u,v=phase(m,phi);z=[a*u,a*v];power=a*a
    return dict(value=z,thetaDerivative=[da*u,da*v],phiDerivative=[-m*z[1],m*z[0]],amplitude=a,normalization=normalization,absSquared=None if power==0 and a!=0 else power,logAbsSquared=None if a==0 else 2*log(abs(a)))
def roots(n):
    previous=[]
    for k in range(1,n+1):
        edges=[-1.,*previous,1.];r=[]
        for j in range(k):
            a,b=edges[j:j+2];fa=jets(k,a)[0];fb=jets(k,b)[0]
            if not fa*fb<0:raise ArithmeticError('interlacing bracket unresolved')
            for _ in range(80):
                c=a+(b-a)/2
                if c==a or c==b:break
                f=jets(k,c)[0]
                if f==0:a=b=c;fa=fb=0.;break
                if (f<0)==(fa<0):a=c;fa=f
                else:b=c;fb=f
            r.append(a if abs(fa)<=abs(fb) else b)
        for j in range(k//2):r[j]=-r[k-1-j]
        if k%2:r[(k-1)//2]=0.
        previous=r
    return previous
def gauss_legendre(n):
    n=order(n)
    if not n:raise ValueError('quadrature order 1..16')
    nodes=roots(n);weights=[]
    for x in nodes:
        d=jets(n,x)[1];weights.append(2/((1-x)*(1+x)*d*d))
    root=max(abs(jets(n,x)[0]) for x in nodes);moments=[sum(w*x**k for x,w in zip(nodes,weights)) for k in range(2*n)]
    moment=max(abs(v-(0 if k%2 else 2/(k+1))) for k,v in enumerate(moments))
    if any(not -1<x<1 or j>0 and x<=nodes[j-1] for j,x in enumerate(nodes)) or any(not w>0 for w in weights) or root>2e-13 or moment>2e-12:raise ArithmeticError('quadrature numerical certificate unresolved')
    return dict(nodes=nodes,weights=weights,theoreticalDegree=2*n-1,rootResidualMax=root,momentResidualMax=moment,weightSum=moments[0],certificateValid=True)
