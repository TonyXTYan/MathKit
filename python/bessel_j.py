"""Bounded integer cylindrical Bessel J, differentiated series/integral."""
import math
import sys

MIN_X, MAX_X, EPS = 2.0**-50, 40.0, sys.float_info.epsilon

def _int(x,a,b):
    if type(x) is not int or not a<=x<=b:
        raise ValueError("bounded integer")
    return x

def _argument(x):
    if type(x) not in (int,float) or abs(x)>MAX_X or not math.isfinite(x) or (x!=0 and abs(x)<MIN_X):
        raise ValueError("bounded real argument")
    return float(x)

def _logfact(n):
    return sum(math.log(i) for i in range(2,n+1))

def bessel_series_coefficients(n,terms):
    n=_int(n,-16,16); terms=_int(terms,1,12); k=abs(n); d=1; c=[]
    for j in range(terms):
        if j: d*=4*j*(k+j)
        c.append([str((-1)**j),str(d)])
    return dict(order=n,leadingNumerator=str((-1)**k if n<0 else 1),leadingDenominator=str(2**k*math.factorial(k)),coefficients=c)

def _series(n,x):
    lead=1.
    for j in range(1,n+1): lead*=x/(2*j)
    f=[lead,lead/x,lead/(x*x)]; a=[[],[],[]]; t=1.
    for k in range(97):
        p=n+2*k
        for v,w in zip(a,(t,p*t,p*(p-1)*t)): v.append(w)
        t*=-(x*x)/(4*(k+1)*(n+k+1))
    z=[v*math.fsum(w) for v,w in zip(f,a)]
    indicators=[64*EPS*v*math.fsum(map(abs,w)) for v,w in zip(f,a)]
    K=97;p=n+2*K;lt=p*math.log(x/2)-_logfact(K)-_logfact(n+K)
    ratio=2*x*x/(4*(K+1)*(n+K+1))
    logs=[v-math.log1p(-ratio) for v in (lt,lt+math.log(p)-math.log(x),lt+math.log(p*(p-1))-2*math.log(x))]
    return z,dict(method="series",absoluteRoundoffIndicators=indicators,analyticTailLogBounds=logs,comparison=None,terms=97,samples=0)

def _rule(n,x,N):
    a=[[],[],[]]
    for j in range(N):
        theta=2*math.pi*j/N
        s=0. if j in (0,N//2) else 1. if j==N//4 else -1. if j==3*N//4 else math.sin(theta)
        p=n*theta-x*s;c=math.cos(p);u=math.sin(p)
        for v,w in zip(a,(c,s*u,-s*s*c)): v.append(w)
    return [math.fsum(v)/N for v in a],[math.fsum(map(abs,v))/N for v in a]

def _integral(n,x):
    z,m=_rule(n,x,256);b,_=_rule(n,x,128);L=256-n-2
    la=math.log(2)+L*math.log(x/2)-_logfact(L)+x*x/(4*(L+1))-math.log1p(-x/(2*(L+1)))
    return z,dict(method="periodic-quadrature",absoluteRoundoffIndicators=[64*EPS*(1+n+x)*v for v in m],analyticTailLogBounds=[la]*3,comparison=[abs(v-w) for v,w in zip(z,b)],terms=0,samples=256)

def bessel_j_jet(n,x):
    n=_int(n,-16,16); x=_argument(x); k=abs(n);s=(-1)**k if n<0 else 1
    if x==0:
        z=[s*v for v in (1. if k==0 else 0.,.5 if k==1 else 0.,-.5 if k==0 else .25 if k==2 else 0.)]
        r=dict(method="origin",absoluteRoundoffIndicators=[0.]*3,analyticTailLogBounds=None,comparison=None,terms=0,samples=0)
    else:
        a=abs(x);z,r=_series(k,a) if a<=max(6,k/2+4) else _integral(k,a)
        p=(-1)**k if x<0 else 1
        z=[s*p*(-1 if x<0 and j==1 else 1)*v for j,v in enumerate(z)]
    if not all(map(math.isfinite,z)): raise ArithmeticError("unresolved Bessel")
    return dict(value=z[0],derivative=z[1],secondDerivative=z[2],relativeResolved=[abs(v)>100*w for v,w in zip(z,r["absoluteRoundoffIndicators"])],**r)

def bessel_positive_zeros(n,count):
    n=_int(n,-16,16); count=_int(count,1,3); modes=[];prev=.25;last=bessel_j_jet(n,prev)["value"]
    for i in range(2,161):
        if len(modes)==count: break
        x=i/4;fx=bessel_j_jet(n,x)["value"]
        if fx==0: continue
        if last!=0 and (last<0)!=(fx<0):
            a,b,fa,fb=prev,x,last,fx;hit=None;iterations=0
            while iterations<80:
                c=a+(b-a)/2
                if c==a or c==b: break
                f=bessel_j_jet(n,c)["value"]
                if f==0: hit=c;break
                if (f<0)==(fa<0): a,fa=c,f
                else: b,fb=c,f
                iterations+=1
            root=hit if hit is not None else a if abs(fa)<=abs(fb) else b
            v=bessel_j_jet(n,root)
            if not (fa*fb<0 and abs(v["value"])<=2e-12 and 0<root<=MAX_X): raise ArithmeticError("unresolved root certificate")
            modes.append(dict(root=root,value=v["value"],derivative=v["derivative"],scanBracket=[prev,x],scanValues=[last,fx],refinedBracket=[a,b],refinedValues=[fa,fb],iterations=iterations,radialNormAtRootEstimate=.5*v["derivative"]**2,certificateValid=True))
        prev,last=x,fx
    return dict(status="complete-scan" if len(modes)==count else "partial-scan",requested=count,scanStep=.25,scanLimit=MAX_X,modes=modes)
