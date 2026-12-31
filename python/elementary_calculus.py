"""Bounded analytic reference kernels; numerical indicators not outward bounds."""
import math
MIN=2.0**-1022
EPS=2.0**-52
def real(x,lo,hi):
    if type(x) not in (float,int) or not lo<=x<=hi:raise ValueError("bounded real")
    return float(x) if x!=0 else 0.
def count(n,lo,hi):
    if type(n) is not int or not lo<=n<=hi:raise ValueError("bounded integer")
    return n
def kind(f):
    if f not in ("sin","cos","exp"):raise ValueError("elementary function")
    return f
def sum2(a,b):
    s=a+b;z=s-a
    return s,(a-(s-z))+(b-z)
def _sum(values):
    s=c=0.
    for v in values:
        s,e=sum2(s,v);c+=e
    return s+c
def normal(x):
    if x!=0 and abs(x)<MIN:raise ValueError("subnormal result unresolved")
    return x if x!=0 else 0.
def log_bound(log):
    return 0. if log is None else None if log<math.log(MIN) else math.exp(log)
def elementary_integral(f,a,b):
    f=kind(f);a=real(a,-40,40);b=real(b,-40,40)
    if a==b:return dict(value=0.,relativeResolved=True)
    sign=1 if a<b else -1
    if sign<0:a,b=b,a
    w,we=sum2(b,-a);mid2,me=sum2(a,b);m,e,h,he=mid2/2,me/2,w/2,we/2
    if w<MIN:raise ValueError("interval width unresolved")
    half=h+he
    sinc=1. if half==0 else (math.sin(h)*math.cos(he)+math.cos(h)*math.sin(he))/half
    sinhc=1. if half==0 else (math.sinh(h)*math.cosh(he)+math.cosh(h)*math.sinh(he))/half
    sm=math.sin(m)*math.cos(e)+math.cos(m)*math.sin(e)
    cm=math.cos(m)*math.cos(e)-math.sin(m)*math.sin(e)
    center=sm if f=="sin" else cm if f=="cos" else math.exp(m)*math.exp(e)
    factor=sinhc if f=="exp" else sinc
    v=sign*((w*center)*factor+we*center*factor)
    structural=f=="sin" and a==-b
    resolved=structural or f=="exp" or (abs(center)>64*EPS/1e-6 and abs(factor)>64*EPS/1e-6)
    if v==0 and not structural and resolved:raise ValueError("nonzero integral under-resolved")
    return dict(value=normal(v),relativeResolved=resolved)
def affine_washer_volume(length,outer,inner):
    length=real(length,0,1e90)
    def pair(x):
        if not isinstance(x,(list,tuple)) or len(x)!=2:raise ValueError("radius endpoints")
        return [real(v,0,1e90) for v in x]
    R,r=pair(outer),pair(inner)
    if any(a<b for a,b in zip(R,r)):raise ValueError("crossed radii")
    if any(x!=0 and x<1e-90 for x in [length,*R,*r]):raise ValueError("scale unresolved")
    d=[a-b for a,b in zip(R,r)];s=[a+b for a,b in zip(R,r)]
    mean=(d[0]*s[0]+(d[0]*s[1]+d[1]*s[0])/2+d[1]*s[1])/3
    return dict(quadraticMean=mean,volume=math.pi*(length*mean))
def power_improper_integral(p,R):
    p=real(p,-16,16);R=real(R,1,1e12);d=1-p;l=math.log(R)
    partial=l if d==0 else math.expm1(d*l)/d
    converges=p>1
    return dict(partial=partial,converges=converges,total=1/(p-1) if converges else None,tail=math.exp(d*l)/(p-1) if converges else None)
def elementary_taylor(f,x,n):
    f=kind(f);x=real(x,-8,8);n=count(n,0,64)
    if x!=0 and abs(x)<1e-140:raise ValueError("argument scale unresolved")
    t=1.;lf=0.;terms=[]
    for k in range(n+1):
        if k:t*=x/k
        terms.append(t if f=="exp" else (0. if k%2==0 else t if k%4==1 else -t) if f=="sin" else (0. if k%2 else t if k%4==0 else -t))
        lf+=math.log(k+1)
    value=_sum(terms);mass=_sum(map(abs,terms))
    log=None if x==0 else (n+1)*math.log(abs(x))-lf+(max(0,x) if f=="exp" else 0)
    return dict(value=normal(value),reference=getattr(math,f)(x),degree=n,terms=terms,logRemainderBound=log,remainderBound=log_bound(log),roundoffIndicator=64*EPS*mass,relativeResolved=abs(value)>64*EPS*mass/1e-6 or mass==0)
def alternating_harmonic(n):
    n=count(n,1,4096)
    return dict(partial=_sum((-1 if i%2 else 1)/(i+1) for i in range(n)),limit=math.log(2),remainderBound=1/(n+1),remainderSign=-1 if n%2 else 1)
def flat_taylor_counterexample(x):
    x=real(x,-2,2)
    if x==0:return dict(value=0.,logValue=None,taylor=0,positive=False)
    if abs(x)<1e-140:raise ValueError("argument scale unresolved")
    log=-((1/x)**2)
    return dict(value=log_bound(log),logValue=log,taylor=0,positive=True)
def geometric_series(r,n):
    r=real(r,-2,2);n=count(n,1,128)
    if r==0:return dict(partial=1.,converges=True,total=1.,tail=0.,logAbsTail=None)
    if r==1:return dict(partial=n,converges=False,total=None,tail=None,logAbsTail=None)
    a=n*math.log(abs(r));negative=r<0 and n%2==1
    numerator=1+math.exp(a) if negative else -math.expm1(a);partial=numerator/(1-r)
    converges=abs(r)<1;lr=a-math.log1p(-r) if converges else None
    tail=log_bound(lr) if converges else None
    return dict(partial=partial if partial!=0 else 0.,converges=converges,total=1/(1-r) if converges else None,tail=None if tail is None else -tail if negative else tail,logAbsTail=lr)
