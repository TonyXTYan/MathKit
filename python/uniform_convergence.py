"""Bounded uniform and exact finite sum law; reuse existing midpoint RNG."""
from math import gcd,factorial,comb,sqrt
from .continuous_probability import open_uniform,normal_law
DEN=1<<33;MOD=1<<32;SPLIT=134217729
def integer(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi:raise ValueError("bounded integer")
    return x
def real(x,lo,hi):
    if type(x) not in (float,int) or not lo<=x<=hi:raise ValueError("bounded real")
    return float(x) if x!=0 else 0.
def coordinate(x):
    x=real(x,-1e90,1e90)
    if x!=0 and abs(x)<1e-90:raise ValueError("coordinate scale unresolved")
    return x
def two_sum(a,b):
    s=a+b;z=s-a
    return s,(a-(s-z))+(b-z)
def two_prod(a,b):
    p=a*b;ca=SPLIT*a;cb=SPLIT*b;ah=ca-(ca-a);al=a-ah;bh=cb-(cb-b);bl=b-bh
    return p,((ah*bh-p)+ah*bl+al*bh)+al*bl
def expansion(xs):
    e=[]
    for x in xs:
        q=x;f=[]
        for v in e:
            q,r=two_sum(q,v)
            if r!=0:f.append(r)
        if q!=0:f.append(q)
        e=f
    return sum(e,0.)
def weighted(a,b,p):
    q,qe=two_sum(1.,-p)
    return expansion([*two_prod(a,q),*two_prod(a,qe),*two_prod(b,p)])
def affine_uniform_law(a,b,x,p):
    a,b,x=map(coordinate,(a,b,x));width=b-a
    if not width>=1e-90:raise ValueError("interval width unresolved")
    p=real(p,0,1)
    if p!=0 and p<1e-90:raise ValueError("probability scale unresolved")
    inside=a<x<b;left=(x-a)/width if inside else 0.;right=(b-x)/width if inside else 0.
    cdf=0. if x<=a else 1. if x>=b else left if left<=right else 1-right
    survival=1. if x<=a else 0. if x>=b else 1-left if left<=right else right
    q=a if p==0 else b if p==1 else weighted(a,b,p)
    if q<a or q>b:raise ValueError("quantile outside interval")
    return dict(pdf=1/width if a<=x<b else 0.,cdf=cdf,survival=survival,mean=weighted(a,b,.5),variance=width*width/12,quantile=q,quantileInteriorResolved=p in (0,1) or a<q<b,cdfEndpointRounded=inside and cdf in (0,1),survivalEndpointRounded=inside and survival in (0,1))
def frac(a,b):
    if b<=0:raise ArithmeticError("denominator")
    g=gcd(a,b);return a//g,b//g
def show(r):return list(map(str,r))
def num(r):return float(r[0])/float(r[1])
def sum_power(n,m,d,power):
    return sum((-1)**k*comb(n,k)*(m-k*d)**power for k in range(n+1) if m-k*d>0)
def exact_mean(n,m,d):
    if m<=0:return dict(cdf=(0,1),survival=(1,1),pdf=(1,1) if n==1 and m==0 else (0,1))
    if m>=d:return dict(cdf=(1,1),survival=(0,1),pdf=(0,1))
    den=factorial(n)*d**n;c=sum_power(n,n*m,d,n)
    pdf=(1,1) if n==1 else frac(n*sum_power(n,n*m,d,n-1),factorial(n-1)*d**(n-1))
    if not 0<=c<=den or pdf[0]<0:raise ArithmeticError("exact distribution certificate")
    return dict(cdf=frac(c,den),survival=frac(den-c,den),pdf=pdf)
def threshold(m,d):
    d=integer(d,1,64);return integer(m,0,d),d
def normal_approx(n,m,d):
    z=(2*m-d)/d*sqrt(3*n);r=normal_law(z) if abs(z)<=38 else None
    return dict(z=z,cdf=None if r is None else r['cdf'],survival=None if r is None else r['survival'])
def uniform_mean_law(n,m,d):
    n=integer(n,1,10);m,d=threshold(m,d);r=exact_mean(n,m,d)
    return {**{k:num(v) for k,v in r.items()},**{k+"Exact":show(v) for k,v in r.items()}, "meanExact":["1","2"],"varianceExact":show(frac(1,12*n)),"normal":normal_approx(n,m,d)}
def mode_check(mode):
    if mode not in ("fresh","copied"):raise ValueError("sample mode")
    return mode
def uniform_mean_tail(n,m,d,mode="fresh"):
    n=integer(n,1,4096);m,d=threshold(m,d)
    if m==0:raise ValueError("positive tolerance required")
    mode=mode_check(mode);effective=n if mode=="fresh" else 1
    top,bottom=d*d,12*effective*m*m;bound=frac(top,bottom) if top<bottom else (1,1);exact=None
    if 2*m>=d:exact=(0,1)
    elif effective<=10:
        r=exact_mean(effective,d-2*m,2*d)["cdf"];exact=frac(2*r[0],r[1])
    return dict(varianceExact=show(frac(1,12*effective)),chebyshevBound=num(bound),chebyshevExact=show(bound),tail=None if exact is None else num(exact),tailExact=None if exact is None else show(exact))
def draw(seed):
    r=open_uniform(seed);u=2*r["seed"]+1
    if r["value"]*DEN!=u:raise ArithmeticError("midpoint correspondence")
    return u,r["seed"]
def seeded_uniform_trace(seed,n):
    seed=integer(seed,0,MOD-1);n=integer(n,0,4096);running=0;numerators=[];prefix=[];means=[]
    for k in range(1,n+1):
        u,seed=draw(seed);running+=u;numerators.append(u);prefix.append(running);means.append(running/(k*DEN))
    return dict(seed=seed,numerators=numerators,denominator=DEN,prefixNumerators=prefix,prefixMeans=means)
def uniform_mean_experiment(seed,n,repetitions,m,d,mode="fresh"):
    seed=integer(seed,0,MOD-1);n=integer(n,1,512);repetitions=integer(repetitions,1,4096);m,d=threshold(m,d);mode=mode_check(mode)
    if n*repetitions>16384:raise ValueError("draw budget")
    denominator=n*DEN;means=[];standardized=[];effective=n if mode=="fresh" else 1;hits=0
    for _ in range(repetitions):
        s=0
        if mode=="copied":u,seed=draw(seed);s=n*u
        else:
            for _ in range(n):u,seed=draw(seed);s+=u
        hits+=s*d<=m*denominator;means.append(s);standardized.append((s-denominator//2)/denominator*sqrt(12*n))
    cdf=hits/repetitions;mc=sqrt(cdf*(1-cdf)/repetitions);exact=exact_mean(effective,m,d)["cdf"] if effective<=10 else None
    return dict(seed=seed,draws=effective*repetitions,mode=mode,meanNumerators=means,denominator=denominator,standardized=standardized,hits=hits,empiricalCdf=cdf,mcSE=mc,idealVariance=1/(12*effective),idealCdf=None if exact is None else num(exact),idealCdfExact=None if exact is None else show(exact),normal=normal_approx(n,m,d) if mode=="fresh" else None)
