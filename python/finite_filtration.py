"""Exact finite filtration certificates and stable standard distributions."""
from math import gcd, isfinite, exp, expm1, log, log1p
SIZE,TIMES,BOUND=128,32,10**6
def _int(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi:raise ValueError("invalid exact integer")
    return x
def _seq(x):
    if not isinstance(x,(list,tuple)):raise ValueError("expected list or tuple")
    return x
def _row(a,n,lo,hi):
    if len(_seq(a))!=n:raise ValueError("invalid row shape")
    return [_int(x,lo,hi) for x in a]
def _weights(w):
    if not 1<=len(_seq(w))<=SIZE:raise ValueError("invalid outcome count")
    return _row(w,len(w),1,BOUND)
def _fraction(p,q):
    g=gcd(p,q);return [p//g,q//g]
def _mean(w,v):return _fraction(sum(x*y for x,y in zip(w,v)),sum(w))
def _conditional(w,v,p):
    m=[0]*len(w);s=m[:]
    for a,b,j in zip(w,v,p):m[j]+=a;s[j]+=a*b
    return [_fraction(s[j],m[j]) for j in p]
def finite_conditional_mean_exact(w,v,p):
    w=_weights(w);n=len(w);return _conditional(w,_row(v,n,-BOUND,BOUND),_row(p,n,0,n-1))
def _measurable(p,v):
    seen={}
    for a,b in zip(p,v):
        if a in seen and seen[a]!=b:return False
        seen[a]=b
    return True
def _certificates(w,P,X,refining):
    adapted=all(_measurable(p,v) for p,v in zip(P,X));next_means=[_conditional(w,v,p) for p,v in zip(P,X[1:])]
    return adapted,refining and adapted and all(all(d==1 and n==x for (n,d),x in zip(u,v)) for u,v in zip(next_means,X)),next_means
def finite_filtration_certificate(w,partitions,values,stops):
    w=_weights(w);n=len(w);T=len(_seq(partitions))
    if not 1<=T<=TIMES or len(_seq(values))!=T:raise ValueError("invalid process shape")
    P=[_row(p,n,0,n-1) for p in partitions];X=[_row(v,n,-BOUND,BOUND) for v in values];tau=_row(stops,n,0,T-1)
    refining=all(_measurable(p,prior) for p,prior in zip(P[1:],P));events=all(_measurable(p,[s<=t for s in tau]) for t,p in enumerate(P))
    adapted,martingale,next_means=_certificates(w,P,X,refining)
    stopped=[[X[min(s,t)][i] for i,s in enumerate(tau)] for t in range(T)]
    sa,sm,_=_certificates(w,P,stopped,refining)
    return dict(refining=refining,adapted=adapted,martingale=martingale,stoppingTime=refining and events,nextMeans=next_means,stopped=stopped,stoppedAdapted=sa,stoppedMartingale=sm,initialExpectation=_mean(w,X[0]),terminalExpectation=_mean(w,X[-1]),stoppedExpectation=_mean(w,stopped[-1]))
def _real(x,lo,hi):
    if type(x) not in (int,float) or not lo<=x<=hi or not isfinite(x):raise ValueError("invalid real parameter")
    return float(x)
def _non_tiny(x):
    if x!=0 and abs(x)<1e-100:raise ValueError("outside supported scale")
    return x
def _rate(r):return _real(r,1e-100,1e100)
def exponential_distribution_reference(rate,x):
    rate=_rate(rate);x=_non_tiny(_real(x,-1e100,1e100));mean=1/rate;variance=mean*mean
    if x<0:return dict(pdf=0.,cdf=0.,survival=1.,logPdf=None,logSurvival=0.,mean=mean,variance=variance)
    z=rate*x;lp=log(rate)-z;survival=exp(-z);pdf=rate*survival if survival>=2.2250738585072014e-308 else exp(lp)
    return dict(pdf=pdf,cdf=0. if z==0 else -expm1(-z),survival=survival,logPdf=lp,logSurvival=0. if z==0 else -z,mean=mean,variance=variance)
def exponential_quantile_reference(rate,u):
    rate=_rate(rate);u=_non_tiny(_real(u,0,1))
    if u==1:raise ValueError("finite quantile requires u<1")
    return 0. if u==0 else -log1p(-u)/rate
def geometric_distribution_reference(p,k):
    p=_real(p,1e-100,1);k=_int(k,0,10**6);q=1-p;mean=q/p;variance=mean/p
    if p==1:return dict(pmf=1. if k==0 else 0.,cdf=1.,survival=0.,logPmf=0. if k==0 else None,logSurvival=None,mean=mean,variance=variance)
    lq=log1p(-p);ls=(k+1)*lq;lp=log(p)+k*lq;factor=exp(k*lq)
    return dict(pmf=p*factor if factor>=2.2250738585072014e-308 else exp(lp),cdf=-expm1(ls),survival=exp(ls),logPmf=lp,logSurvival=ls,mean=mean,variance=variance)
