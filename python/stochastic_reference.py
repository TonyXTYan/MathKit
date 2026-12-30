"""Bounded dyadic supplied increment and importance reference algorithms."""
from math import exp,log,sqrt,gcd,isfinite
S=1024;MIN_NORMAL=2.2250738585072014e-308
def _int(x,l,u):
    if type(x) is not int or not l<=x<=u:raise ValueError("invalid integer tick or size")
    return x
def _vec(v,m,l,u):
    if not isinstance(v,(list,tuple)) or not 1<=len(v)<=m:raise ValueError("invalid vector size")
    return [_int(x,l,u) for x in v]
def _coarse(v,b):
    b=_int(b,1,len(v))
    if len(v)%b:raise ValueError("block must divide path length")
    return [sum(v[i:i+b]) for i in range(0,len(v),b)]
def _trace(v):
    w=q=l=r=0;path=[0]
    for d in v:l+=w*d;q+=d*d;w+=d;r+=w*d;path.append(w)
    return dict(increments=v[:],path=path,quadraticVariation=q,leftIntegral=l,rightIntegral=r,twiceMidpointIntegral=l+r)
def dyadic_increment_certificate(increments,block):
    x=_vec(increments,4096,-8192,8192);return dict(fine=_trace(x),coarse=_trace(_coarse(x,block)))
def _factor(m,s,t,d,milstein):
    a=S*S+m*t+s*d
    return (2*S*S*a+s*s*(d*d-t*S))/(2*S**4) if milstein else a/(S*S)
def _state(x,f):
    if x==0 or f==0:return 0.
    y=x*f
    if not isfinite(y) or abs(y)<MIN_NORMAL:raise ValueError("nonzero step leaves normal finite range")
    return y
def _integrate(x,m,s,t,v):
    e=[x];mi=[x]
    for d in v:e.append(_state(e[-1],_factor(m,s,t,d,False)));mi.append(_state(mi[-1],_factor(m,s,t,d,True)))
    return dict(euler=e,milstein=mi)
def paired_gbm_dyadic(x0,mu,sigma,dt,increments,block):
    x0=_int(x0,0,10**6);mu=_int(mu,-2048,2048);sigma=_int(sigma,0,2048);dt=_int(dt,1,1024)
    d=_vec(increments,512,-8192,8192);c=_coarse(d,block);T=dt*len(d)
    if T>65536:raise ValueError("time horizon exceeds 64")
    x=x0/S;W=sum(d);g=(2*S*(mu*T+sigma*W)-sigma*sigma*T)/(2*S**3);exact=0.
    if x!=0:
        try:exact=x*exp(g) if abs(g)<=700 else exp(log(x)+g)
        except OverflowError as exc:raise ValueError("exact nonzero path leaves normal finite range") from exc
        if not isfinite(exact) or exact<MIN_NORMAL:raise ValueError("exact nonzero path leaves normal finite range")
    return dict(fine=_integrate(x,mu,sigma,dt,d),coarse=_integrate(x,mu,sigma,dt*block,c),exactFinal=exact,time=T/S,terminalBrownian=W/S,logGrowth=g)
def _fraction(a,b):
    g=gcd(a,b);return [a//g,b//g]
def dyadic_importance_estimate(payoffs,weights):
    y=_vec(payoffs,128,-8192,8192);w=_vec(weights,128,0,8192)
    if len(y)!=len(w):raise ValueError("sample length mismatch")
    n=len(y);z=[a*b for a,b in zip(y,w)];Z=sum(z);W=sum(w);W2=sum(a*a for a in w);Q=sum(a*a for a in z)
    var=None if n==1 else (n*Q-Z*Z)/(n*(n-1)*S**4)
    return dict(ordinary=_fraction(Z,n*S*S),selfNormalized=None if W==0 else _fraction(Z,S*W),effectiveSize=None if W==0 else _fraction(W*W,W2),meanWeight=_fraction(W,n*S),sampleVariance=var,standardError=None if var is None else sqrt(var/n))
