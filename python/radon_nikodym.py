"""Exact finite Radon–Nikodym decomposition and analytic spike examples."""
from math import gcd
MAX=1000000
def _int(x,a,b):
    if type(x) is not int or not a<=x<=b:raise ValueError("bounded integer")
    return x
def _vec(v,n,signed=False):
    if not isinstance(v,(list,tuple)) or len(v)!=n:raise ValueError("matching atom vector")
    return [_int(x,-MAX if signed else 0,MAX) for x in v]
def _measure(v):
    if not isinstance(v,(list,tuple)) or not 1<=len(v)<=64:raise ValueError("1–64 atoms")
    return _vec(v,len(v))
def _q(a,b=1):
    g=gcd(a,b);return [str(a//g),str(b//g)]
def _witness(mu,nu):return next((i for i,(x,y) in enumerate(zip(mu,nu)) if x==0 and y>0),None)
def _density(mu,nu):return [None if x==0 else _q(y,x) for x,y in zip(mu,nu)]
def _dot(a,b):return sum(x*y for x,y in zip(a,b))
def finite_radon_nikodym(mu,nu,f):
    mu=_measure(mu);nu=_vec(nu,len(mu));f=_vec(f,len(mu),True)
    ac=[y if x>0 else 0 for x,y in zip(mu,nu)];sing=[y if x==0 else 0 for x,y in zip(mu,nu)];d=_density(mu,nu);w=_witness(mu,nu)
    total,ai,si=_dot(nu,f),_dot(ac,f),_dot(sing,f);transferred=0
    for i,r in enumerate(d):
        if r is None:continue
        a=int(r[0])*mu[i]*f[i];b=int(r[1]);v,rem=divmod(a,b)
        if rem:raise ArithmeticError("density transfer unresolved")
        transferred+=v
    if total!=ai+si or transferred!=ai or any(v!=a+b for v,a,b in zip(nu,ac,sing)):raise ArithmeticError("decomposition certificate failure")
    return dict(dimension=len(mu),muTotal=str(sum(mu)),nuTotal=str(sum(nu)),acMasses=list(map(str,ac)),singularMasses=list(map(str,sing)),acTotal=str(sum(ac)),singularTotal=str(sum(sing)),
      density=d,absolutelyContinuous=w is None,absoluteContinuityWitness=w,mutuallySingular=not any(ac),singularSupport=[i for i,v in enumerate(sing) if v>0],muNullAtoms=[i for i,v in enumerate(mu) if v==0],
      integral=str(total),acIntegral=str(ai),singularIntegral=str(si),densityIntegral=str(transferred),certificateValid=True)
def finite_density_chain(mu,nu,rho):
    mu=_measure(mu);nu=_vec(nu,len(mu));rho=_vec(rho,len(mu));wn,wr=_witness(mu,nu),_witness(nu,rho)
    if wn is not None or wr is not None:return dict(dimension=len(mu),status="hypotheses-fail",nuNotDominatedByMu=wn,rhoNotDominatedByNu=wr,certificateValid=False)
    a,b,c=_density(mu,nu),_density(nu,rho),_density(mu,rho);z=[];product=[]
    for i,r in enumerate(a):
        if r is None:product.append(None)
        elif b[i] is None:z.append(i);product.append(_q(0))
        else:product.append(_q(int(r[0])*int(b[i][0]),int(r[1])*int(b[i][1])))
    if product!=c:raise ArithmeticError("chain certificate failure")
    return dict(dimension=len(mu),status="verified",nuNotDominatedByMu=None,rhoNotDominatedByNu=None,nuOverMu=a,rhoOverNu=b,rhoOverMu=c,product=product,zeroExtended=z,certificateValid=True)
def shrinking_interval_spike(n,x_numerator,x_denominator,epsilon_numerator,epsilon_denominator,blocks):
    n=_int(n,1,MAX);xp=_int(x_numerator,0,MAX);xd=_int(x_denominator,1,MAX);ep=_int(epsilon_numerator,1,MAX);ed=_int(epsilon_denominator,1,MAX);blocks=_int(blocks,1,20)
    if xp>xd:raise ValueError("point outside [0,1]")
    return dict(order=n,point=_q(xp,xd),epsilon=_q(ep,ed),value=str(n if xp>0 and n*xp<xd else 0),supportMeasure=_q(1,n),strictSuperlevelMeasure=_q(1,n) if n*ed>ep else _q(0),
      integral=_q(1),l1Norm=_q(1),l2NormSquared=_q(n),essentialSupremum=str(n),pointwiseZeroFrom=str(1 if xp==0 else (xd+xp-1)//xp),pointwiseLimit="0",
      dyadicIntervals=[dict(order=str(1<<j),left=_q(1,1<<(j+1)),right=_q(1,1<<j),integralLowerBound=_q(1,2)) for j in range(blocks)],dominatorIntegralLowerBound=_q(blocks,2),certificateValid=True)
