"""Bounded continuous/discrete probability and standardized repeated-estimator references."""
import math
from .probability import next_seed
SQRT2PI=math.sqrt(2*math.pi)
LOG_SQRT_PI=math.log(math.pi)/2
MOD=2**32
P_MIN=1e-300

def _real(x,lo,hi):
    if isinstance(x,bool) or not isinstance(x,(int,float)) or not lo<=x<=hi:
        raise ValueError("outside supported real domain")
    x=float(x)
    if not math.isfinite(x) or not lo<=x<=hi: raise ValueError("outside supported real domain")
    return x

def _count(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi: raise ValueError("outside supported integer domain")
    return x

def _probability(p):
    p=_real(p,P_MIN,1)
    if p==1: raise ValueError("probability must be less than 1")
    return p

def _central(z):
    t=z/SQRT2PI;s=t;x=z*z/2
    for n in range(1,129):
        t*=(-x/n)*(2*n-1)/(2*n+1);s+=t
        if abs(t)<=2e-16*abs(s) or t==0:return s
    raise ValueError("central series unresolved")

def _upper(z):
    x=z*z/2
    if x<1.5:return .5-_central(z)
    b=x+.5;c=1e300;d=1/b;h=d
    for i in range(1,257):
        a=-i*(i-.5);b+=2;d=a*d+b
        if abs(d)<1e-300:d=1e-300
        c=b+a/c
        if abs(c)<1e-300:c=1e-300
        d=1/d;delta=d*c;h*=delta
        if abs(delta-1)<=2e-15:return .5*math.exp(-x+.5*math.log(x)-LOG_SQRT_PI)*h
    raise ValueError("tail continued fraction unresolved")

def normal_law(z):
    z=_real(z,-38,38);q=_upper(abs(z))
    return dict(pdf=math.exp(-z*z/2)/SQRT2PI,cdf=q if z<0 else 1-q,survival=1-q if z<0 else q)

def normal_quantile(p,upper_tail=False):
    p=_probability(p)
    if type(upper_tail) is not bool:raise ValueError("upper_tail must be boolean")
    if p==.5:return 0.
    sign=(-1 if p<.5 else 1)*(-1 if upper_tail else 1);tail=min(p,1-p)
    use=tail>.25;target=abs(p-.5) if use else tail
    if use and target<=1e-9:return sign*target*SQRT2PI
    lo,hi=0.,1. if use else 38.
    for _ in range(64):
        mid=lo+(hi-lo)/2
        if mid==lo or mid==hi:break
        if (_central(mid)<target if use else _upper(mid)>target):lo=mid
        else:hi=mid
    return sign*(lo+(hi-lo)/2)

def _rate(x):
    x=_real(x,0,64)
    if 0<x<.125:raise ValueError("positive lambda below supported range")
    return x

def _add(a,x):
    t=a[0]+x;a[1]+=(a[0]-t)+x if abs(a[0])>=abs(x) else (x-t)+a[0];a[0]=t

def _total(a):return a[0]+a[1]

def poisson_law(lam,k):
    lam=_rate(lam);k=_count(k,0,256)
    if lam==0:return dict(pmf=1. if k==0 else 0.,cdf=1.,survival=0.)
    term=math.exp(-lam);lower=[term,0.]
    for i in range(1,k+1):term*=lam/i;_add(lower,term)
    pmf=term;tail=[0.,0.]
    for i in range(k+1,2049):
        term*=lam/i;_add(tail,term)
        if i>lam and (term==0 or term<=2e-16*_total(tail)):break
    cdf,survival=_total(lower),_total(tail)
    if cdf<survival:survival=1-cdf
    else:cdf=1-survival
    return dict(pmf=pmf,cdf=cdf,survival=survival)

def poisson_quantile(lam,p):
    lam=_rate(lam);p=_probability(p)
    if lam==0:return 0
    lo,hi=-1,256
    while hi-lo>1:
        mid=(lo+hi)//2;r=poisson_law(lam,mid)
        if (r['cdf']>=p if p<=.5 else r['survival']<=1-p):hi=mid
        else:lo=mid
    target=p if p<=.5 else 1-p
    for k in (hi-1,hi):
        if k>=0:
            r=poisson_law(lam,k);v=r['cdf'] if p<=.5 else r['survival']
            if abs(v-target)<=2e-12*max(v,target):raise ValueError("quantile boundary unresolved")
    return hi

def open_uniform(seed):
    seed=next_seed(_count(seed,0,MOD-1));return dict(value=(seed+.5)/MOD,seed=seed)

def continuous_samples(kind,seed,n,lam=0):
    seed=_count(seed,0,MOD-1);n=_count(n,0,16384)
    if kind not in ('normal','poisson'):raise ValueError('unsupported law')
    if kind=='poisson':lam=_rate(lam)
    else:_real(lam,0,0)
    values=[]
    for _ in range(n):
        u=open_uniform(seed);seed=u['seed'];values.append(normal_quantile(u['value']) if kind=='normal' else poisson_quantile(lam,u['value']))
    return dict(values=values,seed=seed)

def mean_coverage(seed,n,repetitions,confidence=.95):
    n=_count(n,1,256);repetitions=_count(repetitions,1,4096);seed=_count(seed,0,MOD-1)
    if n*repetitions>16384:raise ValueError('draw budget exceeded')
    confidence=_real(confidence,.01,.999999)
    critical=normal_quantile((1-confidence)/2,True);se=1/math.sqrt(n)
    values=[];s=[0.,0.];sq=[0.,0.];hits=0
    for _ in range(repetitions):
        d=continuous_samples('normal',seed,n);seed=d['seed'];a=[0.,0.]
        for x in d['values']:_add(a,x)
        m=_total(a)/n;values.append(m);_add(s,m);_add(sq,m*m)
        if abs(m)<=critical*se:hits+=1
    coverage=hits/repetitions
    return dict(estimates=values,seed=seed,hits=hits,coverage=coverage,mc_se=math.sqrt(coverage*(1-coverage)/repetitions),bias=_total(s)/repetitions,rmse=math.sqrt(_total(sq)/repetitions),standard_error=se,critical=critical,half_width=critical*se)
