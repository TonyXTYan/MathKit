"""Bounded finite support cumulants, exponential tilting and mean-target dual."""
import math
EPS=2**-52
MIN_THETA=1e-140
def _integer(x,a,b):
    if type(x) is not int or not a<=x<=b:raise ValueError("bounded integer")
    return x
def _real(x,a,b):
    if type(x) not in (float,int) or not a<=x<=b:raise ValueError("bounded finite real")
    return float(x)
def _sum(xs):
    s=c=0.
    for v in xs:
        t=s+v;c+=(s-t)+v if abs(s)>=abs(v) else (v-t)+s;s=t
    return s+c
def _prepare(values,weights):
    if not isinstance(values,(tuple,list)) or not isinstance(weights,(tuple,list)) or len(values)!=len(weights) or not 1<=len(values)<=64:raise ValueError("1..64 support entries")
    m={}
    for x,w in zip(values,weights):
        x,w=_integer(x,-1000,1000),_integer(w,0,1_000_000)
        if w:m[x]=m.get(x,0)+w
    if not m:raise ValueError("positive total weight")
    xs=sorted(m);ws=[m[x] for x in xs];total=sum(ws);num=sum(x*w for x,w in zip(xs,ws));mean=num/total;g=math.gcd(num,total);span=xs[-1]-xs[0];limit=min(64.,500/span) if span else 64.
    return dict(xs=xs,ws=ws,total=total,num=num,mean=mean,span=span,limit=limit,rational=[num//g,total//g],z=[(x*total-num)/total for x in xs])
def _exp_residual(u):
    if abs(u)>.5:return math.expm1(u)-u
    term=u*u/2;s=term
    for k in range(3,29):term*=u/k;s+=term
    return s
def _kl_factor(u):
    if abs(u)>.5:return math.exp(u)*u-math.expm1(u)
    term=u*u/2;s=term
    for k in range(3,29):term*=u/k;s+=(k-1)*term
    return s
def _exact_mean_equal(p,x):
    dy=x*2**26
    return dy.is_integer() and int(dy)*p['total']==p['num']*2**26
def _exact_mean_offset(p,x):
    split=134217729.;b=float(p['total']);prod=x*b;ca=split*x;cb=split*b
    ah=ca-(ca-x);al=x-ah;bh=cb-(cb-b);bl=b-bh
    error=((ah*bh-prod)+ah*bl+al*bh)+al*bl
    return ((prod-p['num'])+error)/b
def _evaluate(p,theta):
    theta=_real(theta,-p['limit'],p['limit'])
    if theta and abs(theta)<MIN_THETA:raise ValueError("nonzero tilt under-resolution")
    xs,ws,total,num,mean,z=[p[k] for k in ['xs','ws','total','num','mean','z']]
    anchor=xs[-1] if theta>=0 else xs[0];anchor_base=(anchor*total-num)/total;d=[x-anchor for x in xs];t=[theta*x for x in z];m=theta*anchor_base
    normalized=[w*math.exp(theta*a) for w,a in zip(ws,d)];den=_sum(normalized);probabilities=[v/den for v in normalized]
    anchor_offset=_sum(v*a for v,a in zip(normalized,d))/den
    variance=_sum(v*(a-anchor_offset)**2 for v,a in zip(normalized,d))/den
    if m<=32:
        delta=_sum(w*_exp_residual(a) for w,a in zip(ws,t))/total;centered=math.log1p(delta)
        shift=_sum(w*b*math.expm1(a) for w,b,a in zip(ws,z,t))/total/(1+delta);logs=[x-centered for x in t]
    else:
        lognorm=math.log(den/total);centered=m+lognorm;shift=anchor_base+anchor_offset;logs=[theta*a-lognorm for a in d]
    cgf=theta*mean+centered;tilted=anchor+anchor_offset if theta!=0 and abs(anchor_offset)<.25*p['span'] else mean+shift
    rate=_sum(w*_kl_factor(u) for w,u in zip(ws,logs))/total;logprobs=[-math.log1p(_sum(v for j,v in enumerate(normalized) if j!=i)/normalized[i]) if probabilities[i]>=.5 else math.log(w/total)+u for i,(w,u) in enumerate(zip(ws,logs))]
    if not all(map(math.isfinite,[centered,cgf,shift,tilted,variance,rate,*probabilities,*logprobs])) or min(centered,variance,rate)<0:raise ValueError("numerical tilt unresolved")
    return dict(support=xs.copy(),weights=ws.copy(),baseMean=mean,baseMeanRational=p['rational'].copy(),theta=theta,thetaLimit=p['limit'],centeredCgf=centered,cgf=cgf,cgfRelativeResolved=abs(cgf)>1024*EPS*(abs(theta*mean)+centered),mean=tilted,meanShift=shift,meanRelativeResolved=abs(tilted)>1024*EPS*(abs(mean)+abs(shift)),variance=variance,rate=rate,probabilities=probabilities,logProbabilities=logprobs,anchor=anchor,anchorOffset=anchor_offset)
def finite_cumulant(values,weights,theta):return _evaluate(_prepare(values,weights),theta)
def finite_tilt_for_mean(values,weights,target):
    p=_prepare(values,weights);target=_real(target,-1000,1000)
    lo_x,hi_x=p['xs'][0],p['xs'][-1];tol=128*EPS*max(1,p['span']);shift=_exact_mean_offset(p,target)
    def refuse(status):return dict(status=status,target=target,theta=None,rate=None,meanResidual=None,meanTolerance=tol,bracket=None)
    if target<lo_x or target>hi_x:return refuse('outside-support')
    if _exact_mean_equal(p,target):return dict(status='base-mean',target=target,theta=0.,rate=0.,meanResidual=0.,meanTolerance=tol,bracket=[0.,0.],state=_evaluate(p,0.))
    if target==lo_x or target==hi_x:
        w=p['ws'][0] if target==lo_x else p['ws'][-1]
        return dict(status='endpoint',target=target,theta=None,direction=-1 if target==lo_x else 1,rate=math.log1p((p['total']-w)/w),meanResidual=0.,meanTolerance=tol,bracket=None)
    if abs(shift)<=tol or min(target-lo_x,hi_x-target)<=tol:return refuse('unresolved-target')
    near=abs(shift)>.25*p['span']
    def diff(s):return s['anchorOffset']-(target-s['anchor']) if near else s['meanShift']-shift
    lo,hi=(0.,p['limit']) if shift>0 else (-p['limit'],0.)
    dl,du=diff(_evaluate(p,lo)),diff(_evaluate(p,hi))
    if dl>tol or du<-tol:return refuse('tilt-limit')
    if abs(dl)<=tol or abs(du)<=tol:return refuse('unresolved-target')
    best=None;error=math.inf
    for iterations in range(160):
        mid=lo+(hi-lo)/2
        if mid==lo or mid==hi:break
        state=_evaluate(p,mid);residual=diff(state)
        if abs(residual)<error:best=state;error=abs(residual)
        if residual==0:lo=hi=mid;break
        if residual<0:lo=mid
        else:hi=mid
        if hi-lo<=8*EPS*max(abs(lo),abs(hi)):break
    if best is None or error>tol:return refuse('unresolved-target')
    return dict(status='resolved',target=target,theta=best['theta'],rate=best['rate'],meanResidual=error,meanTolerance=tol,bracket=[min(lo,best['theta']),max(hi,best['theta'])],iterations=iterations+1,state=best)
