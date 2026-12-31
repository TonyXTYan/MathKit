"""Bounded real Brownian and correctly coupled OU references; #151 seed reuse."""
import math
from .continuous_probability import continuous_samples
INPUT_MIN=2.**-350;STATE_MIN=2.**-450;MOD=2**32
def _real(x,lo,hi,minimum=0):
    if type(x) not in (int,float) or not lo<=x<=hi or not math.isfinite(x) or (x!=0 and abs(x)<minimum):raise ValueError("real domain")
    return float(x) if x!=0 else 0.
def _count(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi:raise ValueError("integer domain")
    return x
def _time(dt):return _real(dt,0,64,2.**-20)
def _rate(k):return _real(k,0,64,2.**-40)
def _state(x):return _real(x,-1e100,1e100,STATE_MIN)
def _vector(a,limit):
    if not isinstance(a,(list,tuple)) or not 1<=len(a)<=limit:raise ValueError("normal vector shape")
    return [_real(x,-8,8,INPUT_MIN) for x in a]
def _block(b,n):
    b=_count(b,1,n)
    if n%b:raise ValueError("block must divide steps")
    return b
def _grow(e,x):
    out=[];q=x
    for v in e:
        t=q+v;b=t-q;low=(q-(t-b))+(v-b)
        if low!=0:out.append(low)
        q=t
    if q!=0:out.append(q)
    return out
def _addprod(e,a,b):
    if a==0 or b==0:return e
    p=a*b
    if not math.isfinite(p) or abs(p)<2.2250738585072014e-308:raise ValueError("product unresolved")
    def split(x):
        c=134217729*x;h=c-(c-x);return h,x-h
    ah,al=split(a);bh,bl=split(b);lo=al*bl-(((p-ah*bh)-al*bh)-ah*bl)
    return _grow(_grow(e,lo),p)
def _combine(pairs):
    e=[]
    for a,b in pairs:e=_addprod(e,a,b)
    return math.fsum(e)
def _trace(d,b):
    e=[];q=[];p=[0.]
    for v in d:e=_grow(e,v);q=_addprod(q,v,v);p.append(math.fsum(e))
    c=[];cp=[0.];cq=[]
    for i in range(0,len(d),b):
        v=math.fsum(d[i:i+b]);c.append(v);cq=_addprod(cq,v,v);cp.append(p[i+b])
    return dict(fine=dict(increments=d[:],path=p,quadraticVariation=math.fsum(q)),coarse=dict(increments=c,path=cp,quadraticVariation=math.fsum(cq)))
def brownian_trace(normals,dt,block):
    z=_vector(normals,4096);dt=_time(dt);block=_block(block,len(z))
    if dt*len(z)>64:raise ValueError("time horizon")
    return dict(time=dt*len(z),dt=dt,block=block,**_trace([_state(math.sqrt(dt)*v) for v in z],block))
def seeded_brownian(seed,n,dt,block):
    seed=_count(seed,0,MOD-1);n=_count(n,1,4096);dt=_time(dt);block=_block(block,n)
    if dt*n>64:raise ValueError("time horizon")
    r=continuous_samples("normal",seed,n);return dict(**brownian_trace(r["values"],dt,block),seed=r["seed"],normals=r["values"])
def _coeff(k,dt):
    h=k*dt
    if h>64:raise ValueError("k*dt exceeds 64")
    if h==0:return dict(h=h,decay=1.,relaxation=0.,c=1.,v=1.,s=0.,integralVariance=dt,covariance=dt,conditionalVariance=0.)
    decay=math.exp(-h);r=-math.expm1(-h);c=r/h;v=-math.expm1(-2*h)/(2*h)
    if h<=1:
        term=1/12;series=term
        for n in range(2,32):
            term*=h*h*(2*n)/((2*n-2)*(2*n+2)*(2*n+1));series+=term
            if term<=2e-16*series:break
        s=h*math.sqrt(decay*series)
    else:s=math.sqrt(v-c*c)
    if not s>0 or not math.isfinite(s):raise ValueError("conditional OU covariance unresolved")
    return dict(h=h,decay=decay,relaxation=r,c=c,v=v,s=s,integralVariance=dt*v,covariance=dt*c,conditionalVariance=dt*s*s)
def ou_coefficients(k,dt):return _coeff(_rate(k),_time(dt))
def _params(x,k,t,s):return _state(x),_rate(k),_real(t,-1e6,1e6,INPUT_MIN),_real(s,0,1000,INPUT_MIN)
def _exact(x,t,s,a,i):
    r=a["relaxation"];pairs=[(1.,x),(r,t),(-r,x)] if a["h"]<=.5 else [(a["decay"],x),(r,t)]
    return _state(_combine([*pairs,(s,i)]))
def _euler(x,t,s,a,d):
    h=a["h"];return _state(_combine([(1.,x),(h,t),(-h,x),(s,d)]))
def ou_moments(x,k,theta,sigma,dt):
    x,k,theta,sigma=_params(x,k,theta,sigma);a=_coeff(k,_time(dt));return dict(mean=_exact(x,theta,0.,a,0.),variance=sigma*sigma*a["integralVariance"],**a)
def _noise(a,dt,z,b):
    root=math.sqrt(dt);return _state(root*z),_state(_combine([(root*a["c"],z),(root*a["s"],b)]))
def ou_coupled_step(x,k,theta,sigma,dt,z,bridge):
    x,k,theta,sigma=_params(x,k,theta,sigma);dt=_time(dt);z=_real(z,-8,8,INPUT_MIN);bridge=_real(bridge,-8,8,INPUT_MIN);a=_coeff(k,dt);d,i=_noise(a,dt,z,bridge)
    return dict(dw=d,integral=i,exact=_exact(x,theta,sigma,a,i),euler=_euler(x,theta,sigma,a,d),**a)
def _path_inputs(x,k,t,s,dt,n,b):
    x,k,t,s=_params(x,k,t,s);dt=_time(dt);b=_block(b,n);T=dt*n
    if T>64 or k*T>64:raise ValueError("time or k*time exceeds 64")
    return x,k,t,s,dt,b
def _path(x,k,t,s,dt,z,bs,b):
    a=_coeff(k,dt);ac=_coeff(k,dt*b);d=[];ints=[];ep=[x];em=[x]
    for v,w in zip(z,bs):
        dw,i=_noise(a,dt,v,w);d.append(dw);ints.append(i);ep.append(_exact(ep[-1],t,s,a,i));em.append(_euler(em[-1],t,s,a,dw))
    brown=_trace(d,b);ce=[x];cm=[x];ci=[]
    for j in range(0,len(ints),b):
        i=0.
        for v in ints[j:j+b]:i=_state(_combine([(a["decay"],i),(1.,v)]))
        ci.append(i);ce.append(_exact(ce[-1],t,s,ac,i));cm.append(_euler(cm[-1],t,s,ac,brown["coarse"]["increments"][j//b]))
    return dict(time=dt*len(z),dt=dt,block=b,brownian=brown,fine=dict(integrals=ints,exact=ep,euler=em),coarse=dict(integrals=ci,exact=ce,euler=cm),exactFinal=ep[-1],coarseExactFinal=ce[-1])
def coupled_ou_path(x,k,theta,sigma,dt,normals,bridges,block):
    z=_vector(normals,1024);bs=_vector(bridges,1024)
    if len(z)!=len(bs):raise ValueError("normal length mismatch")
    x,k,theta,sigma,dt,block=_path_inputs(x,k,theta,sigma,dt,len(z),block)
    return _path(x,k,theta,sigma,dt,z,bs,block)
def _paired(seed,n):
    r=continuous_samples("normal",seed,2*n);return r["values"][::2],r["values"][1::2],r["seed"]
def seeded_ou_path(x,k,theta,sigma,dt,seed,n,block):
    seed=_count(seed,0,MOD-1);n=_count(n,1,1024);x,k,theta,sigma,dt,block=_path_inputs(x,k,theta,sigma,dt,n,block);z,bs,seed=_paired(seed,n)
    return dict(**_path(x,k,theta,sigma,dt,z,bs,block),seed=seed,normals=z,bridges=bs)
def _stats(xs):
    n=len(xs);scale=max(map(abs,xs))
    if scale==0:return dict(mean=0.,rmse=0.,se=None if n==1 else 0.,sampleVariance=None if n==1 else 0.,rmseSe=None)
    u=[v/scale for v in xs];q=[v*v for v in u];qb=math.fsum(q)/n
    qoff=[((abs(v)-abs(xs[0]))/scale)*((abs(v)+abs(xs[0]))/scale) for v in xs];qm=math.fsum(qoff)/n
    qv=None if n==1 else math.fsum((v-qm)**2 for v in qoff)/(n-1)
    off=[v-xs[0] for v in xs];os=max(map(abs,off));sv=se=None
    if n>1:
        if os==0:sv=se=0.
        else:
            v=[x/os for x in off];m=math.fsum(v)/n;vn=math.fsum((x-m)**2 for x in v)/(n-1)
            sv=os*os*vn;se=os*math.sqrt(vn/n)
    m=xs[0]+math.fsum(off)/n if os<=abs(xs[0])/2 else math.fsum(xs)/n
    return dict(mean=m,rmse=scale*math.sqrt(qb),se=se,sampleVariance=sv,rmseSe=None if qv is None or qb==0 else scale*math.sqrt(qv/n)/(2*math.sqrt(qb)))
def ou_ensemble(x,k,theta,sigma,dt,seed,n,blocks,repetitions):
    seed=_count(seed,0,MOD-1);n=_count(n,1,1024);repetitions=_count(repetitions,1,512)
    if n*repetitions*2>16384:raise ValueError("draw budget")
    if not isinstance(blocks,(list,tuple)) or not 1<=len(blocks)<=8:raise ValueError("blocks shape")
    blocks=[_block(b,n) for b in blocks]
    if len(set(blocks))!=len(blocks):raise ValueError("duplicate blocks")
    x,k,theta,sigma,dt,_=_path_inputs(x,k,theta,sigma,dt,n,blocks[0]);errors=[[] for _ in blocks];exact=[]
    for _ in range(repetitions):
        z,bs,seed=_paired(seed,n)
        for j,b in enumerate(blocks):
            f=_path(x,k,theta,sigma,dt,z,bs,b)
            if j==0:exact.append(f["exactFinal"])
            errors[j].append(f["coarse"]["euler"][-1]-f["exactFinal"])
    s=_stats(exact);a=ou_moments(x,k,theta,sigma,dt*n);levels=[]
    for b,e in zip(blocks,errors):
        q=_stats(e);levels.append(dict(block=b,dt=b*dt,strongRmse=q["rmse"],meanError=q["mean"],weakSe=q["se"],rmseSe=q["rmseSe"]))
    return dict(seed=seed,count=repetitions,exactMean=a["mean"],exactVariance=a["variance"],sampleMean=s["mean"],sampleVariance=s["sampleVariance"],sampleMeanSe=s["se"],levels=levels)
def gbm_drift_conversion(drift,sigma,convention):
    drift=_real(drift,-64,64,INPUT_MIN);sigma=_real(sigma,0,8,INPUT_MIN)
    if convention not in ("ito","stratonovich"):raise ValueError("unknown convention")
    c=sigma*sigma/2
    return dict(itoDrift=drift if convention=="ito" else _combine([(1.,drift),(sigma,sigma/2)]),stratonovichDrift=drift if convention=="stratonovich" else _combine([(1.,drift),(-sigma,sigma/2)]),correction=c)
