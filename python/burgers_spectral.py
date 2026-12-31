"""Real periodic Fourier–Galerkin Burgers using the normalized radix2 FFT."""
import math
from .radix2_fft import radix2_fft
def real(x,a,b):
    if type(x) not in (int,float) or not a<=x<=b or not math.isfinite(x):raise ValueError('numeric domain')
    return float(x)
def integer(x,a,b):
    if type(x) is not int or not a<=x<=b:raise ValueError('integer domain')
    return x
def parameter(x,a,b):
    x=real(x,a,b)
    if x!=0 and abs(x)<1e-100:raise ValueError("nonzero parameter under resolution")
    return x
def amplitude(x):
    x=real(x,-16,16)
    if x!=0 and abs(x)<1e-100:raise ValueError('initial mode amplitude under resolution')
    return x
def prod(a,b):
    p=a*b
    if a==0 or b==0:return [0.,0.]
    def split(x):
        t=134217729*x;h=t-(t-x);return h,x-h
    ah,al=split(a);bh,bl=split(b)
    return [p,al*bl-(((p-ah*bh)-al*bh)-ah*bl)]
def summ(a):return math.fsum(a)
def checked(mean,modes,n,nu):
    mean=parameter(mean,-64,64);nu=parameter(nu,0,1)
    if not isinstance(modes,(list,tuple)):raise ValueError('modal shape')
    K=integer(len(modes),1,128);n=integer(n,8,1024)
    if n&(n-1) or n<=3*K:raise ValueError('dealias grid requires power of two N>3K')
    c=[]
    for p in modes:
        if not isinstance(p,(list,tuple)) or len(p)!=2:raise ValueError('modal pair')
        c.append([amplitude(p[0]),amplitude(p[1])])
    return mean,c,n,nu,K
def maxabs(a):return max(map(abs,a),default=0.)
def coeff(c,k):
    if k==0 or abs(k)>len(c):return [0.,0.]
    return c[k-1] if k>0 else [c[-k-1][0],-c[-k-1][1]]
def inverse(c,n):
    s=maxabs(v for p in c for v in p)
    if s==0:return [0.]*n,[0.]*n,0.,0.
    b=[[0.,0.] for _ in range(n)]
    for k,(x,y) in enumerate(c,1):b[k]=[x/s,y/s];b[n-k]=[x/s,-y/s]
    t=radix2_fft(b,True)
    return [p[0]*s for p in t],[p[0] for p in t],s,maxabs(p[1] for p in t)*s
def direct(c,k):
    re=[];im=[]
    for p in range(-len(c),len(c)+1):
        q=k-p
        if p==0 or q==0 or abs(q)>len(c):continue
        a,b=coeff(c,p);x,y=coeff(c,q);re.extend(prod(a,x)+prod(-b,y));im.extend(prod(a,y)+prod(b,x))
    return [summ(re),summ(im)]
def flux(c,normal,scale,n):
    if scale==0:return [[0.,0.] for _ in c],0
    F=radix2_fft([[x*x,0.] for x in normal]);convolution=[];threshold=1e-8*2*len(c);count=0
    for k in range(1,len(c)+1):
        x,y=F[k];r=F[n-k];a=.5*summ([x,r[0]]);b=.5*summ([y,-r[1]]);need_a=abs(a)<=threshold;need_b=abs(b)<=threshold
        exact=direct(c,k) if need_a or need_b else [0.,0.];count+=int(need_a)+int(need_b)
        convolution.append([exact[0] if need_a else (a*scale)*scale,exact[1] if need_b else (b*scale)*scale])
    return convolution,count
def energy(c,nu):
    scale=maxabs(v for p in c for v in p)
    if scale==0:return dict(fluctuationEnergy=0.,dissipation=0.,tailFraction=0.,energyUnderflow=False)
    q=[[x/scale for x in p] for p in c];sq=[summ(prod(x,x)+prod(y,y)) for x,y in q];en=summ(sq);dn=summ(t for k,v in enumerate(sq,1) for t in prod(k*k,v))
    E=(en*scale)*scale;D=((2*nu*dn)*scale)*scale;tail=c[2*len(c)//3:];ts=maxabs(v for p in tail for v in p);ratio=ts/scale;tn=0. if ts==0 else summ(t for p in tail for v in p for t in prod(v/ts,v/ts));tf=(tn/en*ratio)*ratio
    return dict(fluctuationEnergy=E,dissipation=D,tailFraction=tf,energyUnderflow=E==0 or (nu>0 and D==0) or (ts>0 and tf==0))
def energy_derivative(c,d):
    scale=maxabs(v for p in c for v in p);ds=maxabs(v for p in d for v in p)
    if scale==0 or ds==0:return 0.
    if scale<1e-150 or ds<1e-150:
        n=summ(v for (x,y),(a,b) in zip(c,d) for v in prod(x/scale,a/ds)+prod(y/scale,b/ds));return ((2*n)*scale)*ds
    return summ(v for (x,y),(a,b) in zip(c,d) for v in prod(2*x,a)+prod(2*y,b))
def state(mean,c,n,nu):
    fluct,normal,scale,imag=inverse(c,n);conv,count=flux(c,normal,scale,n);der=[]
    for k,((x,y),(a,b)) in enumerate(zip(c,conv),1):
        der.append([summ([v for w in prod(mean,k) for v in prod(w,y)]+prod(.5*k,b)+[v for w in prod(nu,-k*k) for v in prod(w,x)]),summ([v for w in prod(mean,-k) for v in prod(w,x)]+prod(-.5*k,a)+[v for w in prod(nu,-k*k) for v in prod(w,y)])])
    E=energy(c,nu);actual=energy_derivative(c,der)
    return dict(fftCalls=0 if scale==0 else 2,derivative=der,convolution=conv,directComponents=count,fluctuation=fluct,imaginaryResidual=imag,peakFluctuation=maxabs(fluct),**E,energyDerivative=actual,energyBalanceResidual=summ([actual,E['dissipation']]))
def spectral_burgers_rhs(mean,modes,n,nu=0):
    m,c,n,nu,K=checked(mean,modes,n,nu)
    return state(m,c,n,nu)
def allowed(c,z,dt,s):
    m,_,n,nu,K=z
    return all(math.isfinite(x) and abs(x)<=16 for p in c for x in p) and s['peakFluctuation']<=128 and summ([-.25]+[x for v in prod(dt,K) for x in prod(v,abs(m))+prod(v,s['peakFluctuation'])])<=0 and summ([-.5]+[x for v in prod(dt,nu) for x in prod(v,K*K)])<=0
def add(c,d,h):return [[summ([v]+prod(h,d[i][j])) for j,v in enumerate(p)] for i,p in enumerate(c)]
def final_step(c,a,b,d,e,dt):
    return [[summ([v]+[w for k,q in enumerate([a,b,d,e]) for w in prod(dt*(1/3 if k in (1,2) else 1/6),q[i][j])]) for j,v in enumerate(p)] for i,p in enumerate(c)]
def samples(mean,fluctuation):
    values=[summ([mean,v]) for v in fluctuation];s=maxabs(fluctuation);vis=0. if s==0 else maxabs(summ([v,-mean,-f]) for v,f in zip(values,fluctuation))/s
    return dict(values=values,sampleVisibility=vis)
def spectral_burgers_solve(mean,modes,n,nu,dt,steps,record_every=1):
    z=checked(mean,modes,n,nu);mean,c,n,nu,K=z;dt=real(dt,1e-12,.1);steps=integer(steps,0,512);record_every=integer(record_every,1,512)
    s=state(mean,c,n,nu);accepted=0;reason=None;frames=[];transforms=s['fftCalls'];count=s['directComponents']
    def frame(k,q,r):return dict(step=k,time=k*dt,modes=q,**{key:r[key] for key in ('fluctuationEnergy','dissipation','tailFraction','energyUnderflow','energyBalanceResidual','peakFluctuation')})
    frames.append(frame(0,c,s))
    for i in range(steps):
        if not allowed(c,z,dt,s):reason='practical step/scale limit';break
        a=s['derivative'];bc=add(c,a,dt/2);b=state(mean,bc,n,nu);transforms+=b['fftCalls'];count+=b['directComponents']
        if not allowed(bc,z,dt,b):reason='practical stage limit';break
        dc=add(c,b['derivative'],dt/2);d=state(mean,dc,n,nu);transforms+=d['fftCalls'];count+=d['directComponents']
        if not allowed(dc,z,dt,d):reason='practical stage limit';break
        ec=add(c,d['derivative'],dt);e=state(mean,ec,n,nu);transforms+=e['fftCalls'];count+=e['directComponents']
        if not allowed(ec,z,dt,e):reason='practical stage limit';break
        nxt=final_step(c,a,b['derivative'],d['derivative'],e['derivative'],dt);q=state(mean,nxt,n,nu);transforms+=q['fftCalls'];count+=q['directComponents']
        if not allowed(nxt,z,dt,q):reason='practical final stage limit';break
        c=nxt;s=q;accepted=i+1
        if accepted%record_every==0 or accepted==steps:frames.append(frame(accepted,c,s))
    if frames[-1]['step']!=accepted:frames.append(frame(accepted,c,s))
    return dict(s,resolved=accepted==steps,reason=reason,acceptedSteps=accepted,time=accepted*dt,mean=mean,modes=c,frames=frames,**samples(mean,s['fluctuation']),fftCalls=transforms,directComponentsTotal=count)
