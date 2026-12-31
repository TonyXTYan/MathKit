"""Bounded calibrated second-order sections. See docs/calibrated-biquad.md."""
from math import sin, pi, sqrt, hypot, atan2, isfinite, fsum
try:
    from .signals import lock_in
except ImportError:
    from signals import lock_in
MAX=1e100
LENGTH=32768
KINDS=('lowpass','highpass','bandpass','notch')
def bound(x,l,h):
    if type(x) not in (int,float) or not l<=x<=h or not isfinite(x): raise ValueError('Bounded real required')
    return float(x)
def count(n,l,h):
    if type(n) is not int or not l<=n<=h: raise ValueError('Bounded integer required')
    return n
def half(f): return sin(pi*f),sin(pi*(.5-f))
def pair(f):
    s,c=half(abs(f))
    return 2*c*c-1,(1 if f>0 else -1 if f<0 else 0)*2*s*c
def biquad(kind,f0,q):
    if kind not in KINDS: raise ValueError('Unknown section')
    f0=bound(f0,.005,.495);q=bound(q,.25,16)
    s,c=half(f0);cos0=2*c*c-1;alpha=s*c/q;d=1+alpha;a1=-2*cos0/d;a2=(1-alpha)/d
    b={'lowpass':[s*s/d,2*s*s/d,s*s/d],'highpass':[c*c/d,-2*c*c/d,c*c/d],
       'bandpass':[alpha/d,0.,-alpha/d],'notch':[1/d,a1,1/d]}[kind]
    delta=a1*a1-4*a2
    rho=sqrt(a2) if delta<0 else (abs(a1)+sqrt(delta))/2
    if not 0<=rho: raise ValueError('Unresolved pole stability')
    if not rho+1e-12<1: raise ValueError('Unresolved pole stability')
    rho_bound=max(rho,(abs(a1)+sqrt(max(0.,delta+64*2**-52)))/2)+1e-12
    if not rho_bound<1: raise ValueError('Unresolved pole bound')
    return dict(kind=kind,f0=f0,q=q,b=b,a1=a1,a2=a2,rho=rho,rhoBound=rho_bound)
def section(spec):
    if not isinstance(spec,(list,tuple)) or len(spec)!=3: raise ValueError('Expected [kind,f0,Q]')
    return biquad(*spec)
def sections(specs):
    if not isinstance(specs,(list,tuple)): raise ValueError('Expected section list')
    count(len(specs),1,8);return [section(s) for s in specs]
def _run(x,c):
    b0,b1,b2=c['b'];x1=x2=y1=y2=0.;out=[]
    for v in x:
        y=fsum([b0*v,b1*x1,b2*x2,-c['a1']*y1,-c['a2']*y2])
        if not isfinite(y) or abs(y)>1e110: raise ValueError('Filter output outside range')
        out.append(y);x2,x1=x1,v;y2,y1=y1,y
    return out
def filter_cascade(x,specs):
    if not isinstance(x,(list,tuple)): raise ValueError('Expected sample vector')
    count(len(x),1,LENGTH);v=[bound(t,-MAX,MAX) for t in x]
    for c in sections(specs): v=_run(v,c)
    return v
def biquad_response(kind,f0,q,f):
    c=biquad(kind,f0,q);f=bound(f,-.5,.5)
    if f!=0 and abs(f)<1e-150: raise ValueError('Underresolved frequency')
    u=abs(f);s,t=half(u);co,si=pair(f);s0,t0=half(c['f0']);alpha=s0*t0/c['q']
    diff=-2*sin(pi*(u+c['f0']))*sin(pi*(u-c['f0']));dr=2*diff;di=2*alpha*si;norm=dr*dr+di*di
    nr=ni=0.
    if kind=='lowpass': nr=4*s0*s0*t*t
    elif kind=='highpass': nr=-4*t0*t0*s*s
    elif kind=='bandpass': ni=2*alpha*si
    else: nr=2*diff
    re=(nr*dr+ni*di)/norm;im=(ni*dr-nr*di)/norm;mag=hypot(re,im);zero=nr==0 and ni==0
    return dict(re=re,im=im,magnitude=mag,phase=None if zero else atan2(im,re),
                groupDelay=None if zero else (dr*(2*alpha*co)-di*(-2*si))/norm)
def cascade_response(specs,f):
    re,im,delay,defined=1.,0.,0.,True
    for c in sections(specs):
        r=biquad_response(c['kind'],c['f0'],c['q'],f);re,im=re*r['re']-im*r['im'],re*r['im']+im*r['re']
        if r['groupDelay'] is None: defined=False
        else: delay+=r['groupDelay']
    mag=hypot(re,im);defined=defined and mag!=0
    return dict(re=re,im=im,magnitude=mag,phase=atan2(im,re) if defined else None,groupDelay=delay if defined else None)
def biquad_metrics(kind,f0,q,n=8192,tolerance=1e-6):
    c=biquad(kind,f0,q);count(n,3,LENGTH);bound(tolerance,1e-12,1)
    h=_run([1.]+[0.]*n,c);energy=fsum(x*x for x in h[:n]);rho=c['rhoBound']
    k=abs(h[n])+rho*abs(h[n-1]);r=rho*rho;l1=k/(1-rho)**2;l2=k*k*(1+r)/(1-r)**3
    return dict(impulse=h[:n],noiseGain=energy,noiseGainUpper=energy+l2,tailL1=l1,tailEnergy=l2,
                settled=l1<=tolerance,enbwUnitCycles=energy/2,enbwUnitCyclesUpper=(energy+l2)/2)
def filtered_lock_in(x,f,phase,specs):
    cs=sections(specs);f=bound(f,-.5,.5)
    if f==0 or abs(f)==.5: raise ValueError('Quadrature calibration excludes DC/Nyquist')
    if any(c['kind']!='lowpass' for c in cs): raise ValueError('Lock-in requires unit-DC low-pass sections')
    r=lock_in(x,f,phase,1);a,b=r['mixedX'],r['mixedY']
    for c in cs: a,b=_run(a,c),_run(b,c)
    return dict(mixedX=r['mixedX'],mixedY=r['mixedY'],coherent=r['coherent'],
                filtered=[dict(x=u,y=v,amplitude=hypot(u,v),phase=None if u==0 and v==0 else atan2(v,u)) for u,v in zip(a,b)])
