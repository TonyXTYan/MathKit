"""Bounded real spectra and discrete filters. See docs/signal-processing.md."""
from math import sin, cos, hypot, atan2, pi, tau, isfinite, fmod, fsum
try:
    from .fourier import fourier_coefficients
except ImportError:
    from fourier import fourier_coefficients

MAX_SAMPLES = 2048
MAX_VALUE = 1e100


def _bounded(x, lo, hi):
    if type(x) not in (int,float) or not lo <= x <= hi or not isfinite(x):
        raise ValueError("Expected bounded finite real number")
    return float(x)


def _data(values):
    if not isinstance(values,(list,tuple)) or not 1 <= len(values) <= MAX_SAMPLES:
        raise ValueError("Expected 1–2048 real samples")
    return [_bounded(x,-MAX_VALUE,MAX_VALUE) for x in values]


def _size(n):
    if type(n) is not int or not 1 <= n <= MAX_SAMPLES:
        raise ValueError("Expected integer length 1–2048")
    return n


def _turn_pair(turns,residual=0.):
    r=fmod(turns,1);q=round(4*r);quadrant=q%4
    # Remove the rounded quarter before adding the product residual.
    delta=(r-q/4)+residual
    if delta==0:return ((1.,0.),(0.,1.),(-1.,0.),(0.,-1.))[quadrant]
    angle=tau*delta;c,s=cos(angle),sin(angle)
    return ((c,s),(-s,c),(-c,-s),(s,-c))[quadrant]


def _sample_pair(f,j):
    product=f*j
    def split(x):
        t=134217729*x;h=t-(t-x)
        return h,x-h
    a,b=split(f);c,d=split(j)
    error=b*d-(((product-a*c)-b*c)-a*d)
    return _turn_pair(fmod(product,1),error)


def _reference_pair(phase):
    if phase==0:return 1.,0.
    if abs(phase)==pi:return -1.,0.
    if phase==pi/2:return 0.,1.
    if phase==-pi/2:return 0.,-1.
    return cos(phase),sin(phase)


def _conditioning(v,w,d):
    scale=abs(v)+abs(w)
    return 1. if scale==0 else abs(d)/scale


def window_weights(n,kind="rectangular"):
    _size(n)
    if kind not in ("rectangular","hann"):
        raise ValueError("Unknown window")
    return [1. if kind=="rectangular" or n==1 else sin(pi*j/n)**2 for j in range(n)]


def real_spectrum(samples,sample_rate,kind="rectangular",fft_length=None):
    x=_data(samples); fs=_bounded(sample_rate,1e-100,1e100); n=len(x)
    length=n if fft_length is None else _size(fft_length)
    if length<n:
        raise ValueError("FFT length must not truncate samples")
    weights=window_weights(n,kind); total=sum(weights)
    padded=[(x[j]*weights[j],0.) if j<n else (0.,0.) for j in range(length)]
    bins=[]
    for k,u,v in fourier_coefficients(padded)[:length//2+1]:
        factor=1 if k==0 or (length%2==0 and k==length//2) else 2
        bins.append(dict(frequency=k/length*fs,x=u,y=v,amplitude=factor*hypot(u,v)*length/total,
                         power=factor*(u*u+v*v)*length/n))
    return dict(coherentGain=total/n,meanSquare=sum(p[0]**2 for p in padded)/n,bins=bins)


def alias_frequency(frequency,sample_rate):
    fs=_bounded(sample_rate,1e-100,1e100)
    f=_bounded(frequency,-(2**30)*fs,(2**30)*fs)
    f=fmod(f,fs)
    if f<=-fs/2:f+=fs
    elif f>fs/2:f-=fs
    return 0. if f==0 else f


def _smooth(values,a,initial):
    result=[];y=initial
    for x in values:
        y=(1-a)*y+a*x; result.append(y)
    return result


def low_pass(samples,alpha,initial=0):
    return _smooth(_data(samples),_bounded(alpha,1e-12,1),_bounded(initial,-MAX_VALUE,MAX_VALUE))


def high_pass(samples,alpha):
    values=_data(samples);a=_bounded(alpha,1e-12,1);p=1-a
    low=high=previous=0.
    result=[]
    for x in values:
        delta=x-previous;direct=x-low;recursive=high+delta
        high=p*(direct if _conditioning(x,low,direct)>=_conditioning(high,delta,recursive) else recursive)
        low=p*low+a*x;previous=x;result.append(high)
    return result


def filter_response(alpha,frequency):
    a=_bounded(alpha,1e-12,1);f=_bounded(frequency,-.5,.5);p=1-a
    sh=sin(pi*f);u=(2*p*sh)*sh;v=p*_turn_pair(f)[1];re=a+u
    t=v/re;norm=1+t*t;ar=a/re;ur=(2*p*sh/re)*sh
    x=ar/norm;y=-ar*t/norm
    return dict(low=dict(x=x,y=y),high=dict(x=(ur+t*t)/norm,y=ar*t/norm),noiseGain=a/(2-a))


def _quadrature(x,y):
    return dict(x=x,y=y,amplitude=hypot(x,y),phase=0. if x==0 and y==0 else atan2(y,x))


def lock_in(samples,frequency,reference_phase,alpha):
    values=_data(samples);f=_bounded(frequency,-.5,.5);phase=_bounded(reference_phase,-pi,pi)
    a=_bounded(alpha,1e-12,1)
    cr,sr=_reference_pair(phase);mx=[];my=[]
    for j,x in enumerate(values):
        c,s=_sample_pair(f,j)
        mx.append(2*x*(c*cr-s*sr));my.append(-2*x*(s*cr+c*sr))
    filtered=[_quadrature(x,y) for x,y in zip(_smooth(mx,a,0.),_smooth(my,a,0.))]
    return dict(mixedX=mx,mixedY=my,filtered=filtered,
                coherent=_quadrature(fsum(mx)/len(values),fsum(my)/len(values)))
