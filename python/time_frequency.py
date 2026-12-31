"""Bounded real STFT, weighted overlap-add, and discrete convolution."""
import math
from .fourier import fourier_coefficients
from .radix2_fft import radix2_fft
LIMIT=1e100;MIN=1e-150;MAX_N=16384;MAX_FRAME=2048;MAX_FFT=4096;MAX_CELLS=262144
def _pow2(n):return n>0 and not n&(n-1)
def _integer(v,lo,hi):return type(v) is int and lo<=v<=hi
def _bounded(v,lim=LIMIT,minimum=MIN):return type(v) in (int,float) and -lim<=v<=lim and math.isfinite(v) and (v==0 or abs(v)>=minimum)
def _real_input(x,cap=MAX_N):
    if not isinstance(x,(list,tuple)) or not 1<=len(x)<=cap or not all(_bounded(v) for v in x):raise ValueError('bad real samples')
    return list(map(float,x))
def _sum(values):
    a=c=0.
    for v in values:
        t=a+v;c+=(a-t)+v if abs(a)>=abs(v) else (v-t)+a;a=t
    return a+c
def _transform(a,inverse=False):
    if _pow2(len(a)):return radix2_fft(a,inverse)
    t=fourier_coefficients([(x,-y if inverse else y) for x,y in a]);n=len(a)
    return [[x*n,-y*n] if inverse else [x,y] for _,x,y in t]
def _real_transform(a):
    n=len(a);f=_transform([(v,0.) for v in a]);f[0]=[_sum(a)/n,0.]
    if n%2==0:f[n//2]=[_sum(-v if i%2 else v for i,v in enumerate(a))/n,0.]
    for k in range(1,(n+1)//2):
        r=(f[k][0]+f[n-k][0])/2;i=(f[k][1]-f[n-k][1])/2
        f[k]=[r,i];f[n-k]=[r,-i]
    return f
def frame_window(n,kind='hann'):
    if not _integer(n,1,MAX_FRAME) or kind not in ('rectangular','hann','hamming'):raise ValueError('bad frame window')
    return [1. if kind=='rectangular' or n==1 else math.sin(math.pi*j/n)**2 if kind=='hann' else .08+.92*math.sin(math.pi*j/n)**2 for j in range(n)]
def _plan(n,L,hop,F,fs,kind,boundary,center):
    if not _integer(n,1,MAX_N) or not _integer(L,1,MAX_FRAME) or not _integer(hop,1,MAX_FFT) or not _integer(F,L,MAX_FFT) or (not _pow2(F) and F>256) or type(fs) not in (int,float) or not 1e-12<=fs<=1e12 or boundary not in ('zero','valid') or type(center) is not bool or (boundary=='valid' and center):raise ValueError('bad STFT plan')
    fs=float(fs);w=frame_window(L,kind);first=-(L//2) if center else 0
    last=(n-L)//hop if boundary=='valid' else (n-1+hop-1)//hop if center else (n-1)//hop
    if last<0 or (last+1)*F>MAX_CELLS:raise ValueError('empty or oversized STFT plan')
    starts=[first+i*hop for i in range(last+1)]
    return dict(starts=starts,times=[(s+(L-1)/2)/fs for s in starts],windowWeights=w,windowPower=_sum(v*v for v in w),frequencyHz=[k*fs/F for k in range(F//2+1)],backend='radix2' if _pow2(F) else 'direct')
def stft(samples,L,hop,F=None,fs=1.,kind='hann',boundary='zero',center=True):
    F=L if F is None else F;x=_real_input(samples);p=_plan(len(x),L,hop,F,fs,kind,boundary,center);w=p['windowWeights']
    frames=[_real_transform([x[s+j]*w[j] if j<L and 0<=s+j<len(x) else 0. for j in range(F)]) for s in p['starts']]
    amplitude=[[math.hypot(r,i)*math.sqrt((1 if k==0 or F%2==0 and k==F//2 else 2)*F/p['windowPower']) for k,(r,i) in enumerate(f[:F//2+1])] for f in frames]
    power=[[v*v for v in r] for r in amplitude];density=[[(v*math.sqrt(F/fs))**2 for v in r] for r in amplitude]
    return dict(**p,frames=frames,power=power,density=density,signalLength=len(x),frameLength=L,hop=hop,fftLength=F,sampleRate=float(fs),kind=kind,boundary=boundary,center=center,binWidthHz=fs/F)
def _check_frame(f,F):
    if not isinstance(f,(list,tuple)) or len(f)!=F or any(not isinstance(v,(list,tuple)) or len(v)!=2 or not all(_bounded(x,2e100,0.) for x in v) for v in f):raise ValueError('bad inverse frame')
    f=[list(map(float,v)) for v in f]
    for k in range(F):
        r=f[(-k)%F]
        if f[k][0]!=r[0] or f[k][1]!=-r[1]:raise ValueError('non-Hermitian inverse frame')
    return f
def inverse_stft(frames,n,L,hop,F=None,fs=1.,kind='hann',boundary='zero',center=True):
    F=L if F is None else F;p=_plan(n,L,hop,F,fs,kind,boundary,center);w=p['windowWeights']
    if not isinstance(frames,(list,tuple)) or len(frames)!=len(p['starts']):raise ValueError('inverse frame count')
    num=[0.]*n;cor=[0.]*n;coverage=[0.]*n
    for start,f in zip(p['starts'],frames):
        y=_transform(_check_frame(f,F),True);sc=max(abs(v) for r in y for v in r) or 1.
        if any(abs(v[1])>1e-10*sc for v in y):raise ValueError('nonreal inverse frame')
        for j in range(L):
            k=start+j
            if not 0<=k<n:continue
            v=w[j]*y[j][0];t=num[k]+v;cor[k]+=(num[k]-t)+v if abs(num[k])>=abs(v) else (v-t)+num[k];num[k]=t;coverage[k]+=w[j]*w[j]
    maxcov=max(coverage);mincov=min(coverage)
    if not mincov>1e-12*maxcov:raise ValueError('unresolved overlap-add coverage')
    samples=[(v+c)/d for v,c,d in zip(num,cor,coverage)]
    if not all(map(math.isfinite,samples)):raise ValueError('nonfinite synthesis')
    return dict(samples=samples,coverage=coverage,minCoverage=mincov,maxCoverage=maxcov,backend=p['backend'])
def _convolution(a,b,circular):
    a=_real_input(a,4096);b=_real_input(b,4096)
    if circular and len(a)!=len(b):raise ValueError('circular length mismatch')
    n=len(a) if circular else len(a)+len(b)-1;F=n if circular else 1
    while F<n:F*=2
    if not _pow2(F) and F>256:raise ValueError('unsupported circular length')
    sa=max(map(abs,a)) or 1.;sb=max(map(abs,b)) or 1.
    x=_real_transform([a[i]/sa if i<len(a) else 0. for i in range(F)]);y=_real_transform([b[i]/sb if i<len(b) else 0. for i in range(F)])
    z=_transform([[F*(r*u-i*v),F*(r*v+i*u)] for (r,i),(u,v) in zip(x,y)],True)
    scale=sa*sb;samples=[r*scale for r,i in z[:n]]
    if not all(map(math.isfinite,samples)):raise ValueError('nonfinite convolution')
    direct=len(a)*len(b)<=65536;corrections=0;reference_residual=0. if direct else None
    if direct:
        for k in range(n):
            lo=0 if circular else max(0,k-len(b)+1);hi=len(a)-1 if circular else min(k,len(a)-1)
            ref=_sum(a[i]*b[(k-i)%n if circular else k-i] for i in range(lo,hi+1))
            d=abs(samples[k]-ref);reference_residual=max(reference_residual,d/scale)
            if d>5e-10*max(abs(samples[k]),abs(ref)):samples[k]=ref;corrections+=1
    return dict(samples=samples,fftLength=F,backend='radix2' if _pow2(F) else 'direct',directReference=direct,corrections=corrections,referenceResidual=reference_residual)
def linear_convolution(a,b):return _convolution(a,b,False)
def circular_convolution(a,b):return _convolution(a,b,True)
