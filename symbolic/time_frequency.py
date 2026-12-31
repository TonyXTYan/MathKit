"""Independent DFT/PSD/overlap-add/convolution reference; default read-only."""
import math,sys
from pathlib import Path
from fractions import Fraction
import numpy as np
import mpmath as mp
import sympy as sp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from python.time_frequency import stft,inverse_stft,linear_convolution,circular_convolution
rng=np.random.default_rng(145);mp.mp.dps=120
fixtures=[];counts={'stft':0,'inverse':0,'uncovered':0,'mp_frames':0,'convolution':0};max_spec=max_pow=max_inv=max_conv=0.
def csv(v):return ','.join(format(float(x),'.17g') for x in np.asarray(v).ravel())
def close(a,b,scale,tol=3e-11):
    a,b=np.asarray(a),np.asarray(b);assert a.shape==b.shape,(a.shape,b.shape)
    e=float(np.max(np.abs(a-b),initial=0)/(scale or 1.));assert e<=tol,(e,a,b);return e
def stft_case(x,L,H,F,fs,kind,boundary,center,high=False,fixture=True):
    global max_spec,max_pow,max_inv
    x=np.array(x,dtype=float);n=len(x);scale=np.max(np.abs(x)) or 1.
    # Independent sample-coordinate construction and vendor FFT.
    start=-L//2 if center and L%2==0 else -(L//2) if center else 0
    if boundary=='valid':starts=list(range(0,n-L+1,H))
    elif center:starts=[start+i*H for i in range(math.ceil((n-1)/H)+1)]
    else:starts=list(range(0,n,H))
    w=np.ones(L) if kind=='rectangular' or L==1 else .5-.5*np.cos(2*np.pi*np.arange(L)/L) if kind=='hann' else .54-.46*np.cos(2*np.pi*np.arange(L)/L)
    # Window endpoints are exact by definition. np.cos may differ by last bit.
    sections=np.array([[x[s+j]*w[j] if j<L and 0<=s+j<n else 0. for j in range(F)] for s in starts])
    c=np.fft.fft(sections/scale,axis=1)/F*scale
    if high:
        for row,a in zip(c,sections):
            exact=[mp.fsum(mp.mpf(float(v))*mp.exp(-2j*mp.pi*k*j/F) for j,v in enumerate(a))/F for k in range(F)]
            close(np.array([complex(v) for v in exact]),row,scale,1e-12);counts['mp_frames']+=1
    mult=np.full(F//2+1,2.);mult[0]=1.
    if F%2==0:mult[-1]=1.
    W=np.sum(w*w);amplitude=np.abs(c[:,:F//2+1])*np.sqrt(mult*F/W)
    power=amplitude**2;density=(amplitude*np.sqrt(F/fs))**2
    g=stft(x.tolist(),L,H,F,fs,kind,boundary,center);G=np.array(g['frames']);spec=G[:,:,0]+1j*G[:,:,1]
    assert g['starts']==starts;close(g['times'],[(s+(L-1)/2)/fs for s in starts],max(abs(v) for v in g['times']) or 1.);close(g['frequencyHz'],np.arange(F//2+1)*fs/F,fs)
    max_spec=max(max_spec,close(spec,c,scale))
    ps=np.max(np.abs(power)) or 1.;ds=np.max(np.abs(density)) or 1.
    max_pow=max(max_pow,close(g['power'],power,ps),close(g['density'],density,ds))
    weighted=np.sum(sections**2,axis=1)/W
    close(np.sum(g['power'],axis=1),weighted,ps*F);close(np.sum(g['density'],axis=1)*fs/F,weighted,ps*F)
    coverage=np.zeros(n)
    for s in starts:
        for j in range(L):
            if 0<=s+j<n:coverage[s+j]+=w[j]**2
    ok=min(coverage)>1e-12*max(coverage)
    if ok:
        inv=inverse_stft(g['frames'],n,L,H,F,fs,kind,boundary,center)
        e=close(inv['samples'],x,scale,3e-10);max_inv=max(max_inv,e);close(inv['coverage'],coverage,max(coverage) or 1.);counts['inverse']+=1
    else:
        try:inverse_stft(g['frames'],n,L,H,F,fs,kind,boundary,center)
        except ValueError as e:assert 'coverage' in str(e)
        else:raise AssertionError('uncovered inverse accepted')
        counts['uncovered']+=1
    if fixture:
        pairs=np.stack([c.real,c.imag],axis=-1)
        fixtures.append('|'.join(['S',csv(x),str(L),str(H),str(F),format(fs,'.17g'),kind,boundary,str(int(center)),str(int(ok)),csv(starts),csv(pairs),csv(power),csv(density),csv(coverage)]))
    counts['stft']+=1
for n in [1,3,5,8,15,24]:
    for L,H,F,kind,b,c in [(1,1,1,'hann','zero',True),(4,2,8,'hann','zero',True),(3,1,5,'hamming','zero',False),(6,3,6,'rectangular','zero',False),(4,3,4,'rectangular','valid',False),(4,2,4,'hann','zero',False),(3,5,4,'hann','zero',True)]:
        if b=='valid' and n<L:continue
        stft_case(rng.normal(size=n),L,H,F,12.,kind,b,c,high=n<=5)
for x in [[0]*8,[3.]*8,[1.,-1.]*4,[1.]+[0.]*7,np.cos(2*np.pi*2*np.arange(16)/16+.3),np.sin(2*np.pi*(.03*np.arange(24)**2))]:
    for F in [8,16,9]:
        stft_case(x,8,4,F,24.,'hann','zero',True,high=True)
for s in [1e99,1e-100,1e-150]:
    stft_case(np.array([1.,-1.,2.,-2.,3.])*s,4,2,8,1e-12,'rectangular','zero',True,high=True)
# Large actual runtime but not huge shared fixture payload.
stft_case(rng.normal(size=8192),512,256,512,16384.,'hann','zero',True,fixture=False)
# A low-rate tiny impulse must produce meaningful normal PSD in spite of tiny power.
g=stft([1e-150],1,1,4096,1e-12,'rectangular','zero',True);assert abs(g['density'][0][0]/1e-288-1)<1e-13
# Zero-padding samples the same finite-window spectrum at matching physical bins.
x=np.cos(2*np.pi*2*np.arange(8)/8+.3)
a=stft(x.tolist(),8,8,8,8.,'rectangular','valid',False);b=stft(x.tolist(),8,8,16,8.,'rectangular','valid',False)
close(np.array(a['frames'][0])*8,np.array(b['frames'][0])[::2]*16,8.)
close([sum(a['power'][0]),sum(b['power'][0])],[np.mean(x*x)]*2,1.)
# Ideal integer-grid aliases, generated numerically with phase and bounded tolerance.
t=np.arange(16);x=np.cos(2*np.pi*3*t/16+.2);y=np.cos(2*np.pi*19*t/16+.2)
close(np.array(stft(x.tolist(),8,4,8,16.)['power']),np.array(stft(y.tolist(),8,4,8,16.)['power']),1.)
# Sensitive rectangular DC: preserve the actual stored sum, not relative-to-full-scale rounding.
g=stft([1e100,1.,-1e100],3,3,3,1.,'rectangular','valid',False);assert g['frames'][0][0]==[1/3,0.]
def conv(a,b,circular,fixture=True,exact=False):
    global max_conv
    a=list(map(float,a));b=list(map(float,b));n=len(a) if circular else len(a)+len(b)-1;scale=(max(map(abs,a)) or 1.)*(max(map(abs,b)) or 1.)
    if exact:
        ar=list(map(Fraction,a));br=list(map(Fraction,b));ref=[]
        for k in range(n):
            ref.append(float(sum(ar[i]*br[(k-i)%n if circular else k-i] for i in range(len(a)) if circular or 0<=k-i<len(b))))
    else:
        ref=(np.fft.ifft(np.fft.fft(a)*np.fft.fft(b)).real if circular else np.convolve(a,b))
    g=(circular_convolution if circular else linear_convolution)(a,b)
    max_conv=max(max_conv,close(g['samples'],ref,scale,5e-10));assert g['directReference']==(len(a)*len(b)<=65536)
    if exact:
        for x,y in zip(g['samples'],ref):
            if abs(y)<1e-11*scale:assert abs(x-y)<=5e-10*abs(y)+5e-324,(a,b,x,y)
    if fixture:fixtures.append('|'.join(['C',str(int(circular)),csv(a),csv(b),csv(ref)]))
    counts['convolution']+=1
for a,b in [([1],[2]),([1,2],[3,4]),([1,0,-1],[1,2,3]),([0,0],[1,-1]),([1e100,1,-1e100],[1,1,1]),([1e-150],[1e100]),([1e-150,-1e-150],[1e-150,1e-150])]:
    conv(a,b,False,exact=True)
    if len(a)==len(b):conv(a,b,True,exact=True)
for n in [3,5,8,12,16,32]:
    for scale in [1.,1e-100,1e99]:
        a=(rng.normal(size=n)*scale).tolist();b=rng.normal(size=n).tolist();conv(a,b,False);conv(a,b,True)
conv(rng.normal(size=512),rng.normal(size=512),False,fixture=False)
conv(rng.normal(size=512),rng.normal(size=512),True,fixture=False)
# Exact finite polynomial convolution and even-N Parseval cardinal basis sanity.
z=sp.symbols('z');assert sp.expand((1+2*z)*(3+4*z))==3+10*z+8*z*z
M=sp.Matrix([[sp.I**(-k*j)/4 for j in range(4)] for k in range(4)]);assert M.conjugate().T*M==sp.eye(4)/4
folder=Path(__file__).resolve().parents[1]/'tests'/'fixtures'
expected={folder/f'time-frequency-{i//16+1}.txt':'\n'.join(fixtures[i:i+16])+'\n' for i in range(0,len(fixtures),16)}
if '--write' in sys.argv[1:]:
    folder.mkdir(parents=True,exist_ok=True)
    for p in folder.glob('time-frequency-*.txt'):p.unlink()
    for p,body in expected.items():p.write_text(body)
else:
    assert set(folder.glob('time-frequency-*.txt'))==set(expected)
    for p,body in expected.items():
        old=p.read_text().splitlines();new=body.splitlines();assert len(old)==len(new)
        for l,r in zip(old,new):
            aa,bb=l.split('|'),r.split('|');assert len(aa)==len(bb)
            for a,b in zip(aa,bb):
                if a!=b:
                    u=np.array(list(map(float,a.split(','))));v=np.array(list(map(float,b.split(','))))
                    close(u,v,np.max(np.abs(v)) or 1.,3e-10)
print('Independent NumPy/120-digit mpmath/Fraction/SymPy',counts,len(fixtures),'portable fixtures; maximum scaled spec',max_spec,'power/density',max_pow,'inverse',max_inv,'convolution',max_conv)
