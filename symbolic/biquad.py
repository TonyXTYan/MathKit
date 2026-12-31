"""Independent arbitrary precision design response / finite recurrence fixtures."""
import argparse,math,random,pathlib,sys
import mpmath as mp
import numpy as np
from scipy.signal import lfilter
import sympy as sp
mp.mp.dps=100
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from python.biquad import biquad,biquad_response,biquad_metrics,filter_cascade
K=('lowpass','highpass','bandpass','notch')
def reference(k,f0,q,f):
    f0,q,f=map(mp.mpf,(f0,q,f))
    theta=2*mp.pi*f0;alpha=mp.sin(theta)/(2*q);c=mp.cos(theta)
    b={'lowpass':[(1-c)/2,1-c,(1-c)/2],'highpass':[(1+c)/2,-(1+c),(1+c)/2],
       'bandpass':[alpha,0,-alpha],'notch':[1,-2*c,1]}[k]
    a=[1+alpha,-2*c,1-alpha]
    def h(w):
        z=mp.exp(-1j*w)
        return sum(v*z**j for j,v in enumerate(b))/sum(v*z**j for j,v in enumerate(a))
    w=2*mp.pi*f
    zero=(k=='lowpass' and abs(f)==mp.mpf('.5')) or (k=='highpass' and f==0) or (k=='bandpass' and (f==0 or abs(f)==mp.mpf('.5'))) or (k=='notch' and abs(f)==f0)
    if zero:return 0.,0.,None
    v=h(w);gd=-mp.im(mp.diff(h,w)/v)
    return float(v.real),float(v.imag),float(gd)
def main():
    parser=argparse.ArgumentParser();parser.add_argument('--write',action='store_true');arg=parser.parse_args()
    rng=random.Random(146);rows=[];worst=0;energyerr=0
    cases=[(k,f0,q,f) for k in K for f0 in (.005,.1,.25,.495) for q in (.25,.5,16.) for f in (0.,.5,-.5,f0,-f0,math.nextafter(f0,1),math.nextafter(f0,0),.123456789)]
    cases += [(rng.choice(K),rng.uniform(.005,.495),rng.uniform(.25,16.),rng.uniform(-.5,.5)) for _ in range(80)]
    for k,f0,q,f in cases:
        re,im,gd=reference(k,f0,q,f);r=biquad_response(k,f0,q,f)
        err=abs(complex(r['re'],r['im'])-complex(re,im))/max(1e-290,abs(complex(re,im)))
        assert err<1e-10,(k,f0,q,f,err,r,re,im)
        if gd is None:assert r['groupDelay'] is None
        else:assert abs(r['groupDelay']-gd)<1e-9*max(1,abs(gd))
        worst=max(worst,err)
        rows.append(' '.join(map(str,[k,f0,q,f,re,im,'null' if gd is None else gd])))
    for k in K:
        for f0,q in ((.005,16.),(.495,16.),(.25,.5),(.1,.707),(.1,2.)):
            c=biquad(k,f0,q);m=biquad_metrics(k,f0,q,8192);a=[1,c['a1'],c['a2']]
            a1,a2=map(mp.mpf,a[1:]);disc=mp.sqrt(a1*a1-4*a2);poles=[(-a1+disc)/2,(-a1-disc)/2];assert max(map(abs,poles))<=mp.mpf(c['rhoBound'])
            x=np.zeros(65536);x[0]=1;y=lfilter(c['b'],a,x);energy=float(y@y);error=abs(energy-m['noiseGain'])/energy
            assert abs(energy-m['noiseGain'])<=m['tailEnergy']+1e-9*energy
            assert sum(abs(y[8192:]))<=m['tailL1']+1e-10
            energyerr=max(energyerr,error)
            noise=[rng.gauss(0,1) for _ in range(256)]
            out=filter_cascade(noise,[(k,f0,q)])
            assert np.max(np.abs(np.array(out)-lfilter(c['b'],a,noise)))<1e-9
    # Independent exact-stored polynomial roots near repeated poles and boundaries.
    for f0 in (.005,.005000000000000001,.15,.25,.495):
        for q in (.25,math.nextafter(.5,0.),.5,math.nextafter(.5,1.),16.):
            for k in K:
                c=biquad(k,f0,q);a,b=map(mp.mpf,(c['a1'],c['a2']));d=mp.sqrt(a*a-4*b)
                assert max(abs((-a+d)/2),abs((-a-d)/2))<=mp.mpf(c['rhoBound'])
    # Exact finite independent-sign ensemble, not an asymptotic random estimate.
    for k in K:
        spec=(k,.1,.707);h=biquad_metrics(*spec,8)['impulse']
        out=[filter_cascade([1. if mask>>j&1 else -1. for j in range(8)],[spec])[-1] for mask in range(256)]
        assert abs(sum(out)/256)<1e-15
        assert abs(sum(x*x for x in out)/256-sum(x*x for x in h))<1e-14
    r=sp.symbols('r');N=sp.symbols('N',integer=True,nonnegative=True)
    # Algebraic finite-series remainder identities used by the metrics.
    assert sp.simplify((1+r)/(1-r)**3-(1/(1-r)+3*r/(1-r)**2+2*r*r/(1-r)**3))==0
    content='\n'.join(rows)+'\n';p=ROOT/'tests/fixtures-biquad.txt'
    if arg.write:p.write_text(content)
    else: assert p.read_text()==content
    print(f'{len(rows)} independent 100-digit complex responses; worst relative {worst:.3g}; 20 SciPy impulse/seeded-noise checks; 100 exact-binary pole checks + 1024 white-sign histories; relative finite energy difference {energyerr:.3g}; SymPy tail identity')
if __name__=='__main__':main()
