"""Independent 360-digit finite exponential sums and inverse dual reference."""
import math,random,sys
from fractions import Fraction
from pathlib import Path
import mpmath as mp
import sympy as s
mp.mp.dps=360
def csv(x):return ','.join(map(str,x))
def prepare(xs,ws):
    m={}
    for x,w in zip(xs,ws):
        if w:m[x]=m.get(x,0)+w
    vals=sorted(m);w=[m[x] for x in vals];total=sum(w);base=Fraction(sum(x*a for x,a in zip(vals,w)),total);return vals,w,total,base
def ref(xs,ws,theta):
    x,w,total,base=prepare(xs,ws);th=mp.mpf(theta);mu0=mp.mpf(base.numerator)/base.denominator
    q=[a*mp.exp(th*b) for a,b in zip(w,x)];z=sum(q);ps=[v/z for v in q];cgf=mp.log(z/total);mu=sum(v*b for v,b in zip(q,x))/z
    centered=cgf-th*mu0;shift=mu-mu0;variance=sum(v*(b-mu)**2 for v,b in zip(q,x))/z;rate=th*mu-cgf;anchor=x[-1] if theta>=0 else x[0]
    if theta==0:centered=shift=rate=mp.mpf(0)
    if len(x)==1:centered=shift=variance=rate=mp.mpf(0)
    return base,[centered,cgf,mu,shift,variance,rate,mu-anchor],ps,[mp.log(p) for p in ps]
def inverse(xs,ws,target):
    x,w,total,base=prepare(xs,ws);a=mp.mpf(target);lim=min(mp.mpf(64),mp.mpf(500)/(x[-1]-x[0]));lo=-lim;hi=lim
    def mu(th):
        q=[v*mp.exp(th*b) for v,b in zip(w,x)];return sum(v*b for v,b in zip(q,x))/sum(q)
    assert mu(lo)<a<mu(hi)
    for _ in range(260):
        mid=(lo+hi)/2
        if mu(mid)<a:lo=mid
        else:hi=mid
    t=(lo+hi)/2;q=[v*mp.exp(t*b) for v,b in zip(w,x)];rate=t*a-mp.log(sum(q)/total)
    return float(t),float(rate)
def fmt(v):return csv(repr(float(x)) for x in v)
def generate():
    rng=random.Random(178);rows=[];cases=[]
    for i in range(160):
        xs=[rng.randint(-1000,1000) for _ in range(rng.randint(2,12))];ws=[rng.randint(1,1000000) for _ in xs]
        lim=min(64,500/(max(xs)-min(xs))) if max(xs)!=min(xs) else 64
        theta=rng.choice([0.,1e-140,-1e-140,1e-100,-1e-12,rng.uniform(-lim,lim),lim,-lim])
        cases.append((xs,ws,theta))
    for xs,ws in [([0,10],[1,1]),([0,1],[1,1000000]),([-1000,1000],[1000000,1]),([-1,0,1],[1,2,1]),([5,5,0],[1,3,0]),([-1,-1,2],[2,5,7]),([-1000,-999],[1,1000000])]:
        lim=min(64,500/(max(xs)-min(xs))) if max(xs)!=min(xs) else 64
        for theta in [0.,1e-140,-1e-140,1e-100,-1e-10,lim,-lim,lim/2,-lim/2]:cases.append((xs,ws,theta))
    for xs,ws,theta in cases:
        b,refvals,probs,logs=ref(xs,ws,theta)
        rows.append('|'.join(['m',csv(xs),csv(ws),repr(theta),csv([b.numerator,b.denominator]),fmt(refvals),fmt(probs),fmt(logs)]))
    for i in range(48):
        xs=sorted(rng.sample(range(-20,21),rng.randint(2,6)));ws=[rng.randint(1,1000) for _ in xs]
        theta=rng.uniform(-3,3)/(xs[-1]-xs[0]);target=float(ref(xs,ws,theta)[1][2]);tt,rate=inverse(xs,ws,target)
        rows.append('|'.join(['i',csv(xs),csv(ws),repr(target),repr(tt),repr(rate)]))
    return '\n'.join(rows)+'\n'
def symbolic():
    a,b,c,w1,w2,w3,mu=s.symbols('a b c w1 w2 w3 mu')
    xs=[a,b,c];ws=[w1,w2,w3];z=sum(ws);m=sum(x*w for x,w in zip(xs,ws));q=sum(x*x*w for x,w in zip(xs,ws))
    assert s.expand(sum((x-mu)*w for x,w in zip(xs,ws))-(m-mu*z))==0
    assert s.expand(sum((x-mu)**2*w for x,w in zip(xs,ws))-(q-2*mu*m+mu*mu*z))==0
    assert s.expand(q*z-m*m-sum(ws[i]*ws[j]*(xs[i]-xs[j])**2 for i in range(3) for j in range(i+1,3)))==0
if __name__=='__main__':
    symbolic();p=Path(__file__).resolve().parents[1]/'tests/fixtures/finite-cumulant-tilt.tsv';data=generate()
    if '--write' in sys.argv:p.write_text(data)
    else:assert p.read_text()==data
    print(f'{len(data.splitlines())} independent 360-digit fixtures and three symbolic identities')
