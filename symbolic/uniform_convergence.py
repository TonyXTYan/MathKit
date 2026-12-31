"""Independent piecewise-convolution, stored Fraction and exact LCG fixtures."""
from fractions import Fraction as F
from pathlib import Path
import math,random,sys
import sympy as sp
import mpmath as mp
mp.mp.dps=100
X=sp.Symbol("x")
def build():
    pdfs={1:[sp.Poly(1,X)]};cdfs={}
    for n in range(1,11):
        mass=sp.Rational(0);cdf=[]
        for k,p in enumerate(pdfs[n]):
            q=p.integrate();q=sp.Poly(q.as_expr()+mass-q.eval(k),X)
            cdf.append(q);mass=q.eval(k+1)
        assert mass==1;cdfs[n]=cdf
        if n<10:
            pdfs[n+1]=[sp.Poly((cdf[k].as_expr() if k<n else 1)-(cdf[k-1].as_expr().subs(X,X-1) if k else 0),X) for k in range(n+1)]
    return pdfs,cdfs
PDF,CDF=build()
def exact(n,m,d):
    if m<=0:return F(0),F(1),F(1 if n==1 and m==0 else 0)
    if m>=d:return F(1),F(0),F(0)
    x=sp.Rational(n*m,d);k=int(x)
    c=F(CDF[n][k].eval(x));p=F(PDF[n][k].eval(x))*n
    return c,1-c,p
def frac(x):return '-' if x is None else f'{x.numerator}/{x.denominator}'
def fl(x):return '-' if x is None else repr(float(x))
def ln(kind,args,vals):return kind+'|'+','.join(map(str,args))+'|'+','.join(map(str,vals))
def step(s):return (1664525*s+1013904223)%(2**32)
D=2**33
def law_cases():
    rng=random.Random(184)
    for n in range(1,11):
        for m,d in [(0,1),(1,1),(1,2),(1,64),(63,64),(1,3),(2,3)]+[(rng.randrange(d+1),d) for d in [rng.randint(1,64) for _ in range(9)]]:
            c,s,p=exact(n,m,d)
            z=mp.mpf(2*m-d)/d*mp.sqrt(3*n);q=mp.erfc(-z/mp.sqrt(2))/2
            yield ln('L',[n,m,d],[frac(c),frac(s),frac(p),frac(F(1,12*n)),fl(q),fl(1-q)])
    for n in [1,2,5,10,11,512,4096]:
        for mode in ['fresh','copied']:
            for m,d in [(1,64),(2,3),(1,2),(1,3),(63,64),(1,1),(31,64)]:
                e=n if mode=='fresh' else 1
                bound=min(F(1),F(d*d,12*e*m*m))
                tail=F(0) if 2*m>=d else 2*exact(e,d-2*m,2*d)[0] if e<=10 else None
                assert tail is None or 0<=tail<=bound
                yield ln('T',[n,m,d,mode],[frac(F(1,12*e)),frac(bound),frac(tail)])
    for a,b,x,p in [(-1e90,1e90,0,.5),(-1e90,1e90,0,math.nextafter(.5,1)),(1.,math.nextafter(1.,2.),1.,.5),(0.,1.,1.,1.),(0.,1.,0.,0.),(-1e90,1e-90,0.,1-2**-53),(1e-90,2e-90,1e-90,.5)]+[(a:=rng.uniform(-100,100),b:=a+rng.uniform(.01,100),rng.uniform(a-1,b+1),rng.random()) for _ in range(50)]:
        aa,bb,xx,pp=map(F,(a,b,x,p));w=bb-aa;cdf=max(F(0),min(F(1),(xx-aa)/w));surv=1-cdf;q=(1-pp)*aa+pp*bb
        fq=float(q);fc=float(cdf);fs=float(surv);inside=a<x<b
        yield ln('A',[a,b,x,p],[fl(1/w if aa<=xx<bb else 0),fl(cdf),fl(surv),fl((aa+bb)/2),fl(w*w/12),fl(q),int(p in (0,1) or a<fq<b),int(inside and fc in (0,1)),int(inside and fs in (0,1))])
    for seed,n in [(0,0),(0,1),(2**32-1,32),(42,128),(123,4096)]+[(rng.randrange(2**32),rng.randrange(1,40)) for _ in range(20)]:
        s=seed;nums=[];pref=[];running=0
        for _ in range(n):s=step(s);u=2*s+1;nums.append(u);running+=u;pref.append(running)
        yield ln('S',[seed,n],[s,':'.join(map(str,nums)) or '-',':'.join(map(str,pref)) or '-'])
    for seed,n,reps,m,d,mode in [(42,4,3,1,2,'fresh'),(42,4,3,1,2,'copied'),(0,512,32,1,2,'fresh'),(2**32-1,512,32,0,1,'copied'),(1,512,32,0,1,'fresh')]+[(rng.randrange(2**32),rng.randint(1,32),rng.randint(1,32),rng.randrange((d:=rng.randint(1,64))+1),d,mode) for mode in ['fresh','copied'] for _ in range(25)]:
        s=seed;nums=[];hits=0;e=n if mode=='fresh' else 1
        for _ in range(reps):
            sm=0
            for _ in range(e):s=step(s);sm+=2*s+1
            if mode=='copied':sm*=n
            nums.append(sm);hits+=sm*d<=m*n*D
        c=exact(e,m,d)[0] if e<=10 else None
        yield ln('E',[seed,n,reps,m,d,mode],[s,hits,e*reps,frac(c),':'.join(map(str,nums))])
if __name__=='__main__':
    target=Path(__file__).resolve().parents[1]/'tests/fixtures/uniform-convergence.txt'
    data='\n'.join(law_cases())+'\n'
    if '--write' in sys.argv:target.write_text(data)
    else:assert target.read_text()==data
    print(f'{len(data.splitlines())} independent exact convolution / Fraction / midpoint RNG fixtures')
