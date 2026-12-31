"""Independent exact finite measure references and analytic simple-function integration.
Default read-only verifies fixtures; --write regenerates.
"""
from fractions import Fraction as F
from random import Random
from pathlib import Path
from itertools import combinations
import sympy as S
import sys
D=Path(__file__).resolve().parents[1]/'tests'
def rat(v):return '-' if v is None else f'{F(v).numerator}/{F(v).denominator}'
def csv(v):return ','.join(map(str,v)) or '-'
def ds(v):return ','.join(map(rat,v))
def witness(mu,nu):
    return next((i for i in range(len(mu)) if mu[i]==0 and nu[i]!=0),None)
def line_d(mu,nu,f):
    n=len(mu);support=set(i for i,x in enumerate(mu) if x!=0);null=set(range(n))-support
    ac=[nu[i] if i in support else 0 for i in range(n)];sg=[nu[i] if i in null else 0 for i in range(n)]
    d=[F(ac[i],mu[i]) if i in support else None for i in range(n)]
    # Independently enumerate all subsets for small finite spaces and verify decomposition transfer.
    subsets=(tuple(j for j in range(n) if mask>>j&1) for mask in range(1<<n)) if n<=8 else [tuple(range(n)),tuple(support),tuple(null)]
    for sub in subsets:
        assert sum(nu[i] for i in sub)==sum(ac[i] for i in sub)+sum(sg[i] for i in sub)
        assert sum(F(mu[i])*d[i] for i in sub if i in support)==sum(ac[i] for i in sub)
    w=witness(mu,nu);iv=sum(F(nu[i])*f[i] for i in range(n));av=sum(F(ac[i])*f[i] for i in range(n));sv=sum(F(sg[i])*f[i] for i in range(n))
    return '|'.join(map(str,['d',csv(mu),csv(nu),csv(f),sum(mu),sum(nu),csv(ac),csv(sg),sum(ac),sum(sg),ds(d),'-' if w is None else w,int(not any(ac)),csv(i for i in sorted(null) if nu[i]>0),csv(sorted(null)),iv,av,sv]))
def line_c(mu,nu,rho):
    wn=witness(mu,nu);wr=witness(nu,rho);n=len(mu)
    pre=['c',csv(mu),csv(nu),csv(rho),'-' if wn is None else wn,'-' if wr is None else wr]
    if wn is not None or wr is not None:return '|'.join(map(str,pre+['fail']))
    a=[F(nu[i],mu[i]) if mu[i] else None for i in range(n)];b=[F(rho[i],nu[i]) if nu[i] else None for i in range(n)];c=[F(rho[i],mu[i]) if mu[i] else None for i in range(n)]
    z=[i for i in range(n) if mu[i]>0 and nu[i]==0];prod=[None if mu[i]==0 else 0 if nu[i]==0 else a[i]*b[i] for i in range(n)];assert prod==c
    return '|'.join(map(str,pre+['ok',ds(a),ds(b),ds(c),ds(prod),csv(z)]))
def line_s(n,xp,xd,ep,ed,blocks):
    x=F(xp,xd);eps=F(ep,ed);right=F(1,n);v=n if 0<x<right else 0
    # exact interval measure from SymPy Interval and exact arithmetic
    interval=S.Interval.open(0,S.Rational(1,n));area=F(interval.measure);assert area*n==1
    sup=area if F(n)>eps else F(0);N=1 if x==0 else -(-x.denominator//x.numerator)
    assert x==0 or F(1,N)<=x
    lower=F(0)
    for j in range(blocks):
        lo,hi=F(1,2**(j+1)),F(1,2**j);area_j=(hi-lo)*2**j;assert area_j==F(1,2);lower+=area_j
    return '|'.join(map(str,['s',n,xp,xd,ep,ed,blocks,rat(x),rat(eps),v,rat(area),rat(sup),rat(area*n),rat(area*n*n),N,rat(lower)]))
def cases():
    rng=Random(172);rows=[]
    for i in range(60):
        n=[1,2,3,8,16,64][i%6];mu=[rng.choice([0,0,rng.randint(1,1000000)]) for _ in range(n)];nu=[rng.choice([0,rng.randint(1,1000000)]) for _ in range(n)];f=[rng.randint(-1000000,1000000) for _ in range(n)]
        if i==0:mu=[0]*n;nu=[0]*n
        if i==1:mu=[0]*n;nu=[1000000]*n;f=[-1000000]*n
        if i==2:mu=[1000000]*n;nu=[1000000]*n
        rows.append(line_d(mu,nu,f));rho=[rng.choice([0,rng.randint(1,1000000)]) for _ in range(n)]
        if i%2==0:nu=[v if x else 0 for x,v in zip(mu,nu)];rho=[v if x else 0 for x,v in zip(nu,rho)]
        rows.append(line_c(mu,nu,rho))
    for i in range(60):
        n=rng.randint(1,1000000);xd=rng.randint(1,1000000);xp=rng.randint(0,xd);ep=rng.randint(1,1000000);ed=rng.randint(1,1000000);b=rng.randint(1,20)
        if i%4==0:xp,xd=1,n;ep,ed=n,1
        if i%4==1:xp=0
        if i%4==2:xp,xd=1,min(1000000,n+1)
        if i%4==3:n,xp,xd=999999,1,1000000
        rows.append(line_s(n,xp,xd,ep,ed,b))
    return rows
if __name__=='__main__':
    rows=cases()
    for i in range(0,len(rows),60):
        p=D/f'radon-nikodym-{i//60+1}.txt';ss='\n'.join(rows[i:i+60])+'\n'
        if '--write' in sys.argv:p.write_text(ss)
        else:assert p.read_text()==ss,p
    print(f'{len(rows)} independent finite measure/spike cases, exact subset and interval references')
