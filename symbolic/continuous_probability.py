"""Independent stored-binary64 mpmath/SymPy oracle; read-only unless --write."""
import sys, math
from pathlib import Path
from collections import Counter
from fractions import Fraction
import mpmath as mp
import sympy as sp
mp.mp.dps=380
P=Path(__file__).resolve().parents[1]/"tests"/"continuous-probability-fixtures.tsv"
rows=[]
def row(*a):rows.append("\t".join(map(str,a)))
def f(x):return repr(float(x))
def normq(p):return -mp.sqrt(2)*mp.erfinv(1-2*mp.mpf(p))
for z in sorted(set([0.,-0.,1e-16,-1e-16,1e-8,-1e-8,.1,-.1,1.,-1.,math.sqrt(3),math.nextafter(math.sqrt(3),0),math.nextafter(math.sqrt(3),math.inf),-math.sqrt(3)]+[s*x for s in [-1,1] for x in [2,4,6,8,10,15,20,25,30,35,37,37.5,38]])):
    x=mp.mpf(z);q=mp.erfc(x/mp.sqrt(2))/2
    row("N",f(z),f(mp.exp(-x*x/2)/mp.sqrt(2*mp.pi)),f(1-q),f(q))
for p in sorted(set([1e-300,1e-250,1e-160,1e-100,1e-50,1e-25,1e-18,1e-15,1e-12,1e-8,.00001,.001,.01,.05,.1,.24999999999999997,.25,math.nextafter(.25,1),.3,.499999999,.49999999999,math.nextafter(.5,0),.5,math.nextafter(.5,1),.500000001,.7,.75,.9,.99,.999999,math.nextafter(1.,0)])):
    row("Q",f(p),f(normq(p)))
mp.mp.dps=100
def law(lam,k):
    l=mp.mpf(lam)
    if l==0:return (mp.mpf(k==0),mp.mpf(1),mp.mpf(0))
    a=mp.exp(-l)*l**k/mp.factorial(k)
    # lower regularized incomplete gamma equals upper Poisson tail.
    sf=mp.gammainc(k+1,0,l)/mp.factorial(k)
    c=mp.gammainc(k+1,l,mp.inf)/mp.factorial(k)
    return a,c,sf
for l in [0.,.125,.5,1.,1.375,10.,32.125,64.]:
    for k in sorted(set([0,1,2,int(l),int(l)+1,16,64,128,192,256])):
        row("P",f(l),k,*map(f,law(l,k)))
def pq(l,p):
    if not l:return 0
    t=mp.mpf(p);lo=-1;hi=256
    while hi-lo>1:
        m=(hi+lo)//2
        if law(l,m)[1]>=t:hi=m
        else:lo=m
    return hi
for l in [0.,.125,.5,1.,10.,32.125,64.]:
    for p in [1e-300,1e-15,.001,.1,.5,.9, .99999, math.nextafter(1.,0)]:
        row("K",f(l),f(p),pq(l,p))
def uniform(s):
    s=(1664525*s+1013904223)%(2**32)
    return Fraction(2*s+1,2**33),s
# LCG has full period by Hull-Dobell criteria; no claim of random independence.
assert math.gcd(1013904223,2**32)==1 and (1664525-1)%4==0
for seed in [0,1,42,2**32-1,634785765]:
    u,s=uniform(seed);row("U",seed,f(u),s)
for kind,seed,n,l in [("normal",0,12,0),("normal",42,19,0),("normal",2**32-1,25,0),("poisson",1,19,.125),("poisson",42,21,64),("poisson",2**32-1,11,0)]:
    s=seed;v=[]
    for _ in range(n):
        u,s=uniform(s);v.append(normq(float(u)) if kind=="normal" else pq(l,float(u)))
    row("S",kind,seed,n,l,",".join(map(f,v)),s)
for seed,n,r,confidence in [(42,16,64,.95),(1,1,32,.8),(0,8,19,.99),(2**32-1,4,17,.5)]:
    s=seed;v=[]
    for _ in range(r):
        a=[]
        for _ in range(n):
            u,s=uniform(s);a.append(normq(float(u)))
        v.append(mp.fsum(a)/n)
    crit=-normq((1-confidence)/2);se=1/mp.sqrt(n);hw=crit*se;hits=sum(abs(x)<=hw for x in v);cov=mp.mpf(hits)/r
    row("C",seed,n,r,f(confidence),s,hits,*map(f,[cov,mp.sqrt(cov*(1-cov)/r),mp.fsum(v)/r,mp.sqrt(mp.fsum(x*x for x in v)/r),se,crit,hw]),",".join(map(f,v)))
# Exact proof/reference identities: standard Gaussian moments and finite Poisson recurrence.
x=sp.Symbol('x',real=True);l=sp.Symbol('l',positive=True);k=sp.Symbol('k',integer=True,nonnegative=True)
pdf=sp.exp(-x*x/2)/sp.sqrt(2*sp.pi)
assert sp.integrate(pdf,(x,-sp.oo,sp.oo))==1
assert sp.integrate(x*pdf,(x,-sp.oo,sp.oo))==0
assert sp.integrate(x*x*pdf,(x,-sp.oo,sp.oo))==1
assert sp.simplify((sp.exp(-l)*l**(k+1)/sp.factorial(k+1))/(sp.exp(-l)*l**k/sp.factorial(k))-l/(k+1))==0
assert sp.simplify(sp.summation(sp.exp(-l)*l**k/sp.factorial(k),(k,0,sp.oo)))==1
content="# independent mpmath stored-binary64 and Fraction references\n"+"\n".join(rows)+"\n"
if "--write" in sys.argv:P.write_text(content)
else:assert P.read_text()==content,"fixture mismatch"
print("Verified",len(rows),dict(Counter(r[0] for r in rows)),"+ five symbolic identities")
