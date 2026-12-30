"""Independent exact Fraction process and high-precision distribution fixtures."""
import sys,random,math
from fractions import Fraction
from pathlib import Path
import mpmath as mp
import sympy as sp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from python.finite_filtration import *
R=random.Random(6739);mp.mp.dps=350
P=Path("tests/fixtures")
def vec(v):return ",".join(map(str,v))
def mat(v):return ";".join(vec(r) for r in v)
def pairs(v):return vec(z for f in v for z in f)
def fraction(x):return [x.numerator,x.denominator]
def expectation(w,v):return fraction(sum((Fraction(a*b,sum(w)) for a,b in zip(w,v)),Fraction()))
def conditional(w,v,p):
    return [fraction(Fraction(sum(w[i]*v[i] for i in range(len(w)) if p[i]==k),sum(w[i] for i in range(len(w)) if p[i]==k))) for k in p]
def measurable(p,v):return all(p[i]!=p[j] or v[i]==v[j] for i in range(len(p)) for j in range(len(p)))
def certificate(w,P,X,tau):
    T=len(P);n=len(w);ref=all(measurable(P[t],P[t-1]) for t in range(1,T))
    def analyze(Y):
        ad=all(measurable(P[t],Y[t]) for t in range(T));means=[conditional(w,Y[t+1],P[t]) for t in range(T-1)]
        mg=ref and ad and all(Fraction(*means[t][i])==Y[t][i] for t in range(T-1) for i in range(n))
        return ad,mg,means
    ad,mg,means=analyze(X);stop=ref and all(measurable(P[t],[u<=t for u in tau]) for t in range(T))
    Y=[[X[min(t,tau[i])][i] for i in range(n)] for t in range(T)];sa,sm,_=analyze(Y)
    result=dict(refining=ref,adapted=ad,martingale=mg,stoppingTime=stop,nextMeans=means,stopped=Y,stoppedAdapted=sa,stoppedMartingale=sm,initialExpectation=expectation(w,X[0]),terminalExpectation=expectation(w,X[-1]),stoppedExpectation=expectation(w,Y[-1]))
    if mg and stop:assert sa and sm and result["stoppedExpectation"]==result["initialExpectation"]==result["terminalExpectation"]
    return result
def cases():
    yield [1,2,3,4],[[0,0,0,0],[0,0,1,1],[0,1,2,3]],[[0]*4,[0]*4,[2,-1,4,-3]],[1,1,2,2]
    yield [1,1,1,1],[[0,0,0,0],[0,0,1,1],[0,1,2,3]],[[0]*4,[-1,-1,1,1],[-2,0,0,2]],[1,2,1,2]  # anticipative
    yield [1,1],[[0,1],[0,0]],[[1,2],[1,2]],[0,1]  # not filtration
    yield [1,1],[[0,0]],[[1,2]],[0,0]  # not adapted
    yield [10**6]*128,[[0]*128],[[10**6]*128],[0]*128
    yield [1,3],[[0,0]],[[4,4]],[0,0]
    for _ in range(40):
        n=R.randint(2,8);T=R.randint(2,5);w=[R.randint(1,9) for _ in range(n)]
        P=[[0]*n]
        for t in range(1,T):
            label={};row=[]
            for i in range(n):
                k=(P[-1][i],R.randrange(2))
                if k not in label:label[k]=len(label)
                row.append(label[k])
            P.append(row)
        # Constant process (martingale) with valid stopping rule based on observed cells.
        if _%3==0:
            k=R.randint(-10,10);X=[[k]*n for t in range(T)];tau=[T-1]*n
            for t in range(T-1):
                stop={a for a in set(P[t]) if R.randrange(2)}
                for i in range(n):
                    if tau[i]==T-1 and P[t][i] in stop:tau[i]=t
        else:
            X=[]
            for p in P:
                v=[R.randint(-10,10) for _ in range(n)];X.append([v[a] for a in p] if _%3==1 else v)
            tau=[R.randrange(T) for _ in range(n)]
            if _%7==0:P[-1]=[0]*n
        yield w,P,X,tau
    # Many nontrivial bounded fair random walks.
    for _ in range(24):
        w=[1]*8;P=[[0]*8,[i//4 for i in range(8)],[i//2 for i in range(8)],list(range(8))]
        delta=[R.randint(1,12) for _ in range(3)];X=[[0]*8]
        for t in range(1,4):X.append([X[-1][i]+delta[t-1]*(1 if (i>>(3-t))&1 else -1) for i in range(8)])
        tau=[3]*8
        for t in range(1,3):
            stop={a for a in set(P[t]) if R.randrange(2)}
            for i in range(8):
                if tau[i]==3 and P[t][i] in stop:tau[i]=t
        yield w,P,X,tau
rows=[];count_mg=0;count_stop=0;count_both=0
for w,p,x,tau in cases():
    c=certificate(w,p,x,tau)
    assert finite_filtration_certificate(w,p,x,tau)==c
    for a,b in zip(p,x):assert finite_conditional_mean_exact(w,b,a)==conditional(w,b,a)
    count_mg+=c['martingale'];count_stop+=c['stoppingTime'];count_both+=c['martingale'] and c['stoppingTime']
    flags=vec(int(c[k]) for k in ['refining','adapted','martingale','stoppingTime','stoppedAdapted','stoppedMartingale'])
    means=mat([list(z for f in row for z in f) for row in c['nextMeans']])
    rows.append("\t".join([vec(w),mat(p),mat(x),vec(tau),flags,means or "-",mat(c['stopped']),vec(c['initialExpectation']+c['terminalExpectation']+c['stoppedExpectation'])]))
data="\n".join(rows)+"\n"
if "--write" in sys.argv:(P/"finite-filtration.tsv").write_text(data)
else:assert (P/"finite-filtration.tsv").read_text()==data

# Domain truth and tails from exact binary64 rational input at 350 decimal digits.
def mpf(x):
    a,b=float(x).as_integer_ratio();return mp.mpf(a)/b
def exp_oracle(r,x):
    r,x=mpf(r),mpf(x);m=1/r;v=m*m
    if x<0:return [0.,0.,1.,None,0.,float(m),float(v)]
    z=r*x;return [float(r*mp.exp(-z)),float(-mp.expm1(-z)),float(mp.exp(-z)),float(mp.log(r)-z),float(-z),float(m),float(v)]
def geom_oracle(p,k):
    p=mpf(p);q=1-p;m=q/p;v=m/p
    if p==1:return [float(k==0),1.,0.,0. if k==0 else None,None,0.,0.]
    lq=mp.log1p(-p);ls=(k+1)*lq;lp=mp.log(p)+k*lq
    return [float(p*q**k),float(-mp.expm1(ls)),float(q**(k+1)),float(lp),float(ls),float(m),float(v)]
def compare(got,want,logfield=False):
    if want is None:assert got is None
    elif logfield:assert abs(got-want)<=max(1e-13,abs(want)*5e-12)
    else:assert abs(got-want)<=max(5e-324,abs(want)*5e-12), (got,want)
exp_cases=[(1.,0.),(1.,-1.),(1.,1e-100),(1e-100,1e-100),(1e100,8e-98),(1e100,7.5e-98),(1e100,1e100),(1e-100,1e100),(1.,744.),(1.,745.),(1.,746.),(1e100,0.)]
for _ in range(60):
    r=10**R.uniform(-100,100);z=10**R.uniform(-100,3);x=z/r
    if 1e-100<=x<=1e100:exp_cases.append((r,x))
geom_cases=[(1.,0),(1.,1),(1e-100,0),(1e-100,10**6),(.5,0),(.5,1073),(.5,1074),(.5,1075),(.01,10**6),(math.nextafter(1.,0.),0),(math.nextafter(1.,0.),20)]
for _ in range(50):geom_cases.append((10**R.uniform(-100,0),R.randrange(10**6)))
quant_cases=[(r,u) for r in [1e-100,1.,1e100] for u in [0.,1e-100,1e-30,0.5,0.99,math.nextafter(1.,0.)]]
num=[]
for r,x in exp_cases:
    want=exp_oracle(r,x);g=exponential_distribution_reference(r,x)
    for i,(a,b) in enumerate(zip(g.values(),want)):compare(a,b,i in (3,4))
    num.append(["E",repr(r),repr(x),*want])
for p,k in geom_cases:
    want=geom_oracle(p,k);g=geometric_distribution_reference(p,k)
    for i,(a,b) in enumerate(zip(g.values(),want)):compare(a,b,i in (3,4))
    num.append(["G",repr(p),str(k),*want])
for r,u in quant_cases:
    want=float(-mp.log1p(-mpf(u))/mpf(r));compare(exponential_quantile_reference(r,u),want)
    num.append(["Q",repr(r),repr(u),want])
data="".join("\t".join("-" if z is None else str(z) for z in row)+"\n" for row in num)
if "--write" in sys.argv:(P/"standard-distributions.tsv").write_text(data)
else:assert (P/"standard-distributions.tsv").read_text()==data

# Independent exact symbolic geometric finite prefix and moment equations.
p=sp.Symbol('p',positive=True);q=1-p
for n in range(1,17):assert sp.expand(sum(p*q**k for k in range(n))+q**n-1)==0
m=q/p;v=q/p**2
assert sp.simplify(m-q*(1+m))==0 and sp.simplify(v-q*v-p*q*(1+m)**2)==0
# Independent analytic exponential identities (positive rate and nonnegative support).
r,t,u=sp.symbols("r t u",positive=True)
density=r*sp.exp(-r*t)
assert sp.integrate(density,(t,0,sp.oo))==1
assert sp.integrate(t*density,(t,0,sp.oo))==1/r
assert sp.integrate(t*t*density,(t,0,sp.oo))==2/r**2
assert sp.simplify(sp.diff(1-sp.exp(-r*t),t)-density)==0
assert sp.simplify(sp.exp(-r*(t+u))/sp.exp(-r*t)-sp.exp(-r*u))==0
print(f"{len(rows)} exact finite process oracles ({count_mg} martingales, {count_stop} stopping times, {count_both} valid stopped martingales); {len(num)} 350-digit distribution fixtures; 18 symbolic geometric and 5 analytic exponential identities")
