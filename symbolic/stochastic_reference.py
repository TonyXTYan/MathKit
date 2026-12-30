"""Independent exact Fraction/SymPy and high-precision GBM references."""
from fractions import Fraction as F
from itertools import accumulate
import math,random,sys
from pathlib import Path
import mpmath as mp
import sympy as sp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from python.stochastic_reference import *
R=random.Random(6869);mp.mp.dps=150
P=Path("tests/fixtures")
def emit(name,rows):
    data="\n".join("\t".join("-" if x is None else str(x) for x in r) for r in rows)+"\n"
    f=P/name
    if "--write" in sys.argv:f.write_text(data)
    else:assert f.read_text()==data
def seq(v):return ",".join(map(str,v))
def pair(x):return [x.numerator,x.denominator]
def close(a,b):
    if b is None:assert a is None
    else:assert abs(a-b)<=max(5e-324,abs(b)*5e-12),(a,b)
def oracle_trace(d):
    W=[0]+list(accumulate(d));q=sum(z*z for z in d)
    # Independently derive left/right sums from telescoping, not production loops.
    l=(W[-1]**2-q)//2;r=(W[-1]**2+q)//2
    assert 2*l+q==W[-1]**2 and r-l==q
    return dict(increments=d,path=W,quadraticVariation=q,leftIntegral=l,rightIntegral=r,twiceMidpointIntegral=W[-1]**2)
rows=[]
paths=[([1,-1],2),([1,1],2),([8192]*64,64),([-8192,8192]*20,10),([0],1),([8192,-8191,1,0],2)]
for _ in range(66):
    b=R.randint(1,8);d=[R.randint(-8192,8192) for _ in range(b*R.randint(1,12))];paths.append((d,b))
for d,b in paths:
    c=[sum(d[i:i+b]) for i in range(0,len(d),b)];f=oracle_trace(d);q=oracle_trace(c)
    assert dyadic_increment_certificate(d,b)==dict(fine=f,coarse=q)
    assert f['path'][-1]==q['path'][-1] and f['twiceMidpointIntegral']==q['twiceMidpointIntegral']
    rows.append([seq(d),b,seq(f['path']),seq(q['path']),seq([f[k] for k in ('quadraticVariation','leftIntegral','rightIntegral','twiceMidpointIntegral')]),seq([q[k] for k in ('quadraticVariation','leftIntegral','rightIntegral','twiceMidpointIntegral')])])
emit("dyadic-increments.tsv",rows)

def path_exact(x,m,s,t,d):
    # Fraction exact products with the textbook dyadic factor formula (not integer numerator implementation).
    x,m,s,t=map(lambda z:F(z,1024),(x,m,s,t))
    e=[x];mi=[x]
    for z in d:
        z=F(z,1024);base=1+m*t+s*z
        e.append(e[-1]*base);mi.append(mi[-1]*(base+s*s*(z*z-t)/2))
    return [float(v) for v in e],[float(v) for v in mi]
gbm=[
    (1024,0,1024,1024,[-1024,1024],2), # exact zero Euler factor at first step
    (1024,-1024,0,1024,[0,0],2), # zero deterministic Euler factor
    (0,2048,2048,128,[8192]*8,8),
    (1024,0,256,1,[8192]*256+[-8192]*256,256), # wide coarse numerator
    (1000000,512,1024,128,[0]*16,4),
    (1,0,0,1,[0],1),
]
for _ in range(64):
    b=R.randint(1,4);d=[R.randint(-512,512) for _ in range(b*R.randint(1,10))]
    gbm.append((R.randint(1,1000000),R.randint(-2048,2048),R.randint(0,2048),R.randint(1,128),d,b))
G=[]
for x,m,s,t,d,b in gbm:
    c=[sum(d[i:i+b]) for i in range(0,len(d),b)]
    fe,fm=path_exact(x,m,s,t,d);ce,cm=path_exact(x,m,s,t*b,c)
    T=F(t*len(d),1024);W=F(sum(d),1024);g=(F(m,1024)-F(s,1024)**2/2)*T+F(s,1024)*W
    exact=float((mp.mpf(x)/1024)*mp.exp(mp.mpf(g.numerator)/g.denominator))
    got=paired_gbm_dyadic(x,m,s,t,d,b)
    for a,z in [(got['fine']['euler'],fe),(got['fine']['milstein'],fm),(got['coarse']['euler'],ce),(got['coarse']['milstein'],cm)]:
        for v,w in zip(a,z):close(v,w)
    close(got['exactFinal'],exact)
    assert got['time']==float(T) and got['terminalBrownian']==float(W) and got['logGrowth']==float(g)
    G.append([seq([x,m,s,t,b]),seq(d),seq(fe),seq(fm),seq(ce),seq(cm),seq([exact,float(T),float(W),float(g)])])
emit("paired-gbm.tsv",G)

cases=[([8192,-8192,1],[8192]*3),([8192]*128,[8192]*128),([0],[0]),([123],[8192]),([1,-1,0],[0,0,0]),([0,8192],[0,8192]),([8192]*128,[8192]*127+[8191])]
for _ in range(70):
    n=R.randint(1,128);cases.append(([R.randint(-8192,8192) for _ in range(n)],[R.randint(0,8192) for _ in range(n)]))
I=[]
for y,w in cases:
    Y=[F(a,1024) for a in y];W=[F(a,1024) for a in w];z=[a*b for a,b in zip(Y,W)];n=len(y)
    mean=sum(z)/n;selfnorm=sum(z)/sum(W) if sum(W) else None;ess=sum(W)**2/sum(a*a for a in W) if sum(W) else None
    # Independent centered sample variance, not production raw sums formula.
    var=sum((a-mean)**2 for a in z)/(n-1) if n>1 else None
    se=math.sqrt(float(var/n)) if var is not None else None
    expected=dict(ordinary=pair(mean),selfNormalized=None if selfnorm is None else pair(selfnorm),effectiveSize=None if ess is None else pair(ess),meanWeight=pair(sum(W)/n),sampleVariance=None if var is None else float(var),standardError=se)
    got=dyadic_importance_estimate(y,w)
    for k in ('ordinary','selfNormalized','effectiveSize','meanWeight'):assert got[k]==expected[k]
    for k in ('sampleVariance','standardError'):close(got[k],expected[k])
    I.append([seq(y),seq(w),seq(expected['ordinary']),None if selfnorm is None else seq(expected['selfNormalized']),None if ess is None else seq(expected['effectiveSize']),seq(expected['meanWeight']),expected['sampleVariance'],se])
emit("dyadic-importance.tsv",I)
# Independent symbolic moment identities for centered increments with second/fourth moments.
z,x,m,s,t=sp.symbols('z x m s t')
em=x*(1+m*t+s*z);mi=em+x*s**2*(z**2-t)/2
def expected(e):
    p=sp.Poly(sp.expand(e),z);mom={0:1,1:0,2:t,3:0,4:3*t*t}
    return sp.expand(sum(c*mom[k[0]] for k,c in p.terms()))
assert sp.simplify(expected(em)-x*(1+m*t))==0
assert sp.simplify(expected(mi)-x*(1+m*t))==0
assert sp.simplify(expected(em**2)-x*x*((1+m*t)**2+s*s*t))==0
assert sp.simplify(expected(mi**2)-x*x*((1+m*t)**2+s*s*t)-x*x*s**4*t*t/2)==0
assert sp.simplify(expected((mi-em)**2)-x*x*s**4*t*t/2)==0
print(f"{len(rows)} exact increment certificates; {len(G)} exact Fraction GBM paths and 150-digit analytic endpoints; {len(I)} exact importance/centered variance fixtures; 5 symbolic moment identities")
