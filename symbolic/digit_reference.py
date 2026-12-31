"""Independent exact stored-product + high-precision softmax/backprop fixtures."""
import sys, math, random
from pathlib import Path
from fractions import Fraction as F
import mpmath as mp
import sympy as sp
mp.mp.dps=360
ROOT=Path(__file__).resolve().parents[1]
P=ROOT/"tests"
rows=[]
def encode(a):return ",".join(repr(float(v)) for v in a)
def row(*a):rows.append("\t".join(map(str,a)))
def load(kind):
    lines=(ROOT/"data"/"digits"/(kind+".tsv")).read_text().splitlines();dims=list(map(int,lines[0].split()));cursor=1;out=[]
    for d,k in zip(dims,dims[1:]):
        m=[list(map(float,line.split())) for line in lines[cursor:cursor+k]];cursor+=k;out.append(([r[1:] for r in m],[r[0] for r in m]))
    return out
def dot(a,b,c=0):return float(sum((F(x)*F(y) for x,y in zip(a,b)),F(c)))
def trans(a):return list(zip(*a))
def forward(m,x,override=None):
    traces=[];a=x
    for i,(w,b) in enumerate(m):
        z=[dot(r,a,bi) for r,bi in zip(w,b)];h=[max(0,v) for v in z] if i<len(m)-1 else z[:];used=h[:]
        if i<len(m)-1 and override is not None:used[override[0]]=override[1]
        traces.append((a,z,h,used));a=used
    sh=[mp.mpf(v)-mp.mpf(max(a)) for v in a];ex=[mp.exp(v) for v in sh];d=mp.fsum(ex);p=[float(e/d) for e in ex];lp=[float(v-mp.log(d)) for v in sh]
    return traces,a,p,lp,a.index(max(a))
def grad(m,X,Y):
    f=[forward(m,x) for x in X];dl=[]
    for (_,z,p,lp,pred),y in zip(f,Y):
        # Match parent stable target complement (rather than subtract 1).
        dl.append([-float(sum(F(p[j]) for j in range(len(p)) if j!=i)) if i==y else p[i] for i in range(len(p))])
    def outer(ds,xs):
        n=len(ds);return ([[float(sum(F(a)*F(b) for a,b in zip(d,x))/n) for x in trans(xs)] for d in trans(ds)],[float(sum(F(v) for v in d)/n) for d in trans(ds)])
    out=[outer(dl,[v[0][-1][0] for v in f])];kinks=0
    if len(m)==2:
        dh=[]
        for d,fo in zip(dl,f):
            z=fo[0][0][1];kinks+=sum(v==0 for v in z);dh.append([dot(w,d) if q>0 else 0. for w,q in zip(trans(m[1][0]),z)])
        out.insert(0,outer(dh,X))
    return out,math.fsum(-fo[3][y] for fo,y in zip(f,Y))/len(Y),sum(fo[-1]==y for fo,y in zip(f,Y)),kinks
def flatten(m):
    return [v for w,b in m for r,bi in zip(w,b) for v in [bi,*r]]
def frow(kind,x,ov=None):
    f,z,p,lp,pred=forward(load(kind),x,ov)
    row("F",kind,encode(x),"-" if ov is None else str(ov[0])+","+repr(float(ov[1])),encode([v for _,a,_,_ in f for v in a]),encode([v for _,_,a,_ in f for v in a]),encode([v for _,_,_,a in f for v in a]),encode(z),encode(p),encode(lp),pred)
r=random.Random(1729)
probes=[[0.]*64,[1.]*64,[i%17/16 for i in range(64)],[float(i%9==0) for i in range(64)],[float(i in range(24,32)) for i in range(64)]]
probes += [[r.randrange(17)/16 for _ in range(64)] for _ in range(8)]
for kind in ("linear","mlp"):
    for x in probes:frow(kind,x)
frow("mlp",probes[2],(19,2.25))
def grow(m,X,Y):
    dims=[len(m[0][0][0])]+[len(w) for w,b in m];g,loss,correct,kinks=grad(m,X,Y)
    row("G",",".join(map(str,dims)),encode(flatten(m)),";".join(encode(x) for x in X),",".join(map(str,Y)),encode(flatten(g)),repr(loss),correct,kinks)
grow([([[.5,-.75,.25],[.2,.3,-.1]],[-.1,.2])],[[.4,.5,.8],[1,0,.1]],[0,1])
grow([([[.5,-.2,.1],[-.25,.5,.2],[0.,0.,0.]],[.25,-.5,0.]),([[.3,-.4,.5],[-.2,.3,.6]],[.1,-.1])],[[.2,.4,.8],[1.,0.,1.],[0.,0.,0.]],[0,1,1])
grow([([[float(i%3-1),.125,0.] for i in range(20)],[.25]*20),([[.01*(i+1) for i in range(20)],[-.02*(i+1) for i in range(20)],[.03]*20],[.1,-.1,.05])],[[.5,1,0],[0,.5,.25]],[2,1])
grow([([[0.,0.],[0.,0.]],[0.,0.])],[[0.,0.],[1.,1.]],[0,1])
for gap in [40,100,700]:
    d=gap//20;grow([([[20.]*d,[0.]*d],[0.,0.])],[[1.]*d],[0])
# 10 exact random compact smooth examples.
for _ in range(10):
    w=[[r.randrange(-8,9)/8 for j in range(3)] for i in range(4)];b=[r.randrange(-8,9)/8 for i in range(4)]
    v=[[r.randrange(-8,9)/8 for j in range(4)] for i in range(3)];c=[r.randrange(-8,9)/8 for i in range(3)]
    grow([(w,b),(v,c)],[[r.randrange(17)/16 for _ in range(3)] for _ in range(3)],[0,1,2])
# Exact symbolic local chain rule for active branch; ReLU strict-negative branch is zero.
a,b,x,v,c=sp.symbols("a b x v c",real=True);z=v*(a*x+b)+c;loss=sp.log(1+sp.exp(-z))
assert sp.simplify(sp.diff(loss,a)-(-1/(1+sp.exp(z)))*v*x)==0
assert sp.simplify(sp.diff(loss,b)-(-1/(1+sp.exp(z)))*v)==0
assert sp.simplify(sp.diff(loss,v)-(-1/(1+sp.exp(z)))*(a*x+b))==0
assert sp.diff(sp.log(1+sp.exp(-c)),a)==0
header="# independently rounded exact stored Fraction affine, mpmath 360-digit probabilities, conditional backprop\n"
parts=[];chunk=header
for r in rows:
    if len(chunk)+len(r)+1>20000 and chunk!=header:parts.append(chunk);chunk=header
    chunk+=r+"\n"
parts.append(chunk)
for i,content in enumerate(parts,1):
    path=P/f"digit-depth-fixtures-{i}.tsv"
    if "--write" in sys.argv:path.write_text(content)
    else:assert path.read_text()==content,path
assert len(list(P.glob("digit-depth-fixtures-*.tsv")))==len(parts)
print("Verified",len(rows),"portable fixtures in",len(parts),"parts + four symbolic derivatives")
