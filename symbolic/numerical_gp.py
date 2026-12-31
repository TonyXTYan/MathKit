"""Independent high-precision kernel GP/Cholesky oracle, no runtime dependency."""
import math,random,sys
from pathlib import Path
import mpmath as mp
import sympy as sp
mp.mp.dps=100
ROOT=Path(__file__).resolve().parents[1]
def fl(x):return mp.mpf(float(x))
def vec(v):return ",".join(mp.nstr(x,36) if isinstance(x,mp.mpf) else repr(float(x)) for x in v)
def mat(A):return ";".join(vec(r) for r in A)
def mp_mat(A):return mp.matrix([[fl(x) for x in r] for r in A])
def k(a,b,kind,length):
    a=list(map(fl,a));b=list(map(fl,b));l=fl(length)
    if kind=="linear":return mp.fsum(x*y for x,y in zip(a,b))
    d=mp.sqrt(mp.fsum(((x-y)/l)**2 for x,y in zip(a,b)))
    if kind=="rbf":return mp.exp(-d*d/2)
    if kind=="matern12":return mp.exp(-d)
    r=mp.sqrt(3)*d;return (1+r)*mp.exp(-r)
def K(a,b,kind,l):return mp.matrix([[k(x,y,kind,l) for y in b] for x in a])
def posterior(a,y,b,kind,l,var,noise):
    V=fl(var);N=fl(noise);A=K(a,a,kind,l)+mp.eye(len(a))*N/V;C=K(a,b,kind,l);B=K(b,b,kind,l);Y=mp.matrix(list(map(fl,y)))
    inv=A**-1;mean=C.T*inv*Y;post=B-C.T*inv*C
    log=-mp.mpf("0.5")*((Y.T*inv*Y)[0]/V+mp.log(mp.det(A))+len(a)*mp.log(2*mp.pi*V))
    return mean,post*V,log,post
def tolist(A):return [[A[i,j] for j in range(A.cols)] for i in range(A.rows)]
def row(*x):return "\t".join(map(str,x))
def normal(n,rng):return [rng.randint(-8,8)/4 for _ in range(n)]
rng=random.Random(15672)
rows=[]
kernels=[("rbf",1),("matern12",1),("matern32",1),("linear",1)]
for kind,l in kernels:
    for _ in range(15):
        d=rng.randint(1,4);m=rng.randint(1,5);n=rng.randint(1,5);lim=4 if kind=="linear" else 16
        a=[[rng.randint(-lim,lim)/4 for _ in range(d)] for _ in range(m)];b=[[rng.randint(-lim,lim)/4 for _ in range(d)] for _ in range(n)];l=1 if kind=="linear" else rng.choice([.125,.5,1,2,8]);var=rng.choice([1e-100,.25,1,16,1e100])
        expected=K(a,b,kind,l)*fl(var);rows.append(row("K",kind,repr(l),repr(var),mat(a),mat(b),mat(tolist(expected))))
for kind,d in [("rbf",40.),("matern12",800.),("matern32",465.)]:
    for variance in [1e100,1.,1e-100]:
        a=[[0.]];b=[[d]];value=K(a,b,kind,1)*fl(variance)
        rows.append(row("K",kind,"1.0",repr(variance),mat(a),mat(b),mat(tolist(value))))
# Deterministic accepted ordinary cases and near duplicate/cancellation stress.
conditions=[]
for kind,_ in kernels:
    for _ in range(24):
        d=rng.randint(1,4);n=rng.randint(1,6);t=rng.randint(1,5);lim=4 if kind=="linear" else 16
        a=[[rng.randint(-lim,lim)/4 for _ in range(d)] for _ in range(n)];b=[[rng.randint(-lim,lim)/4 for _ in range(d)] for _ in range(t)]
        l=1 if kind=="linear" else rng.choice([.125,.5,1,2,8]);var=rng.choice([1e-100,.25,1,16,1e100]);noise=var*rng.choice([.01,.1,1,8]);y=[math.sqrt(var)*v for v in normal(n,rng)]
        conditions.append((a,y,b,kind,l,var,noise))
for kind in ["rbf","matern12","matern32"]:
    for eta in [1e-4,1e-6,1e-8,1e-10]:
        for v in [1e-100,1.,1e100]:
            a=[[0.],[1e-6]];b=[[0.],[.5],[1e-6]];y=[math.sqrt(v),-math.sqrt(v)]
            conditions.append((a,y,b,kind,1.,v,v*eta))
for a,y,b,kind,l,var,noise in conditions:
    mean,cov,ll,_=posterior(a,y,b,kind,l,var,noise)
    # Separately specified conservative refusal cases, determined from high
    # precision scaled-tail representability and explicit near-duplicate regime.
    tail=kind!="linear" and any(k(x,z,kind,l)<mp.mpf(2)**-900 and k(x,z,kind,l)*fl(var)>=mp.mpf(2)**-1075 for X,Z in [(a,a),(a,b),(b,b)] for x in X for z in Z)
    near=kind in ("rbf","matern32") and a==[[0.],[1e-6]] and noise/var<1.01e-8
    rows.append(row("G" if tail or near else "C",kind,repr(l),repr(var),repr(noise),mat(a),vec(y),mat(b),vec(list(mean)),mat(tolist(cov)),vec([cov[i,i]+fl(noise) for i in range(len(b))]),mp.nstr(ll,36)))
for eta in [2.**-40,1e-10,1e-8,1e-6,1e-4,.1]:
    for amplitude in [1.,1e6]:
        a=[[0.],[0.]];y=[amplitude,-amplitude];b=[[1.]];kind="rbf";l=var=1.
        mean,cov,ll,_=posterior(a,y,b,kind,l,var,eta)
        assert abs(mean[0])<mp.mpf("1e-80")
        refuse=eta<=1e-10 or (amplitude==1e6 and eta<=1e-6)
        rows.append(row("G" if refuse else "C",kind,repr(l),repr(var),repr(eta),mat(a),vec(y),mat(b),vec(list(mean)),mat(tolist(cov)),vec([cov[0,0]+fl(eta)]),mp.nstr(ll,36)))
# Actual covariance-factor samples using independent MP Cholesky, with supplied coordinates.
for kind in ["rbf","matern12","matern32"]:
    for _ in range(12):
        n=rng.randint(1,6);a=[[i*.75] for i in range(n)];l=rng.choice([.25,1,2]);var=rng.choice([1e-100,1.,1e100]);z=normal(n,rng)
        expected=mp.sqrt(fl(var))*mp.cholesky(K(a,a,kind,l))*mp.matrix(list(map(fl,z)))
        rows.append(row("P",kind,repr(l),repr(var),mat(a),vec(z),vec(list(expected))))
        train=[[-1.],[0.],[1.]];y=[math.sqrt(var)*v for v in normal(3,rng)];noise=.2*var
        mean,cov,ll,post=posterior(train,y,a,kind,l,var,noise)
        expected=mean+mp.sqrt(fl(var))*mp.cholesky(post)*mp.matrix(list(map(fl,z)))
        rows.append(row("S",kind,repr(l),repr(var),repr(noise),mat(train),vec(y),mat(a),vec(z),vec(list(expected))))
# Structural exact feature Gram: independent rational weight-space/Schur equality.
X=sp.Matrix([[1,0],[1,1]]);U=sp.eye(2);Y=sp.Matrix([1,2]);A=X*X.T+sp.eye(2);C=X*U.T
assert U*U.T-C.T*A.inv()*C==(sp.eye(2)+X.T*X).inv()==sp.Matrix([[sp.Rational(2,5),-sp.Rational(1,5)],[-sp.Rational(1,5),sp.Rational(3,5)]])
assert C.T*A.inv()*Y==U*(sp.eye(2)+X.T*X).inv()*X.T*Y==sp.Matrix([sp.Rational(4,5),sp.Rational(3,5)])
# Chunks kept independent of runtime ports and reproducibly immutable.
chunks=[];part=[];size=0
for r in rows:
    if size+len(r)>19000 and part:chunks.append(part);part=[];size=0
    part.append(r);size+=len(r)+1
if part:chunks.append(part)
for i,ch in enumerate(chunks,1):
    p=ROOT/"tests"/"fixtures"/f"numerical-gp-{i}.tsv";txt="# Independent 100 digit numeric GP kernel/posterior/Cholesky\n"+"\n".join(ch)+"\n"
    if "--write" in sys.argv:p.write_text(txt)
    else:assert p.read_text()==txt,p
print("Verified",len(rows),"GP numerical fixtures in",len(chunks),"parts, exact symbolic feature mean/covariance identities.")
