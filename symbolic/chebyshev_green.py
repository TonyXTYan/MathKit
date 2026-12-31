"""Independent high-precision Chebyshev and continuum Green oracles."""
from pathlib import Path
import math,random,sys,functools
import mpmath as mp
import sympy as sp
mp.mp.dps=100
ROOT=Path(__file__).resolve().parents[1]
def F(x):return mp.mpf(float(x))
def vec(v):return ",".join(mp.nstr(x,36) if isinstance(x,mp.mpf) else repr(float(x)) for x in v)
def mat(A):return ";".join(vec(r) for r in A)
def row(*x):return "\t".join(map(str,x))
@functools.lru_cache(None)
def grid(N):
    x=[-mp.cos(mp.pi*i/N) for i in range(N+1)];x[0]=-mp.mpf(1);x[-1]=mp.mpf(1)
    if N%2==0:x[N//2]=mp.mpf(0)
    w=[mp.mpf((-1)**i)/(2 if i in (0,N) else 1) for i in range(N+1)]
    D=mp.matrix(N+1)
    for i in range(N+1):
        for j in range(N+1):
            if i!=j:D[i,j]=w[j]/(w[i]*(x[i]-x[j]))
        D[i,i]=-mp.fsum(D[i,j] for j in range(N+1) if i!=j)
    D2=D*D # independent of implementation's second-entry recurrence
    return x,D,D2
def rows_of(A):return [[A[i,j] for j in range(A.cols)] for i in range(A.rows)]
def solve(N,f,left,right,k):
    x,D,D2=grid(N);K=F(k);A=-D2[1:N,1:N]+K*K*mp.eye(N-1)
    b=mp.matrix([F(f[i])+D2[i,0]*F(left)+D2[i,N]*F(right) for i in range(1,N)])
    y=mp.lu_solve(A,b);return [F(left),*list(y),F(right)]
def G(x,s,k):
    x=F(x);s=F(s);k=F(k);a=min(x,s)+1;b=1-max(x,s)
    if k==0:return a*b/2
    return mp.sinh(k*a)*mp.sinh(k*b)/(k*mp.sinh(2*k))
def lift(x,l,r,k):
    with mp.workdps(430):
        x=F(x);l=F(l);r=F(r);k=F(k)
        if k==0:return +(l+r+(r-l)*x)/2
        return +(l*mp.sinh(k*(1-x))+r*mp.sinh(k*(1+x)))/mp.sinh(2*k)
def jump(s,k):
    s=F(s);k=F(k);a=s+1;b=1-s
    if k==0:return b/2,-a/2,-mp.mpf(1)
    d=mp.sinh(2*k);l=mp.cosh(k*a)*mp.sinh(k*b)/d;r=-mp.sinh(k*a)*mp.cosh(k*b)/d
    return l,r,r-l
rng=random.Random(15752);rows=[]
for N in [2,3,4,5,6,8]:
    x,D,D2=grid(N);rows.append(row("M",N,vec(x),mat(rows_of(D)),mat(rows_of(D2))))
for N in [2,3,4,5,8,12,16,24,32,48,64]:
    x,D,D2=grid(N)
    for order,A in [(1,D),(2,D2)]:
        for mode in [0,1,2]:
            if mode==0:v=[float(q**min(N,5)-mp.mpf("0.3")*q) for q in x]
            elif mode==1:v=[1e16+2*rng.randint(-2,2) for _ in x] # exact stored offset
            else:v=[rng.randint(-20,20)/4 for _ in x]
            expected=A*mp.matrix(list(map(F,v)));rows.append(row("D",N,order,vec(v),vec(list(expected))))
# Actual collocation solutions, with independent continuum manufactured functions.
for N in [4,6,8,12,16,24,32,48,64]:
    x,_,_=grid(N)
    for k in [0,1,5,32]:
        s=mp.mpf("0.25");u=lambda z:s*(z**4-2*z*z+2*z+3);f=lambda z:-(s*(12*z*z-4))+k*k*u(z)
        fv=[float(f(z)) for z in x];left=float(u(x[0]));right=float(u(x[-1]));dis=solve(N,fv,left,right,k)
        rows.append(row("B",N,k,repr(left),repr(right),vec(fv),vec(dis),vec([u(z) for z in x]),"poly"))
# Sin/cosh manufactured cases and deliberately coarse boundary layer.
for N in [4,8,16,24,32,48,64]:
    x,_,_=grid(N)
    for k in [0,3,8]:
        w=mp.mpf("2.3");u=lambda z:mp.sin(w*z)+mp.mpf("0.1")*z
        f=lambda z:w*w*mp.sin(w*z)+k*k*u(z);fv=[float(f(z)) for z in x];l=float(u(-1));r=float(u(1));dis=solve(N,fv,l,r,k)
        rows.append(row("B",N,k,repr(l),repr(r),vec(fv),vec(dis),vec([u(z) for z in x]),"sine"))
for N in [2,4,8,16,32,48,64]:
    x,_,_=grid(N)
    for k in [1,16,64]:
        fv=[0. for _ in x];l=r=1.;dis=solve(N,fv,l,r,k);u=lambda z:mp.cosh(k*z)/mp.cosh(k)
        rows.append(row("B",N,k,repr(l),repr(r),vec(fv),vec(dis),vec([u(z) for z in x]),"layer"))
for N in [4,8,12]:
    x,_,_=grid(N)
    for scale in [1e-100,1e98]:
        u=lambda z:mp.mpf(scale)*(z*z-1);k=0;f=[float(-2*mp.mpf(scale)) for _ in x]
        rows.append(row("B",N,k,"0.0","0.0",vec(f),vec(solve(N,f,0.,0.,k)),vec([u(z) for z in x]),"scale"))
# Independent continuous Green and derivative-jump references.
for k in [0,2.**-200,1e-12,.01,1,8,64]:
    for x,s in [(-1,0),(1,.5),(0,0),(-1+2.**-52,.75),(.5,-.25),(.9999999999999999,.9999999999999999),(-.5,.25)]:
        rows.append(row("G",repr(float(x)),repr(float(s)),repr(float(k)),mp.nstr(G(x,s,k),36)))
    for s in [-1+2.**-52,-.75,0,.25,1-2.**-52]:
        rows.append(row("J",repr(float(s)),repr(float(k)),vec(jump(s,k))))
for k in [0,2.**-200,.001,1,16,64]:
    for x,l,r in [(0,-1,1),(1e-20,-1e100,1e100),(1e-300,-1e100,1e100),(-1+2.**-52,0,1),(.3,2,-.5),(-.8,1e-100,1e-100),(1,1e100,-1e100)]:
        rows.append(row("L",repr(float(x)),repr(float(l)),repr(float(r)),repr(float(k)),mp.nstr(lift(x,l,r,k),36)))
# Continuum Green identity, independently integrate a manufactured quartic
# source with a split at the derivative jump.
for k in [0,1,8,64]:
    for x in [-.63,.21]:
        x=F(x);u=lambda z:z**4-z*z+2*z+1
        force=lambda z:-(12*z*z-2)+k*k*u(z)
        def g(s):
            a=min(x,s)+1;b=1-max(x,s)
            return a*b/2 if k==0 else mp.sinh(k*a)*mp.sinh(k*b)/(k*mp.sinh(2*k))
        h=(1-x)*u(-1)/2+(1+x)*u(1)/2 if k==0 else (u(-1)*mp.sinh(k*(1-x))+u(1)*mp.sinh(k*(x+1)))/mp.sinh(2*k)
        assert abs(mp.quad(lambda z:g(z)*force(z),[-1,x,1])+h-u(x))<mp.mpf("1e-90")
# Exact κ=0 quadratic Green jump, small rational monomial collocation identity.
z=sp.symbols('z');nodes=[-1,0,1];basis=[sp.prod((z-b)/(a-b) for b in nodes if a!=b) for a in nodes]
assert sp.expand(sum(a*a*f for a,f in zip(nodes,basis))-z*z)==0
assert [sp.diff(sum(a*a*f for a,f in zip(nodes,basis)),z,2).subs(z,x) for x in nodes]==[2,2,2]
chunks=[];part=[];size=0
for r in rows:
    if size+len(r)>19000 and part:chunks.append(part);part=[];size=0
    part.append(r);size+=len(r)+1
if part:chunks.append(part)
for i,ch in enumerate(chunks,1):
    p=ROOT/"tests"/"fixtures"/f"chebyshev-green-{i}.tsv";txt="# Independent 100-digit Chebyshev/Green reference\n"+"\n".join(ch)+"\n"
    if "--write" in sys.argv:p.write_text(txt)
    else:assert p.read_text()==txt,p
print("Verified",len(rows),"fixtures in",len(chunks),"parts; 8 independent split continuum Green integrals; 2 exact SymPy polynomial identities.")
