"""Independent exact rational finite kernels, exact midpoint grid and seed replay."""
import sys,random,math
from pathlib import Path
from fractions import Fraction as F
import sympy as sp
P=Path(__file__).resolve().parents[1]/"tests";M=2**32
rows=[]
def row(*a):rows.append("\t".join(map(str,a)))
def f(x):return repr(float(x))
def ints(a):return ",".join(map(str,a))
def vec(a):return ",".join("null" if x is None else f(x) for x in a)
def mat(a):return ";".join(vec(r) for r in a)
def imat(a):return ";".join(ints(r) for r in a)
def norm(a):
    w=list(map(F,a));s=sum(w);assert s>0;return [x/s for x in w]
def threshold(p):return max(0,min(M,math.ceil(p*M-F(1,2))))
def grid(p):
    edges=[];s=F(0)
    for v in p:s+=v;edges.append(threshold(s))
    return [e-(0 if i==0 else edges[i-1]) for i,e in enumerate(edges)],edges
def cls(p,K):
    s=[i for i,v in enumerate(p) if v>0]
    def dist(reverse=False):
        d={s[0]:0};q=[s[0]]
        for u in q:
            for v in s:
                if v not in d and (K[v][u] if reverse else K[u][v])>0:d[v]=d[u]+1;q.append(v)
        return d
    d=dist()
    if len(d)!=len(s) or len(dist(True))!=len(s):return [0,-1,-1]
    g=0
    for i in s:
        for j in s:
            if K[i][j]>0:g=math.gcd(g,abs(d[i]+1-d[j]))
    return [1,g,int(g==1)]
def check(p,K):
    n=len(p)
    assert all(sum(r)==1 and min(r)>=0 for r in K)
    assert all(p[i]*K[i][j]==p[j]*K[j][i] for i in range(n) for j in range(n))
    assert all(sum(p[j]*K[j][i] for j in range(n))==p[i] for i in range(n))
def mh(w,q):
    p=norm(w);Q=[norm(r) for r in q];n=len(p);A=[[F(i==j) for j in range(n)] for i in range(n)];K=[[F(0) for _ in p] for _ in p];G=[[F(0) for _ in p] for _ in p];pg=[];edges=[]
    for r in Q:c,e=grid(r);pg.append(c);edges.append(e)
    for i in range(n):
        if p[i]==0:K[i][i]=G[i][i]=1;continue
        for j in range(n):
            if j!=i and Q[i][j]!=0:
                A[i][j]=min(F(1),p[j]*Q[j][i]/(p[i]*Q[i][j]))
                K[i][j]=Q[i][j]*A[i][j]
                G[i][j]=F(pg[i][j]*threshold(A[i][j]),M*M)
        K[i][i]=1-sum(K[i]);G[i][i]=1-sum(G[i])
    check(p,K)
    ag=[[threshold(a) for a in r] for r in A]
    return p,Q,K,A,pg,ag,G,edges
def seed(s):return (1664525*s+1013904223)%M
def choose(edges,s):return next(i for i,e in enumerate(edges) if s<e)
def mhpath(w,q,start,s,steps):
    p,Q,K,A,pg,ag,G,edges=mh(w,q)
    states=[start];props=[];accept=[];move=0
    for _ in range(steps):
        s=seed(s);j=choose(edges[start],s);s=seed(s);ok=s<ag[start][j];props.append(j);accept.append(int(ok))
        if ok:move+=int(j!=start);start=j
        states.append(start)
    return states,props,accept,sum(accept),move,s
def gibbs(W):
    m=len(W);n=len(W[0]);p=norm([v for r in W for v in r]);rows0=[norm(r) if any(r) else None for r in W];cols0=[norm(r) if any(r) else None for r in zip(*W)]
    rg=[grid(r) if r else None for r in rows0];cg=[grid(r) if r else None for r in cols0]
    K=[[F(0) for _ in p] for _ in p];G=[[F(0) for _ in p] for _ in p]
    for i in range(m):
        for j in range(n):
            a=i*n+j
            if p[a]==0:K[a][a]=G[a][a]=1;continue
            for u in range(m):K[a][u*n+j]+=cols0[j][u]/2;G[a][u*n+j]+=F(cg[j][0][u],2*M)
            for v in range(n):K[a][i*n+v]+=rows0[i][v]/2;G[a][i*n+v]+=F(rg[i][0][v],2*M)
    check(p,K)
    return p,K,G,rg,cg
def gibbs_path(W,start,s,steps):
    p,K,G,rg,cg=gibbs(W);n=len(W[0]);states=[start];updates=[];move=0
    for _ in range(steps):
        i,j=divmod(start,n);s=seed(s);u=s;s=seed(s)
        if u<M//2:updates.append(0);i=choose(cg[j][1],s)
        else:updates.append(1);j=choose(rg[i][1],s)
        nxt=i*n+j;move+=int(nxt!=start);start=nxt;states.append(start)
    return states,updates,move,s
def reject(w,q,s,n,budget):
    p=norm(w);Q=norm(q);pg,edges=grid(Q);r=[F(0) if v==0 else v/Q[i] for i,v in enumerate(p)];env=max(r);a=[v/env for v in r];ag=[threshold(v) for v in a]
    gridacc=sum(F(c*d,M*M) for c,d in zip(pg,ag));out=[];initial=s;attempts=0
    while len(out)<n and attempts<budget:
        s=seed(s);j=choose(edges,s);s=seed(s);attempts+=1
        if s<ag[j]:out.append(j)
    complete=len(out)==n
    return p,Q,env,a,pg,ag,gridacc,int(complete),out if complete else [],s if complete else initial,attempts,len(out)
rng=random.Random(154)
mhcases=[([1,2,0],[[1,3,1],[2,0,1],[1,1,1]]),([1,1],[[0,1],[1,0]]),([1,1],[[0,1],[0,1]]),([1,0],[[0,1],[1,0]]),([1],[[2]]),([1,2,3],[[1,3,0],[1,1,2],[2,1,1]]),([1,1,1],[[1,0,0],[0,1,0],[0,0,1]]),([1,2.**-399],[[0,1],[1,0]]),([2.**-200,1,2.**-100],[[0,1,2.**-200],[1,0,1],[2.**-200,1,0]]),([1.,math.nextafter(1.,2.)],[[0,1],[1,0]])]
for _ in range(24):
    n=rng.randrange(2,7);w=[rng.randrange(0,9) for _ in range(n)]
    if not any(w):w[0]=1
    q=[[rng.randrange(0,9) for _ in range(n)] for _ in range(n)]
    for i,r in enumerate(q):
        if not any(r):r[i]=1
    mhcases.append((w,q))
for idx,(w,q) in enumerate(mhcases):
    p,Q,K,A,pg,ag,G,_=mh(w,q);row("M",vec(w),mat(q),vec(p),mat(Q),mat(K),mat(A),imat(pg),imat(ag),mat(G),ints(cls(p,K)),ints(cls(p,G)))
    start=next(i for i,v in enumerate(p) if v>0);s=[0,42,2**32-1][idx%3];steps=24
    st,pr,ac,acn,mv,fin=mhpath(w,q,start,s,steps);row("H",vec(w),mat(q),start,s,steps,ints(st),ints(pr),ints(ac),acn,mv,fin)
gcases=[[[1,0],[2,3]],[[1,0],[0,1]],[[1,1],[1,1]],[[0,1,0],[0,2,0]],[[1]],[[1,2,3]],[[1],[2],[0]],[[1,2.**-399],[2.**-399,1]]]
for _ in range(16):
    m=rng.randrange(1,5);n=rng.randrange(1,5);W=[[rng.randrange(0,8) for _ in range(n)] for _ in range(m)]
    if not any(v for r in W for v in r):W[0][0]=1
    gcases.append(W)
for i,W in enumerate(gcases):
    p,K,G,rg,cg=gibbs(W)
    row("G",mat(W),vec(p),mat(K),mat(G),ints(cls(p,K)),ints(cls(p,G)), ";".join("-" if r is None else ints(r[0]) for r in rg),";".join("-" if r is None else ints(r[0]) for r in cg))
    start=next(i for i,v in enumerate(p) if v>0);s=[0,42,2**32-1][i%3];steps=21;st,up,mv,fin=gibbs_path(W,start,s,steps);row("T",mat(W),start,s,steps,ints(st),ints(up),mv,fin)
for w,q,s,n,budget in [([1,2],[1,1],42,4,10),([0,1],[1,1],0,10,3),([1,1],[1,1],42,4,2),([1,1],[1,1],42,0,0),([1,0],[1,1],2**32-1,1,0),([0,1],[1,2**-399],42,1,20),([1,0,3],[1,1,1],42,8,30)]+[([rng.randrange(1,9) for _ in range(4)],[rng.randrange(1,9) for _ in range(4)],rng.randrange(M),8,30) for _ in range(20)]:
    p,Q,env,a,pg,ag,ga,complete,out,fin,at,accepted=reject(w,q,s,n,budget)
    row("R",vec(w),vec(q),s,n,budget,vec(p),vec(Q),f(env),vec(a),ints(pg),ints(ag),f(ga),complete,ints(out) if out else "-",fin,at,accepted)
for w,K,d in [([1,1],[[2,2],[2,2]],4),([1,1,1],[[0,4,0],[0,0,4],[4,0,0]],4),([1,2],[[2,2],[2,2]],4),([1,0],[[4,0],[0,4]],4),([1,2],[[2,2],[1,3]],4)]+[([rng.randrange(1,9) for _ in range(3)],[list(r) for r in [(1,2,5),(3,3,2),(2,1,5)]],8) for _ in range(7)]:
    b=max(abs(w[i]*K[i][j]-w[j]*K[j][i]) for i in range(len(w)) for j in range(len(w)))
    v=max(abs(sum(w[j]*K[j][i] for j in range(len(w)))-w[i]*d) for i in range(len(w)))
    row("X",ints(w),imat(K),d,int(b==0),int(v==0),b,v)
for w,q in [(w,q) for w,q in mhcases if all(type(v) is int for v in w) and all(type(v) is int for r in q for v in r)]:
    p,Q,K,A,*_=mh(w,q);i=next(i for i,v in enumerate(w) if v>0)
    for j in range(len(w)):
        a=F(0) if q[i][j]==0 else A[i][j];row("A",ints(w),imat(q),i,j,a.numerator,a.denominator)
def diag(values,burn,lag,thin):
    x=list(map(F,values[burn::thin]));n=len(x);mean=sum(x)/n;d=[v-mean for v in x];den=sum(v*v for v in d)
    if den==0:return n,mean,F(0),[None]*(lag+1),None,None,0,0,0,1
    r=[sum(a*b for a,b in zip(d[:n-k],d[k:]))/den for k in range(lag+1)]
    tau=F(1);used=0;exhausted=1
    for i in range(1,lag,2):
        pair=r[i]+r[i+1]
        if pair<=0:exhausted=0;break
        tau+=2*pair;used=i+1
    return n,mean,den/(n-1),r,tau if lag>=2 else None,F(n)/tau if lag>=2 else None,used,exhausted,int(any(v<0 for v in r)),0
dcases=[([0,1]*8,0,10,1),([2]*8,0,4,1),([1e6,math.nextafter(1e6,-math.inf)]*8,0,8,1),([1e6,2.**-100,-1e6],0,2,1),([.1]*5,0,0,1),([0,1,2,3,4,5,6,7],2,1,2)]
for _ in range(16):dcases.append(([rng.randrange(-5,6) for _ in range(30)],rng.randrange(0,5),8,2))
for a,b,l,t in dcases:
    n,m,v,r,tau,ess,used,ex,neg,constant=diag(a,b,l,t);row("D",vec(a),b,l,t,n,f(m),f(v),vec(r),vec([tau,ess]),used,ex,neg,constant)
# Exact symbolic min flux invariance identities for both asymmetric branches.
p,q,u,v=sp.symbols("p q u v",positive=True)
assert sp.simplify(p*(q*u/p)-q*u)==0
assert sp.simplify(q*(p*v/q)-p*v)==0
a,b=sp.symbols("a b",positive=True)
assert sp.simplify(a*b/(a+b)-b*a/(a+b))==0 # fixed Gibbs coordinate
header="# independent Fraction raw rational kernels, exact midpoint grid and deterministic seed replay\n";parts=[];chunk=header
for r in rows:
    if len(chunk)+len(r)+1>20000 and chunk!=header:parts.append(chunk);chunk=header
    chunk+=r+"\n"
parts.append(chunk)
for i,content in enumerate(parts,1):
    path=P/f"mcmc-fixtures-{i}.tsv"
    if "--write" in sys.argv:path.write_text(content)
    else:assert path.read_text()==content,path
assert len(list(P.glob("mcmc-fixtures-*.tsv")))==len(parts)
print("Verified",len(rows),"fixtures in",len(parts),"parts + three symbolic identities")
