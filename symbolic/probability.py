"""Exact finite reference calculations for the shared probability fixtures."""
from pathlib import Path
from math import gcd
import sympy as s

MOD = 2**32


def pmf(weights):
    w = list(map(s.Rational, weights))
    return [x/sum(w) for x in w]


def cdf(p):
    return [sum(p[:i+1]) for i in range(len(p))]


def moment(xs,p):
    mean=sum(x*q for x,q in zip(xs,p))
    return mean,sum(q*(x-mean)**2 for x,q in zip(xs,p))


def quantile(xs,p,u):
    if u==0:return next(x for x,q in zip(xs,p) if q>0)
    if u==1:return next(x for x,q in reversed(list(zip(xs,p))) if q>0)
    return next(x for x,q in zip(xs,cdf(p)) if q>=u)


def draw(xs,p,seed):
    seed=(1664525*seed+1013904223)%MOD
    u=s.Rational(seed,MOD)
    return next(x for x,v in zip(xs,cdf(p)) if v>u),seed


def sample(xs,p,seed,n):
    values=[]
    for _ in range(n):
        v,seed=draw(xs,p,seed);values.append(v)
    return values,seed


def chain_path(P,start,seed,n):
    states=[start]
    for _ in range(n):
        start,seed=draw(range(P.rows),list(P.row(start)),seed);states.append(start)
    return states,seed


def graph_reference(P,target=None):
    n=P.rows
    A=s.Matrix(n,n,lambda i,j: int(bool(P[i,j]>0 and (target is None or i!=target))))
    # Exact reachability from a finite sum of adjacency powers.
    reach=(s.eye(n)+A)**max(0,n-1)
    return A,reach


def classify(P):
    n=P.rows;A,reach=graph_reference(P)
    if not all(v>0 for v in reach):return False,None
    # The checked examples are tiny; enumerate 2n² positive return lengths
    # as an independent check of the BFS gcd result, not a general proof.
    power=s.eye(n);period=0
    for k in range(1,2*n*n+1):
        power=power*A
        if power[0,0]>0:period=gcd(period,k)
    return True,period


def stationary(P):
    n=P.rows;A=P.T-s.eye(n)
    for j in range(n):A[n-1,j]=1
    b=s.zeros(n,1);b[n-1]=1
    return list(A.inv()*b)


def hit(P,target):
    n=P.rows;_,reach=graph_reference(P,target)
    dead=[j for j in range(n) if reach[j,target]==0]
    good=[i for i in range(n) if i!=target and all(reach[i,j]==0 for j in dead)]
    out=[None]*n;out[target]=s.S.Zero
    if good:
        h=(s.eye(len(good))-P.extract(good,good)).inv()*s.ones(len(good),1)
        for i,v in zip(good,h):out[i]=v
    return out


def stats(xs):
    m=sum(xs)/len(xs)
    if len(xs)==1:return len(xs),m,None,None
    v=sum((x-m)**2 for x in xs)/(len(xs)-1)
    return len(xs),m,v,s.sqrt(v/len(xs))


def fixtures():
    parse=lambda t:[s.Rational(v) for v in t.split(",")]
    nullable=lambda t:[None if v=="null" else s.Rational(v) for v in t.split(",")]
    mat=lambda t:s.Matrix([parse(row) for row in t.split(";")])
    near=lambda a,b: (a is None and b is None) or (a is not None and b is not None and abs(a-b)<=s.Rational(1,10**15)*max(1,abs(a)))
    path=Path(__file__).resolve().parents[1]/"tests"/"probability-fixtures.tsv"
    for line in path.read_text().splitlines():
        if not line or line.startswith("#"):continue
        kind,*r=line.split("\t")
        if kind=="pmf":
            xs,w,p,edges,m,v,t,C,u,Q=r;xs,w=map(parse,[xs,w]);pp=pmf(w);mm,vv=moment(xs,pp)
            got=pp+cdf(pp)+[mm,vv,sum(q for x,q in zip(xs,pp) if x<=s.Rational(t)),quantile(xs,pp,s.Rational(u))]
            want=parse(p)+parse(edges)+list(map(s.Rational,[m,v,C,Q]))
        elif kind=="sample":
            xs,w,seed,n,values,final=r;got,end=sample(parse(xs),pmf(parse(w)),int(seed),int(n));got=got+[end];want=parse(values)+[int(final)]
        elif kind=="bin":
            n,p,w=r;n=int(n);p=s.Rational(p)
            got=[s.binomial(n,k)*p**k*(1-p)**(n-k) for k in range(n+1)];want=parse(w)
        elif kind=="chain":
            matrix,p,n,result,period,pi,target,times=r;P=mat(matrix);got=list(s.Matrix([parse(p)])*P**int(n))
            ir,k=classify(P);assert (str(k) if ir else "null")==period,line
            want=parse(result)
            if ir:got+=stationary(P);want+=parse(pi)
            else:assert pi=="null"
            got+=hit(P,int(target));want+=nullable(times)
        elif kind=="path":
            matrix,start,seed,n,states,final=r;got,end=chain_path(mat(matrix),int(start),int(seed),int(n));got=got+[end];want=parse(states)+[int(final)]
        elif kind=="stats":
            xs,n,m,v,e=r;got=stats(parse(xs));want=[int(n),s.Rational(m),*nullable(v+","+e)]
        else:raise AssertionError(kind)
        assert len(got)==len(want)
        assert all(near(x,y) for x,y in zip(got,want)),(line,got,want)
        yield kind


def write_fixtures():
    rat=s.Rational
    f=lambda x:"null" if x is None else str(s.N(x,18)) if not isinstance(x,(int, s.Integer)) else str(x)
    arr=lambda xs:','.join(f(x) for x in xs)
    raw=lambda xs:','.join(map(str,xs))
    out=["# Exact finite probability reference fixtures; all state indices are zero-based.",
         "# pmf support weights pmf cdf mean variance query cdfAt u quantile",
         "# sample support weights seed draws values finalSeed",
         "# bin n p PMF",
         "# chain matrix initial steps distribution period stationary target hittingTimes",
         "# path matrix start seed steps states finalSeed",
         "# stats values count mean sampleVariance standardError"]
    for xs,w,t,u in [([0,1,2],[1,2,1],1,"0.25"),([-2,0,3],[0,2,0],-1,0),([-2,0,3],[0,2,0],3,1),([-3,-1,5],[1,0,3],-1,"0.250000001"),([7],[2],6,"0.5"),([0,1,2],[1,0,1],1,"0.5"),([10**16,10**16+2],[1,1],10**16,"0.5"),([10**16,10**16+2],[1,3],10**16,"0.25")]:
        p=pmf(w);m,v=moment(xs,p);C=sum(q for x,q in zip(xs,p) if x<=rat(t));Q=quantile(xs,p,rat(u))
        out.append('\t'.join(["pmf",raw(xs),raw(w),arr(p),arr(cdf(p)),f(m),f(v),str(t),f(C),str(u),f(Q)]))
    for xs,w,seed,n in [([0,1,2],[1,0,3],1,12),([-1,0,1],[0,2,1],0,8),([5],[1],4294967295,4),([0,1],[1,1],42,16)]:
        v,end=sample(xs,pmf(w),seed,n)
        out.append('\t'.join(["sample",raw(xs),raw(w),str(seed),str(n),raw(v),str(end)]))
    for n,p in [(4,"0.5"),(6,"0.25"),(0,"0.3"),(8,0),(8,1),(10,"0.9")]:
        q=rat(p);w=[s.binomial(n,k)*q**k*(1-q)**(n-k) for k in range(n+1)]
        out.append('\t'.join(["bin",str(n),str(p),arr(w)]))
    chains=[
        ([["0.8","0.2"],["0.3","0.7"]],[1,0],2,1),
        ([[0,1],[1,0]],[1,0],3,0),
        ([["0.5","0.25","0.25"],[0,1,0],[0,0,1]],[1,0,0],3,1),
        ([["0.5","0.5",0],[0,1,0],[0,0,1]],[1,0,0],4,1),
        ([[0,1,0],[0,0,1],[1,0,0]],[1,0,0],7,2),
        ([[1]],[1],0,0),
        ([[0,1,0],["0.5",0,"0.5"],[0,1,0]],[0,1,0],3,2)
    ]
    for m,p,n,target in chains:
        P=s.Matrix([[rat(v) for v in row] for row in m]);outp=list(s.Matrix([p])*P**n)
        ir,k=classify(P);pi=arr(stationary(P)) if ir else "null"
        out.append('\t'.join(["chain",';'.join(raw(row) for row in m),raw(p),str(n),arr(outp),f(k),pi,str(target),arr(hit(P,target))]))
    for m,start,seed,n in [(chains[0][0],0,1,12),(chains[1][0],0,42,8),(chains[2][0],0,4,8),(chains[4][0],1,0,0)]:
        P=s.Matrix([[rat(v) for v in row] for row in m]);states,end=chain_path(P,start,seed,n)
        out.append('\t'.join(["path",';'.join(raw(row) for row in m),str(start),str(seed),str(n),raw(states),str(end)]))
    for xs in [[1,2,3,4],[7],[1000000000001,1000000000002,1000000000003],[10**16,10**16+2],[10**16+2,10**16]]:
        vals=list(map(rat,xs))
        out.append('\t'.join(["stats",raw(xs),*map(f,stats(vals))]))
    path=Path(__file__).resolve().parents[1]/"tests"/"probability-fixtures.tsv"
    path.write_text('\n'.join(out)+'\n')


def check_adverse_scales():
    # Exact independent rationals, not rounded numerical PMF.
    a=s.Integer(10)**16
    assert moment([a,a+2],pmf([1,1]))==(a+1,1)
    assert moment([a,a+2],pmf([1,3]))==(a+s.Rational(3,2),s.Rational(3,4))
    for xs in ([a,a+2],[a+2,a]):
        assert stats(xs)==(2,a+1,2,1)
    unit=s.Rational(1,2**1074)
    x=s.Rational(*float(1e162).as_integer_ratio())
    for tiny in (unit,3*unit):
        p=pmf([2,tiny])
        assert 0<p[1]<s.Rational(1,2**1022)
        _,v=moment([0,x],p)
        assert v==p[0]*p[1]*x**2
        assert abs(float(v)-float(tiny*x**2/2))<1e-12
    assert abs(float(moment([0,x],pmf([2,3*unit]))[1])-7.410984687618695)<1e-12

if __name__=="__main__":
    import sys
    if "--write-fixtures" in sys.argv:
        write_fixtures()
    checked=list(fixtures())
    check_adverse_scales()
    print(f"{len(checked)} exact probability fixtures checked with SymPy")
