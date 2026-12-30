"""Independent exact prefix/finite binomial and 350-digit information references."""
import sys,random,heapq,math
from pathlib import Path
from fractions import Fraction
from functools import lru_cache
import mpmath as mp
import sympy as sp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from python.information_tail import *
mp.mp.dps=350;R=random.Random(7092);P=Path("tests/fixtures")
def emit(name,rows):
    s="\n".join("\t".join("-" if v is None else str(v) for v in r) for r in rows)+"\n";p=P/name
    if "--write" in sys.argv:p.write_text(s)
    else:assert p.read_text()==s
def seq(a):return ",".join(map(str,a))
def close(a,b,tol=5e-11):
    if b is None:assert a is None
    else:assert abs(a-b)<=max(5e-324,abs(b)*tol),(a,b)
def oracle_info(p,q):
    P=sum(p);Q=sum(q);pp=[mp.mpf(a)/P for a in p];qq=[mp.mpf(a)/Q for a in q]
    h=-mp.fsum(a*mp.log(a) for a in pp if a)
    mismatch=any(a and not b for a,b in zip(p,q))
    if mismatch:return float(h),None,None,True
    c=-mp.fsum(a*mp.log(b) for a,b in zip(pp,qq) if a)
    # Exact integer equality detection for proportional weights.
    d=mp.mpf(0) if all(a*Q==b*P for a,b in zip(p,q)) else mp.fsum(a*mp.log(a/b) for a,b in zip(pp,qq) if a)
    return float(h),float(c),float(d),False
cases=[([1],[9]),([1,0],[0,1]),([1,2,3],[2,4,6]),([1000000,999999],[999999,999998]),([1,1000000],[1000000,1]),([1,0,0],[1000000,1,0]),([1000000]*128,[1000000]*127+[999999]),([0,1],[1,1])]
for _ in range(68):
    n=R.randint(1,30);p=[R.randrange(1000001) for _ in range(n)];q=[R.randrange(1000001) for _ in range(n)]
    if _%7==0:q=p[:]
    if _%11==0:q[-1]=0
    if not any(q):q[0]=1
    cases.append((p,q))
A=[]
for p,q in cases:
    want=oracle_info(p,q);g=finite_information_metrics(p,q)
    for a,b in zip(list(g.values())[:3],want[:3]):close(a,b,5e-12)
    assert g["supportMismatch"]==want[3]
    A.append([seq(p),seq(q),*want[:3],int(want[3])])
emit("finite-information.tsv",A)

@lru_cache(None)
def optimum(w):
    if len(w)==1:return 0
    return min(w[i]+w[j]+optimum(tuple(sorted([w[k] for k in range(len(w)) if k not in (i,j)]+[w[i]+w[j]]))) for i in range(len(w)) for j in range(i+1,len(w)))
def oracle_code(w):
    heap=[(x,i,{i:""}) for i,x in enumerate(w) if x];heapq.heapify(heap)
    while len(heap)>1:
        a,i,u=heapq.heappop(heap);b,j,v=heapq.heappop(heap)
        heapq.heappush(heap,(a+b,min(i,j),{**{k:"0"+v for k,v in u.items()},**{k:"1"+v for k,v in v.items()}}))
    total,_,c=heap[0];codes=[(c[i] or "0") if i in c else None for i in range(len(w))]
    lengths=[len(x) for x in codes if x is not None];kraft=sum(Fraction(1,2**l) for l in lengths)
    assert kraft==(Fraction(1,2) if len(lengths)==1 else 1)
    assert all(not b.startswith(a) for i,a in enumerate(codes) if a is not None for j,b in enumerate(codes) if b is not None and i!=j)
    cost=sum(x*len(c) for x,c in zip(w,codes) if c is not None)
    if 1<len(lengths)<=7:assert cost==optimum(tuple(sorted(x for x in w if x)))
    return codes,cost,total,Fraction(cost,total)
codesets=[[5,7,10,15,20,45],[1,1,1,1],[0,1,0],[1],[0,3,0,3,0,3],[1000000]*128,[1,1,2,3,5,8,13,21,34,55,89,144,233,377,610,987,1597,2584,4181,6765,10946,17711,28657,46368,75025,121393,196418,317811,514229,832040]]
for _ in range(65):
    n=R.randint(1,40);w=[R.randint(0,100) for _ in range(n)]
    if not any(w):w[0]=1
    codesets.append(w)
H=[]
for w in codesets:
    c,cost,total,avg=oracle_code(w);s=[R.choice([i for i,a in enumerate(w) if a]) for _ in range(R.randint(0,50))]
    bits="".join(c[i] for i in s)
    g=huffman_codebook_exact(w);assert g==dict(codes=c,weightedBits=cost,totalWeight=total,averageBits=[avg.numerator,avg.denominator])
    assert huffman_encode_exact(w,s)==bits and huffman_decode_exact(w,bits)==s
    H.append([seq(w),seq(s) or "-",",".join("-" if v is None else v for v in c),cost,total,seq([avg.numerator,avg.denominator]),bits or "-"])
emit("huffman.tsv",H)

def mpf(x):
    a,b=float(x).as_integer_ratio();return mp.mpf(a)/b
def oracle_cgf(p,t):
    t=mpf(t);p=mp.mpf(p)/10**6
    if p==0:return 0.,0.,0.
    if p==1:return float(t),1.,0.
    K=mp.log1p(p*mp.expm1(t));a=p*mp.exp(t-K);b=(1-p)*mp.exp(-K)
    return float(K),float(a),float(a*b)
cgf=[(0,-1000.),(1000000,1000.),(1,1e-300),(999999,-1e-300),(1,-1000.),(999999,1000.),(500000,0.),(1,0.5),(999999,-0.5),(500000,1000.),(500000,-1000.)]
for _ in range(60):cgf.append((R.randint(1,999999),R.uniform(-1000,1000) if _%3==0 else R.uniform(-.5,.5)))
C=[]
for p,t in cgf:
    want=oracle_cgf(p,t)
    for a,b in zip(bernoulli_cgf_reference(p,t).values(),want):close(a,b)
    C.append([p,repr(t),*want])
emit("bernoulli-cgf.tsv",C)

# Exact integer numerator for each selected tail. Independent rational PMF recurrence.
def exact_tail(n,k,p):
    den=(10**6)**n;q=10**6-p
    if k==0 or p==10**6 and k<=n:return den,den
    if k>n or p==0:return 0,den
    # Sum fewer terms (not same direction rule as production).
    if n-k+1<=k:
        j=k;term=math.comb(n,j)*p**j*q**(n-j);a=term
        for j in range(k,n):term=term*(n-j)*p//((j+1)*q);a+=term
        return a,den
    term=q**n;b=term
    for j in range(k-1):term=term*(n-j)*p//((j+1)*q);b+=term
    return den-b,den
def prob_logs(a,d):
    b=d-a
    if not a:return 0.,None,1.,0.
    if not b:return 1.,0.,0.,None
    aa=mp.mpf(a)/d;bb=mp.mpf(b)/d
    return float(aa),float(mp.log(aa) if a<=b else mp.log1p(-bb)),float(bb),float(mp.log(bb) if b<=a else mp.log1p(-aa))
tail=[(1,0,1),(1,1,1),(1,1,999999),(1,2,999999),(3,2,500000),(4096,4096,1),(4096,1,1),(4096,4096,999999),(4096,1,999999),(4096,2048,500000),(4096,2049,500000),(4096,1024,250000),(4096,1025,250000),(3,4,0),(3,3,1000000),(3,1,0),(3,0,0),(3,4,1000000),(3999,1,250),(4000,1,250),(4001,2,250)]
for _ in range(58):
    n=R.randint(1,4096) if _%3==0 else R.randint(1,180);p=R.randint(1,999999);k=R.randint(0,n+1);tail.append((n,k,p))
T=[]
for n,k,p in tail:
    a,d=exact_tail(n,k,p);want=list(prob_logs(a,d))
    if a==0:rate=None;bound=0.;lc=None
    elif k*10**6<=n*p:rate=0.;bound=1.;lc=0.
    else:
        x=mp.mpf(k)/n;y=mp.mpf(p)/10**6
        r=(x*mp.log(x/y) if x else 0)+((1-x)*mp.log((1-x)/(1-y)) if x<1 else 0)
        rate=float(r);bound=float(mp.exp(-n*r));lc=float(-n*r)
        assert mp.mpf(a)/d<=mp.exp(-n*r)*(1+mp.mpf("1e-300"))
    want.extend([rate,bound,lc]);got=binomial_tail_rate_reference(n,k,p)
    for aa,bb in zip(got.values(),want):close(aa,bb)
    T.append([n,k,p,*want])
emit("binomial-tail.tsv",T)
# Exact rational tilted Markov inequality for small n and rational t>=1, independent finite sum.
for n in range(1,11):
    for k in range(n+1):
        p=Fraction(2,5);q=1-p;t=Fraction(7,3)
        a=sum(Fraction(math.comb(n,j))*p**j*q**(n-j) for j in range(k,n+1))
        assert t**k*a<=(q+p*t)**n
print(f"{len(A)} high-precision information, {len(H)} exact Huffman/roundtrip, {len(C)} CGF, {len(T)} exact integer tail/log/Chernoff cases; 65 exact rational tilt bounds")
