"""Independent exact integer and high-precision channel/coding oracle."""
from fractions import Fraction as F
from pathlib import Path
import random,sys
import mpmath as mp
import sympy as sp
mp.mp.dps=90
ROOT=Path(__file__).resolve().parents[1]
def v(x):return ",".join(str(i) if isinstance(i,int) else "null" if i is None else mp.nstr(i,38) for i in x)
def m(x):return ";".join(v(r) for r in x)
def f(x):return mp.mpf(x.numerator)/x.denominator
def norm(w):
    s=sum(w);return [F(x,s) for x in w]
def entropy(p):
    return -sum(f(x)*mp.log(f(x)) for x in p if x)
def kl(p,q):
    if any(x and not y for x,y in zip(p,q)):return None
    return sum(f(x)*mp.log(f(x/y)) for x,y in zip(p,q) if x)
def info(w,W):
    p=norm(w);n=len(W[0]);D=sum(W[0]);P=sum(w)
    J=[[a*b for b in r] for a,r in zip(w,W)];O=[sum(r[j] for r in J) for j in range(n)]
    assert sum(O)==P*D and all(sum(r)==w[i]*D for i,r in enumerate(J))
    Q=list(map(norm,W));out=norm(O);ds=[kl(r,out) for r in Q]
    I=sum(f(x)*d for x,d in zip(p,ds) if x)
    h=sum(f(x)*entropy(r) for x,r in zip(p,Q))
    assert abs(I-(entropy(out)-h))<mp.mpf('1e-85')
    assert I>=-mp.mpf('1e-86')
    return J,O,entropy(p),entropy(out),h,I,ds,None if None in ds else max(ds)
def row_info(p,W):
    Q=[[mp.mpf(x)/sum(r) for x in r] for r in W]
    q=[(1-p)*x+p*y for x,y in zip(*Q)]
    ds=[sum(x*mp.log(x/y) for x,y in zip(r,q) if x) for r in Q]
    return (1-p)*ds[0]+p*ds[1],ds[1]-ds[0]
def continuous(W):
    if W[0]==W[1]:return mp.mpf(0)
    l=mp.mpf(0);r=mp.mpf(1)
    for _ in range(320):
        p=(l+r)/2;I,d=row_info(p,W)
        if d>0:l=p
        else:r=p
    return row_info((l+r)/2,W)[0]
def cap(W,N):
    lo=mp.mpf(-1);hi=mp.inf
    for k in range(N+1):
        *_,I,ds,u=info([N-k,k],W);lo=max(lo,I)
        if u is not None:hi=min(hi,u)
    C=continuous(W)
    assert lo<=C+mp.mpf("1e-84") and C<=hi+mp.mpf("1e-84"),(W,N,lo,C,hi)
    return lo,hi,C
def write_fields(*a):return "\t".join(map(str,a))
def weights(rng,n,D):
    out=[0]*n
    for _ in range(D):out[rng.randrange(n)]+=1
    return out
def encode(d):
    a,b,c,e=[(d>>i)&1 for i in range(4)]
    P1=a^b^e;P2=a^c^e;P4=b^c^e
    bits=[P1,P2,a,P4,b,c,e];bits.append(sum(bits)%2)
    return sum(x<<i for i,x in enumerate(bits))
def decode(w,code):
    ds=[(w^c).bit_count() for c in code];distance=min(ds);i=ds.index(distance)
    syndrome=sum(((w & mask).bit_count()%2)<<j for j,mask in enumerate((0x55,0x66,0x78))) # position parity p1,p2,p4 within first seven bits
    parity=w.bit_count()%2
    if distance>=2:return [2,syndrome,parity,None,None,None]
    c=code[i];return [distance,syndrome,parity,c,None if distance==0 else (c^w).bit_length(),i]
rng=random.Random(15570)
cases=[([1],[[1]]),([1,0],[[1,0],[0,1]]),([0,1],[[1,0],[0,1]]),([1,1],[[1,0,0],[0,1,0]]),([1,1],[[1000,0],[1000,0]]),([1,999],[[999,1],[998,2]]),([1,999],[[500,500],[501,499]]),([999,1],[[500,500],[501,499]]),([999,1],[[0,1000],[1,999]]),([1,999],[[999,1,0],[999,0,1]]),([1,1],[[999,1],[1000,0]])]
for _ in range(145):
    r=rng.randrange(1,9);c=rng.randrange(1,9);D=rng.randrange(1,1001);P=rng.randrange(1,1001)
    cases.append((weights(rng,r,P),[weights(rng,c,D) for _ in range(r)]))
caps=[([[1,0],[0,1]],1000),([[900,100],[100,900]],1000),([[999,1],[1,999]],1000),([[1,0],[1,0]],50),([[700,0,300],[0,700,300]],1000),([[1000,0],[999,1]],1000),([[501,499],[500,500]],1000),([[1,1],[1,1]],7),([[9,1],[0,10]],11),([[1,0,0],[0,1,0]],9)]
for _ in range(22):
    n=rng.randrange(2,7);D=rng.randrange(1,1001);caps.append(([weights(rng,n,D),weights(rng,n,D)],rng.randrange(2,101)))
# Independent analytic checks for BSC/BEC.
for W,N in caps[:5]:
    lo,hi,C=cap(W,N)
    if W==[[900,100],[100,900]]:assert abs(C-(mp.log(2)-entropy([F(9,10),F(1,10)])))<mp.mpf('1e-84')
    if W==[[700,0,300],[0,700,300]]:assert abs(C-mp.mpf('0.7')*mp.log(2))<mp.mpf('1e-84')
rows=[]
for p,W in cases:
    J,O,hx,hy,hc,I,ds,u=info(p,W)
    rows.append(write_fields("I",v(p),m(W),m(J),v(O),sum(p)*sum(W[0]),v([hx,hy,hc,I]),v(ds),v([u])))
for W,N in caps:
    lo,hi,C=cap(W,N);rows.append(write_fields("C",m(W),N,v([lo,hi,C])))
code=[encode(d) for d in range(16)]
assert len(set(code))==16 and min((x^y).bit_count() for x in code for y in code if x!=y)==4
for i,x in enumerate(code):rows.append(write_fields("E",i,x))
for w in range(256):rows.append(write_fields("D",w,v(decode(w,code))))
# GF(2) generator and parity-check matrices are independently verified.
G=sp.Matrix([[(encode(1<<i)>>j)&1 for j in range(8)] for i in range(4)])
H=sp.Matrix([[int(bool(mask&(1<<j))) for j in range(8)] for mask in (0x55,0x66,0x78,0xff)])
assert (G*H.T).applyfunc(lambda x:x%2)==sp.zeros(4)
assert G[:,[2,4,5,6]]==sp.eye(4)
assert all(decode(c^(1<<i),code)[-1]==d and decode(c^(1<<i)^(1<<j),code)[0]==2 for d,c in enumerate(code) for i in range(8) for j in range(i+1,8))
# Chunk immutable text fixtures small enough for connector and code review.
parts=[rows[i:i+120] for i in range(0,len(rows),120)]
for i,part in enumerate(parts,1):
    path=ROOT/"tests"/"fixtures"/f"finite-channel-{i}.tsv"
    text="# independent integer/high precision channel and SECDED fixtures\n"+"\n".join(part)+"\n"
    if "--write" in sys.argv:path.write_text(text)
    else:assert path.read_text()==text,path
print(f"Verified {len(rows)} fixtures ({len(cases)} channel, {len(caps)} capacity, 16 encode, 256 decode); GF(2) parity-check and systematic generator, exact minimum distance4")
