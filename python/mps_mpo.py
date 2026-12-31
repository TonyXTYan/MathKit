"""Exact bounded open MPS/MPO, using Gaussian integer pairs and #165 Schmidt."""
from math import gcd
from .complex_schmidt import complex_schmidt
def integer(v,lo,hi):
    if type(v) is not int or not lo<=v<=hi:raise ValueError("bounded integer required")
    return v
def seq(x):
    if not isinstance(x,(tuple,list)):raise ValueError("sequence required")
    return x
def add(a,b):return [a[0]+b[0],a[1]+b[1]]
def mul(a,b):return [a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]]
def conj(a):return [a[0],-a[1]]
def norm2(a):return a[0]**2+a[1]**2
def total(xs):
    v=[0,0]
    for x in xs:v=add(v,x)
    return v
def read(chain,p):
    if not 2<=len(seq(chain))<=4:raise ValueError("chain length")
    out=[];prev=1
    for i,s in enumerate(chain):
        if len(seq(s))!=3:raise ValueError("site tuple")
        l=integer(s[0],1,2);r=integer(s[1],1,2)
        if l!=prev or (i==len(chain)-1 and r!=1):raise ValueError("open bond mismatch")
        prev=r
        if len(seq(s[2]))!=l*p*r:raise ValueError("site entries shape")
        z=[]
        for v in s[2]:
            if len(seq(v))!=2:raise ValueError("Gaussian pair")
            z.append([integer(x,-2,2) for x in v])
        out.append([l,r,z])
    return out
def at(s,p,l,k,r):return s[2][(l*p+k)*s[1]+r]
def contract(chain,p,physical):
    v=[[1,0]]
    for s,k in zip(chain,physical):v=[total(mul(x,at(s,p,l,k,r)) for l,x in enumerate(v)) for r in range(s[1])]
    return v[0]
def count(chain):return sum(l*r for l,r,_ in chain)
def rational(n,d):
    g=gcd(n,d);return [n//g,d//g]
def mps_mpo_exact(mps,mpo):
    M=read(mps,2);O=read(mpo,4);n=len(M)
    if len(O)!=n:raise ValueError("chain lengths differ")
    d=2**n;basis=[[(a>>(n-i-1))&1 for i in range(n)] for a in range(d)]
    psi=[contract(M,2,p) for p in basis]
    dense=[[contract(O,4,[2*u+v for u,v in zip(p,q)]) for q in basis] for p in basis]
    applied=[]
    for m,o in zip(M,O):
        l=o[0]*m[0];r=o[1]*m[1]
        z=[total(mul(at(o,4,a//m[0],2*t+u,b//m[1]),at(m,2,a%m[0],u,b%m[1])) for u in range(2)) for a in range(l) for t in range(2) for b in range(r)]
        applied.append([l,r,z])
    result=[contract(applied,2,p) for p in basis]
    dense_result=[total(mul(z,x) for z,x in zip(row,psi)) for row in dense]
    if result!=dense_result:raise ArithmeticError("exact product mismatch")
    ns=sum(map(norm2,psi));e=total(mul(conj(z),v) for z,v in zip(psi,result))
    herm=all(z==conj(dense[j][i]) for i,row in enumerate(dense) for j,z in enumerate(row))
    if herm and e[1]!=0:raise ArithmeticError("Hermitian expectation mismatch")
    schmidt=None;status="zero-state"
    if ns:
        if any(abs(x)>16 for z in psi for x in z):status="parent-component-cap"
        else:
            v=complex_schmidt([psi[:d//2],psi[d//2:]]);schmidt={k:v[k] for k in ("rank","normSquared","determinantNumerator","probabilities")};status="available"
    return dict(sites=n,dimension=d,amplitudes=psi,denseOperator=dense,appliedSites=applied,appliedAmplitudes=result,denseApplied=dense_result,normSquared=ns,expectation=e,normalizedExpectation=None if not ns else [rational(x,ns) for x in e],hermitian=herm,schmidtStatus=status,schmidt=schmidt,complexProductCounts=dict(mps=d*count(M),mpo=d*d*count(O),localProduct=4*count(applied),applied=d*count(applied),denseApply=d*d,expectation=d))
