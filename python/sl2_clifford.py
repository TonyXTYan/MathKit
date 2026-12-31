"""Bounded exact sl2 highest-weight and Clifford algebra references."""
from math import comb
def integer(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi:raise ValueError("bounded integer")
    return x
def vector(a,n,lo,hi):
    if not isinstance(a,(list,tuple)) or len(a)!=n:raise ValueError("shape")
    return [integer(x,lo,hi) for x in a]
def sl2_representation(highest_weight):
    m=integer(highest_weight,0,12);w=[];e=[];f=[];g=[];c=[];q=[]
    for k in range(m+1):
        h=m-2*k;ef=(m-k)*(k+1);fe=k*(m-k+1)
        w.append(h);e.append(k);f.append(m-k);b=comb(m,k);g.append('1' if b==1 else f'1/{b}')
        c.append(ef-fe);q.append(h*h+2*(ef+fe))
    if c!=w or any(x!=m*(m+2) for x in q):raise ArithmeticError("sl2 certificate")
    return dict(highestWeight=m,dimension=m+1,weights=w,raising=e,lowering=f,metricDiagonal=g,commutatorDiagonal=c,casimirDiagonal=q)
def tensor_apply(v,m,n,raising):
    r=[0]*len(v);d=n+1
    for i in range(m+1):
        for j in range(n+1):
            k=i*d+j;c=v[k]
            if raising:
                if i>0:r[k-d]+=i*c
                if j>0:r[k-1]+=j*c
            else:
                if i<m:r[k+d]+=(m-i)*c
                if j<n:r[k+1]+=(n-j)*c
    return r
def sparse(v):return [[i,x] for i,x in enumerate(v) if x]
def sl2_tensor_decomposition(first,second):
    m=integer(first,0,6);n=integer(second,0,6);d=(m+1)*(n+1);summands=[]
    for k in range(min(m,n)+1):
        h=m+n-2*k;v=[0]*d
        for i in range(k+1):v[i*(n+1)+k-i]=(-1)**i*comb(k,i)
        w=v;previous=[0]*d;tower=[]
        for r in range(h+1):
            factor=r*(h-r+1)
            if not any(w) or tensor_apply(w,m,n,True)!=[x*factor for x in previous] or any(x and m+n-2*(i//(n+1)+i%(n+1))!=h-2*r for i,x in enumerate(w)):raise ArithmeticError("ladder certificate")
            tower.append(sparse(w));previous=w;w=tensor_apply(w,m,n,False)
        if any(w):raise ArithmeticError("lowest weight certificate")
        summands.append(dict(highestWeight=h,casimir=h*(h+2),tower=tower))
    if sum(len(s['tower']) for s in summands)!=d:raise ArithmeticError("dimension certificate")
    return dict(dimension=d,summands=summands)
def sign(a,b,sig):
    z=1
    for i,s in enumerate(sig):
        if a&(1<<i):
            if (b&((1<<i)-1)).bit_count()%2:z=-z
            if b&(1<<i):z*=s
    return z
def gp(a,b,sig):
    r=[0]*len(a)
    for i,x in enumerate(a):
        for j,y in enumerate(b):r[i^j]+=sign(i,j,sig)*x*y
    return r
def reverse(a):return [(-1)**(i.bit_count()*(i.bit_count()-1)//2)*x for i,x in enumerate(a)]
def cmul(a,b):return [a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]]
def cadd(a,b):return [a[0]+b[0],a[1]+b[1]]
def mm(a,b):return [cadd(cmul(a[i*2],b[j]),cmul(a[i*2+1],b[j+2])) for i in range(2) for j in range(2)]
pauli=[[[0,0],[1,0],[1,0],[0,0]],[[0,0],[0,-1],[0,1],[0,0]],[[1,0],[0,0],[0,0],[-1,0]]]
def pauli_map(a):
    out=[[0,0] for _ in range(4)]
    for i,x in enumerate(a):
        p=[[1,0],[0,0],[0,0],[1,0]]
        for j in range(3):
            if i&(1<<j):p=mm(p,pauli[j])
        out=[cadd(o,[z*x for z in q]) for o,q in zip(out,p)]
    return out
def clifford_product(signature,left,right):
    if not isinstance(signature,(list,tuple)) or not 1<=len(signature)<=4:raise ValueError("signature")
    sig=vector(signature,len(signature),-1,1)
    if 0 in sig:raise ValueError("nondegenerate signature")
    d=1<<len(sig);a=vector(left,d,-16,16);b=vector(right,d,-16,16)
    p=gp(a,b,sig);A=reverse(a);B=reverse(b);P=reverse(p)
    if P!=gp(B,A,sig):raise ArithmeticError("reversion certificate")
    pr=None
    if sig==[1,1,1]:
        X=pauli_map(a);Y=pauli_map(b);Z=pauli_map(p);Q=mm(X,Y)
        if Z!=Q:raise ArithmeticError("Pauli certificate")
        pr=dict(left=X,right=Y,product=Z,matrixProduct=Q)
    return dict(product=p,reverseA=A,reverseB=B,reverseProduct=P,normA=gp(a,A,sig),normB=gp(b,B,sig),pauliRepresentation=pr)

def clifford_rotor(raw,vector_input,after=None):
    sig=[1,1,1];v=vector(vector_input,3,-16,16)
    def embed(q):
        a,b,c,d=q;return [a,0,0,-d,0,c,-b,0]
    def extract(r):return [r[0],-r[6],r[5],-r[3]]
    def dot(a,b):return sum(x*y for x,y in zip(a,b))
    def trans(a):return [list(x) for x in zip(*a)]
    def mm(a,b):return [[dot(r,c) for c in trans(b)] for r in a]
    def ck(ok):
        if not ok:raise ArithmeticError("rotor certificate")
    basis=[[1,0,0],[0,1,0],[0,0,1]]
    def evaluate(r):
        S=dot(r,r)
        if not S:raise ValueError("zero rotor")
        rr=reverse(r)
        ck(S<=1048576 and gp(r,rr,sig)==[S,0,0,0,0,0,0,0])
        def act(w,p,q):
            x,y,z=w;u=gp(gp(p,[0,x,y,0,z,0,0,0],sig),q,sig)
            ck(all(u[i]==0 for i in (0,3,5,6,7)));return [u[i] for i in (1,2,4)]
        m=trans([act(w,r,rr) for w in basis]);mt=trans(m)
        ck(mm(mt,m)==[[S*S if i==j else 0 for j in range(3)] for i in range(3)])
        a,b,c=m
        ck(a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])==S**3)
        ck(trans([act(w,rr,r) for w in basis])==mt)
        action=act(v,r,rr);ck(action==[dot(row,v) for row in m])
        return dict(raw=extract(r),denominator=S,matrixNumerator=m,actionNumerator=action,inverseRaw=extract(rr),inverseMatrixNumerator=mt)
    r=embed(vector(raw,4,-16,16));first=evaluate(r);composition=None
    if after is not None:
        t=embed(vector(after,4,-16,16));second=evaluate(t);u=gp(t,r,sig)
        ck(all(u[i]==0 for i in (1,2,4,7)));combined=evaluate(u)
        ck(combined["denominator"]==first["denominator"]*second["denominator"] and combined["matrixNumerator"]==mm(second["matrixNumerator"],first["matrixNumerator"]))
        composition=dict(after=second,combined=combined)
    return dict(first=first,composition=composition)
