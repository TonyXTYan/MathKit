"""Bounded 2×N Gaussian-integer complex Schmidt reference."""
from math import sqrt,log,gcd
def read(a):
    if not isinstance(a,(tuple,list)) or len(a)!=2 or not isinstance(a[0],(tuple,list)) or not 1<=len(a[0])<=8:raise ValueError('2 x N state')
    n=len(a[0]);out=[]
    for r in a:
        if not isinstance(r,(tuple,list)) or len(r)!=n:raise ValueError('rectangular state')
        row=[]
        for z in r:
            if not isinstance(z,(tuple,list)) or len(z)!=2 or any(type(x) is not int or abs(x)>16 for x in z):raise ValueError('Gaussian integer pair')
            row.append(complex(*z))
        out.append(row)
    return out
def abs2(z):return z.real*z.real+z.imag*z.imag
def norm2(v):return sum(map(abs2,v))
def unit(v):
    d=sqrt(norm2(v))
    if not d>0:raise ArithmeticError('zero eigenvector')
    return [z/d for z in v]
def gauge(v,k):
    z=v[k];d=sqrt(abs2(z))
    return [complex(d,0) if i==k else w*z.conjugate()/d for i,w in enumerate(v)]
def gram(rows):return [[sum(x*y.conjugate() for x,y in zip(r,s)) for s in rows] for r in rows]
def pair(z):return [z.real,z.imag]
def matrix(x):return [[pair(z) for z in r] for r in x]
def imatrix(x):return [[[int(z.real),int(z.imag)] for z in r] for r in x]
def complex_schmidt(input):
    A=read(input);n=len(A[0]);G=gram(A);B=gram(list(zip(*A)));a=int(G[0][0].real);d=int(G[1][1].real);z=G[0][1];t=a+d
    if not t:raise ValueError('zero state')
    det=a*d-int(abs2(z));disc=(a-d)**2+4*int(abs2(z));minor=sum(int(abs2(A[0][j]*A[1][k]-A[0][k]*A[1][j])) for j in range(n) for k in range(j+1,n))
    if det<0 or minor!=det or sum(B[i][i].real for i in range(n))!=t or sum(int(abs2(x)) for r in B for x in r)!=t*t-2*det:raise ArithmeticError('exact Gram certificate')
    rank=1 if det==0 else 2;repeat=disc==0;delta=sqrt(disc);big=(t+delta)/2;small=det/big
    probability=[big/t,small/t];coefficients=list(map(sqrt,probability))
    if repeat:u0=[1+0j,0j]
    elif a>=d:u0=unit([complex(delta+a-d,0),2*z.conjugate()])
    else:u0=unit([2*z,complex(delta-a+d,0)])
    u0=gauge(u0,0 if a>=d else 1);u1=gauge([-u0[1].conjugate(),u0[0].conjugate()],1 if repeat else 0 if a<=d else 1);left=[u0,u1]
    right=[[(u[0].conjugate()*A[0][j]+u[1].conjugate()*A[1][j])/sqrt((big,small)[k]) for j in range(n)] if k<rank else None for k,u in enumerate(left)]
    normal=[[x/sqrt(t) for x in r] for r in A]
    def term(k):return [[x*y*coefficients[k] for y in right[k]] if right[k] is not None else [0j]*n for x in left[k]]
    rankone=term(0);second=term(1);reconstructed=[[x+y for x,y in zip(r,s)] for r,s in zip(rankone,second)]
    def err(X,Y):return sum(abs2(x-y) for r,s in zip(X,Y) for x,y in zip(r,s))
    full=err(normal,reconstructed);rerr=err(normal,rankone)
    lo=abs2(sum(x.conjugate()*y for x,y in zip(*left)))
    ro=abs2(sum(x.conjugate()*y for x,y in zip(*right))) if rank==2 else 0
    ne=max(abs(norm2(v)-1) for v in left+right if v is not None)
    if full>1e-24 or abs(rerr-probability[1])>1e-12 or lo>1e-24 or ro>1e-24 or ne>1e-12:raise ArithmeticError('numerical Schmidt certificate unresolved')
    u=t*t-2*det;g=gcd(u,t*t);purity=str(u//g) if t*t//g==1 else f'{u//g}/{t*t//g}'
    return dict(gramA=imatrix(G),gramB=imatrix(B),normSquared=t,determinantNumerator=det,minorSquareSum=minor,discriminant=disc,rank=rank,repeatedSpectrum=repeat,purity=purity,probabilities=probability,coefficients=coefficients,left=matrix(left),right=[None if v is None else list(map(pair,v)) for v in right],rankOne=matrix(rankone),reconstructed=matrix(reconstructed),rankOneResidualSquared=rerr,tailNormSquared=probability[1],fullResidualSquared=full,leftOrthogonalitySquared=lo,rightOrthogonalitySquared=ro,normError=ne,entropyNats=-sum(x*log(x) for x in probability if x),certificateValid=True)
