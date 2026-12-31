"""Independent exact shifted Rodrigues polynomial integration and finite operator oracle.
Default verifies frozen fixture; --write regenerates.
"""
from pathlib import Path
from random import Random
from fractions import Fraction as F
import sys
import sympy as S
x=S.Symbol('x')
D=Path(__file__).resolve().parents[1]/'tests'
L=[S.Poly(S.diff((x*x-x)**i,x,i)/S.factorial(i),x) for i in range(8)]
P=[[F(p.nth(j)) for j in range(8)] for p in L]
def poly(c):
 return [sum((a*P[i][j] for i,a in enumerate(c)),F(0)) for j in range(8)]
def intprod(a,b):
 return sum((v*w/F(i+j+1) for i,v in enumerate(a) for j,w in enumerate(b) if v and w),F(0))
G=[[intprod(a,b) for b in P] for a in P]
def coords(p,n):
 out=[F(0)]*n
 for i in reversed(range(n)):
  out[i]=p[i]/P[i][i]
  p=[v-out[i]*z for v,z in zip(p,P[i])]
 assert not any(p);return out
def action(C,f):
 n=len(C);fp=poly(f)
 return coords(poly([sum((C[i][j]*intprod(P[j],fp) for j in range(n)),F(0)) for i in range(n)]),n)
def hs(C):
 n=len(C)
 # integrate y first via full polynomial rows in x, then integrate x products
 m=[[sum((C[i][j]*P[j][v] for j in range(n)),F(0)) for v in range(8)] for i in range(n)]
 return sum((G[i][k]*intprod(m[i],m[k]) for i in range(n) for k in range(n) if G[i][k]),F(0))
def norm(f):return intprod(poly(f),poly(f))
def frac(v):v=F(v);return f'{v.numerator}/{v.denominator}'
def csv(seq):return ','.join(map(str,seq))
def qvec(seq):return ','.join(map(frac,seq))
def trunc(C,m):return [[c if i<m and j<m else 0 for j,c in enumerate(r)] for i,r in enumerate(C)]
def sub(A,B):return [[a-b for a,b in zip(r,s)] for r,s in zip(A,B)]
def mismatch(A):return next((f'{i},{j}' for i,r in enumerate(A) for j in range(i+1,len(A)) if A[i][j]!=A[j][i]),'-')
def fixture(C,f,g,m):
 n=len(C);T=trunc(C,m);R=sub(C,T);af,ag,tf,rf=action(C,f),action(list(zip(*C)),g),action(T,f),action(R,f)
 nf,ng=norm(f),norm(g);lhs=intprod(poly(g),poly(af));rhs=intprod(poly(ag),poly(f));ha,ht,hr=hs(C),hs(T),hs(R);na,nr=norm(af),norm(rf)
 row=[norm(r)*nf-intprod(poly(r),poly(f))**2 for r in C];rrow=[norm(r)*nf-intprod(poly(r),poly(f))**2 for r in R]
 tail=[hs(sub(C,trunc(C,j))) for j in range(n+1)];assert lhs==rhs and ha==ht+hr and all(a==b+c for a,b,c in zip(af,tf,rf))
 assert ha*nf>=na and hr*nf>=nr
 fields=[qvec([G[i][i] for i in range(n)]),frac(nf),frac(ng),qvec(af),qvec(ag),qvec(tf),qvec(rf),frac(lhs),frac(rhs),mismatch(C),mismatch(T),frac(ha),frac(ht),frac(hr),frac(na),frac(nr),frac(ha*nf),frac(hr*nf),frac(ha*nf-na),frac(hr*nf-nr),qvec(row),qvec(rrow),qvec(tail)]
 return '|'.join([str(n),str(m),csv(v for r in C for v in r),csv(f),csv(g),*fields])
def cases():
 rng=Random(171);out=[]
 for n in range(1,9):
  for i in range(12):
   C=[[rng.randint(-1000,1000) for _ in range(n)] for _ in range(n)]
   f=[rng.randint(-1000,1000) for _ in range(n)];g=[rng.randint(-1000,1000) for _ in range(n)]
   if i==0:C=[[0]*n for _ in range(n)]
   if i==1:C=[[1000*((-1)**(j+k)) for k in range(n)] for j in range(n)]
   if i==2:C=[[int(j==k)*1000 for k in range(n)] for j in range(n)]
   if i==3:f=[0]*n
   if i==4:g=[0]*n
   if i==5:C=[[C[min(j,k)][max(j,k)] for k in range(n)] for j in range(n)]
   m=i%(n+1);out.append(fixture(C,f,g,m))
 return out
if __name__=='__main__':
 rows=cases()
 for j in range(0,len(rows),32):
  p=D/f'finite-rank-operators-{j//32+1}.txt';s='\n'.join(rows[j:j+32])+'\n'
  if '--write' in sys.argv:p.write_text(s)
  else:assert p.read_text()==s,p
 print(f'{len(rows)} independent exact polynomial integrations, shifted Rodrigues Gram verified')
