"""Exact matrix Taylor references and independent high precision eigenspectrum."""
from fractions import Fraction as F
from pathlib import Path
from math import factorial,frexp,ldexp
import random,sys
import mpmath as mp
import sympy as sp
mp.mp.dps=90
def csv(xs):return ','.join(map(str,xs))
def flat(a):return [x for r in a for x in r]
def ref_exp(A,p,q,m):
    n=len(A);B=sp.Matrix(A)*sp.Rational(p,q);P=sp.eye(n)
    for j in range(1,m+1):P+=B**j/sp.factorial(j)
    norm=max(sum(abs(F(p,q)*x) for x in r) for r in A)
    bound=norm**(m+1)/factorial(m+1)/(1-norm/F(m+2))
    hp=mp.expm(mp.matrix([[mp.mpf(p)*x/q for x in r] for r in A]))
    err=max(sum(abs(hp[i,j]-mp.mpf(str(P[i,j]))) for j in range(n)) for i in range(n))
    assert err<=mp.mpf(bound.numerator)/bound.denominator+mp.mpf('1e-85')
    return '|'.join(['E',str(n),str(p),str(q),str(m),csv(flat(A)),str(norm),str(bound),csv(P)])
def ref_l(A,v,k):
    n=len(A);mx=max(map(abs,flat(A)));scale=ldexp(1.,frexp(mx)[1]-1) if mx else 1.
    M=mp.matrix([[mp.mpf(x)/scale for x in r] for r in A]);e=mp.eigsy(M,eigvals_only=True)
    return '|'.join(['L',str(n),str(k),csv(flat(A)),csv(v),repr(scale),csv(mp.nstr(x,30) for x in e)])
def fixture():
    rng=random.Random(192);rows=[]
    for A,p,q,m in [([[0,1],[0,0]],1,2,4),([[0,-1],[1,0]],1,2,12),([[1]],-1,2,0),([[0]],16,1,12),([[16,-16],[-16,16]],0,1,7),([[1,-1],[-1,1]],1,4,12),([[1,0,0],[0,1,0],[0,0,1]],-1,2,12)]:
        rows.append(ref_exp(A,p,q,m))
    for _ in range(65):
        n=rng.randint(1,4);q=rng.choice([1,2,4,8,16]);p=rng.choice([-2,-1,0,1,2]);m=rng.randint(0,12)
        a=[[rng.randint(-2,2) for _ in range(n)] for _ in range(n)]
        if 2*abs(p)*max(sum(map(abs,r)) for r in a)>q:p=0
        rows.append(ref_exp(a,p,q,m))
    for A,v,k in [([[2.,1.,0.],[1.,3.,1.],[0.,1.,4.]],[1.,0.,0.],3),([[2.,0.],[0.,3.]],[1.,0.],2),([[0.,0.],[0.,0.]],[1.,2.],2),([[1.,1e-100],[1e-100,1.]],[1.,0.],2)]:
        rows.append(ref_l(A,v,k))
    b=1+2*sys.float_info.epsilon;rows.append(ref_l([[1.,b],[b,b*b]],[b,-1.],2))
    for _ in range(65):
        n=rng.randint(2,8);k=rng.randint(1,n);scale=ldexp(1.,rng.choice([-200,-40,0,40,200]))
        a=[[0.]*n for _ in range(n)]
        for i in range(n):
            for j in range(i,n):a[i][j]=a[j][i]=scale*rng.randint(-8,8)
        v=[float(rng.randint(-8,8)) for _ in range(n)]
        if not any(v):v[0]=1.
        rows.append(ref_l(a,v,k))
    return '\n'.join(rows)+'\n'
if __name__=='__main__':
    p=Path(__file__).resolve().parents[1]/'tests/fixtures/lanczos-exponential.tsv';s=fixture()
    if '--write' in sys.argv:p.write_text(s)
    else:assert p.read_text()==s
    print(len(s.splitlines()),'exact Taylor / 90-digit independent exponential and symmetric eigen references')
