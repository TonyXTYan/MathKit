"""Independent SymPy Rodrigues coefficients/derivatives, mpmath and SciPy oracle.
Default read-only verification, --write regenerates fixed fixtures.
"""
from pathlib import Path
from random import Random
from math import pi, sin, nextafter, inf
import sys
import sympy as S
import mpmath as mp
from scipy.special import roots_legendre
import numpy as np
mp.mp.dps=100
D=Path(__file__).resolve().parents[1]/'tests/special-functions'
x=S.Symbol('x')
P=[S.Poly(S.legendre(l,x),x) for l in range(17)]
F=[[S.lambdify(x,P[l].diff((x,m)).as_expr(),modules='mpmath') for m in range(l+2)] for l in range(17)]
def f(v):return format(float(v),'.17g')
def csv(v):return ','.join(f(z) for z in v)
def coef(l):return '|'.join(['c',str(l),','.join(str(int(P[l].nth(k)*2**l)) for k in range(l+1)),str(2**l)])
def jet(l,z):
    X=mp.mpf(z);return '|'.join(['j',str(l),f(z),csv([F[l][m](X) if m<=l else 0 for m in range(3)])])
def ar(l,m,c,s):
    k=abs(m);v=F[l][k](c);vp=F[l][k+1](c) if k<l else 0
    p=(-1)**k*s**k*v
    d=(-1)**k*((k*s**(k-1)*c*v if k else 0)-s**(k+1)*vp)
    if m<0:
        r=(-1)**k*mp.factorial(l-k)/mp.factorial(l+k);p*=r;d*=r
    return p,d
def assoc(l,m,z):
    c=mp.mpf(z);s=mp.sqrt((1-c)*(1+c));return '|'.join(['a',str(l),str(m),f(z),csv(ar(l,m,c,s))])
def sph(l,m,t,p):
    c,s=(mp.mpf(1),mp.mpf(0)) if t==0 else (mp.mpf(-1),mp.mpf(0)) if t==pi else (mp.cos(mp.mpf(t)),mp.sin(mp.mpf(t)))
    k=abs(m);v,d=ar(l,k,c,s);N=mp.sqrt(mp.mpf(2*l+1)/(4*mp.pi)*mp.factorial(l-k)/mp.factorial(l+k));sgn=-1 if m<0 and k%2 else 1
    a=sgn*N*v;da=sgn*N*d;phase=None
    for j in range(-4,5):
        if p==j*pi/2:phase=[1,1j,-1,-1j][m*j%4];break
    if phase is None:phase=mp.exp(mp.j*m*mp.mpf(p))
    y=a*phase;dt=da*phase;dp=mp.j*m*y;power=a*a
    # mpmath may create exact zero from polynomial parity; null denotes an
    # unrepresentable square of a mathematically nonzero amplitude.
    pw='null' if a!=0 and float(power)==0 else f(power);lg='null' if a==0 else f(2*mp.log(abs(a)))
    return '|'.join(['s',str(l),str(m),f(t),f(p),csv([mp.re(y),mp.im(y)]),csv([mp.re(dt),mp.im(dt)]),csv([mp.re(dp),mp.im(dp)]),f(a),f(N),pw,lg])
def gauss(n):
    X,W=mp.gauss_quadrature(n,'legendre');sx,sw=roots_legendre(n)
    assert np.allclose([float(v) for v in X],sx,rtol=0,atol=3e-15)
    assert np.allclose([float(v) for v in W],sw,rtol=0,atol=6e-15)
    return '|'.join(['g',str(n),csv(X),csv(W)])
def generate():
    rng=Random(4088);out=[]
    for l in range(17):
        out.append(coef(l))
        for z in [-1.,nextafter(-1.,0.),-.71,0.,.37,nextafter(1.,0.),1.]:out.append(jet(l,z))
        for m in range(-l,l+1):
            z=[-1.,1.,0.,.33,nextafter(1.,0.),-.71][(l+m)%6];out.append(assoc(l,m,z))
            t=[0.,pi,pi/2,nextafter(pi,0.),2**-55,.7,2.1][(l+m*3)%7];p=[-2*pi,-pi/2,0.,pi/2,pi,1.1,-.7][(l+m)%7];out.append(sph(l,m,t,p))
    for _ in range(40):
        l=rng.randrange(17);m=rng.randrange(-l,l+1);out.append(sph(l,m,rng.random()*pi,(rng.random()*4-2)*pi))
    for t in [2**-59,2**-60,2**-33,2**-34,nextafter(pi,0.)]:
        for m in [-16,16,1]:out.append(sph(16,m,t,.7))
    for n in range(1,17):out.append(gauss(n))
    return out
if __name__=='__main__':
    r=generate()
    for k in range(4):
        p=D/f'legendre-spherical-fixtures-{k+1}.txt';out='\n'.join(r[k::4])+'\n'
        if '--write' in sys.argv:p.write_text(out)
        assert p.read_text()==out
    print(f'{len(r)} independent exact/high precision Legendre, spherical and Gauss fixtures verified')
