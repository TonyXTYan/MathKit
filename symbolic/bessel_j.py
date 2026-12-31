"""Independent exact coefficient and high-precision Bessel / root oracle.
Default compares frozen fixtures; --write deliberately regenerates.
"""
from pathlib import Path
import sys, math
import mpmath as mp
from fractions import Fraction
from random import Random
from scipy.special import jv,jvp,jn_zeros
mp.mp.dps=100
D=Path(__file__).resolve().parents[1]/'tests/special-functions'
def f(x): return format(float(x),'.17g')
def csv(seq): return ','.join(f(v) for v in seq)
def co(n):
    k=abs(n);ld=2**k*math.factorial(k);sg=(-1)**k if n<0 else 1
    cs=[Fraction((-1)**j*math.factorial(k),4**j*math.factorial(j)*math.factorial(k+j)) for j in range(12)]
    return '|'.join(['c',str(n),str(sg),str(ld),','.join(str(v.numerator) for v in cs),','.join(str(v.denominator) for v in cs)])
def jet(n,x):
    X=mp.mpf(x);a=mp.besselj(n,X);b=(mp.besselj(n-1,X)-mp.besselj(n+1,X))/2;c=(mp.besselj(n-2,X)-2*a+mp.besselj(n+2,X))/4
    assert max(abs(float(v)-w) for v,w in zip((a,b,c),(jv(n,x),jvp(n,x,1),jvp(n,x,2))))<3e-12
    return '|'.join(['j',str(n),f(x),csv((a,b,c))])
def roots(n):
    zs=[mp.besseljzero(abs(n),j) for j in range(1,4)]
    assert max(abs(float(v)-w) for v,w in zip(zs,jn_zeros(abs(n),3)))<3e-12
    norms=[(mp.besselj(n-1,z)-mp.besselj(n+1,z))**2/8 for z in zs]
    # Independent radial integral and pair orthogonality for representative orders.
    if n in (0,2,8,16):
        for j,z in enumerate(zs):
            for k,w in enumerate(zs):
                obs=mp.quad(lambda r:r*mp.besselj(n,z*r)*mp.besselj(n,w*r),[0,1])
                assert abs(obs-(norms[j] if j==k else 0))<mp.mpf('1e-90')
    return '|'.join(['r',str(n),csv(zs),csv(norms)])
def cases():
    rng=Random(1009);out=[]
    for n in range(-16,17):
        out.append(co(n));edge=max(6,abs(n)/2+4);zs=[float(mp.besseljzero(abs(n),j)) for j in range(1,4)]
        xx=[0,2**-50,-2**-50,2**-30,-.125,.25,1,3,-3,math.nextafter(edge,-math.inf),edge,math.nextafter(edge,math.inf),-edge,40,-40]+zs+[math.nextafter(z,math.inf) for z in zs]+[rng.uniform(-40,40) for _ in range(5)]
        out.extend(jet(n,x) for x in xx);out.append(roots(n))
    return out
if __name__=='__main__':
    data=cases()
    for i in range(0,len(data),220):
        p=D/f'bessel-j-fixtures-{i//220+1}.txt';contents='\n'.join(data[i:i+220])+'\n'
        if '--write' in sys.argv:p.write_text(contents)
        else:assert p.read_text()==contents,p
    print(f'{len(data)} independent exact/high-precision fixtures; 36 radial integrals checked')
