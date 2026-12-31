"""Independent exact harmonic/Laurent coefficients and 100-digit Bessel Y oracle.
Default read-only verifies frozen fixtures; --write regenerates.
"""
import sys,math
from fractions import Fraction
from pathlib import Path
from random import Random
import mpmath as mp
from scipy.special import yv,yvp,yn_zeros
mp.mp.dps=100
D=Path(__file__).resolve().parents[1]/'tests/special-functions'
def f(v):return format(float(v),'.17g')
def csv(v):return ','.join(f(z) for z in v)
def rational(r):return f'{r.numerator}/{r.denominator}'
def H(n):return sum((Fraction(1,j) for j in range(1,n+1)),Fraction(0))
def co(n):
    k=abs(n)
    sing=[f'{2*j-k}:{rational(Fraction(math.factorial(k-j-1),math.factorial(j)))}' for j in range(k)]
    return '|'.join(['c',str(n),str((-1)**k if n<0 else 1),','.join(sing) or '-',','.join(rational(H(j)+H(k+j)) for j in range(12))])
def jet(n,x):
    X=mp.mpf(x);a=mp.bessely(n,X);b=(mp.bessely(n-1,X)-mp.bessely(n+1,X))/2;c=(mp.bessely(n-2,X)-2*a+mp.bessely(n+2,X))/4
    Y=[a,b,c];J=[mp.besselj(n,X),(mp.besselj(n-1,X)-mp.besselj(n+1,X))/2,(mp.besselj(n-2,X)-2*mp.besselj(n,X)+mp.besselj(n+2,X))/4]
    assert all(abs(float(v)-w)<=3e-12*max(1,abs(float(v))) for v,w in zip(Y,[yv(n,x),yvp(n,x,1),yvp(n,x,2)]))
    assert abs(X*(J[0]*Y[1]-J[1]*Y[0])-2/mp.pi)<mp.mpf('1e-95')
    return '|'.join(['j',str(n),f(x),csv(Y),csv(J)])
def cases():
    out=[];rng=Random(197)
    for n in range(-16,17):
        k=abs(n);out.append(co(n));edge=max(6,k/2+4)
        xx=[2**-30,math.nextafter(2**-30,math.inf),2**-20,2**-10,.01,.25,1,2,3,4,5,6,8,math.nextafter(8,-math.inf)]
        if edge<8:xx += [math.nextafter(edge,-math.inf),math.nextafter(edge,math.inf)]
        for derivative in (0,1):
            rs=yn_zeros(k,3) if derivative==0 else __import__('scipy.special',fromlist=['ynp_zeros']).ynp_zeros(k,3)
            for z in rs:
                if z<=8:
                    # SciPy roots are merely fixture centers, independent mpmath evaluates stored numbers.
                    xx.extend([float(z),math.nextafter(float(z),-math.inf),math.nextafter(float(z),math.inf)])
        xx += [10**rng.uniform(-9,math.log10(8)) for _ in range(3)]
        out.extend(jet(n,x) for x in xx)
    return out
if __name__=='__main__':
    rows=cases()
    for i in range(0,len(rows),180):
        p=D/f'bessel-y-fixtures-{i//180+1}.txt';s='\n'.join(rows[i:i+180])+'\n'
        if '--write' in sys.argv:p.write_text(s)
        else:assert p.read_text()==s,p
    print(f'{len(rows)} independent exact/100-digit fixtures with separate Wronskian identity and SciPy cross-check')
