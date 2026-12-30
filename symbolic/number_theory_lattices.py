"""Independent SymPy exact continued fractions and lattice certificates."""
from fractions import Fraction
from pathlib import Path
from itertools import product
import random,sys,math
import sympy as sp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from python.number_theory_lattices import continued_fraction,reduce_lattice
def cf_oracle(a,b):
    ks=sp.continued_fraction(sp.Rational(a,b))
    conv=list(sp.continued_fraction_convergents(ks))
    rows=[[int(k),int(x.p),int(x.q),abs(a*int(x.q)-b*int(x.p)),b*int(x.q)] for k,x in zip(ks,conv)]
    assert len(rows)==len(ks) and Fraction(rows[-1][1],rows[-1][2])==Fraction(a,b)
    for r,s in zip(rows,rows[1:]):
        assert abs(r[1]*s[2]-s[1]*r[2])==1
        assert r[3]*s[2]<=b
    return rows

def lattice_oracle(a,b):
    A=sp.Matrix.hstack(sp.Matrix(a),sp.Matrix(b));u=sp.Matrix(a);v=sp.Matrix(b);steps=0
    while True:
        if v.dot(v)<u.dot(u):u,v=v,u
        ratio=Fraction(int(u.dot(v)),int(u.dot(u)))
        if abs(ratio)<=Fraction(1,2):break
        w=v-math.floor(ratio+Fraction(1,2))*u
        assert w.dot(w)<v.dot(v)
        v=w;steps+=1
        assert steps<=128
    B=sp.Matrix.hstack(u,v);U=A.inv()*B;R=B.inv().T
    assert abs(U.det())==1 and B==A*U and u.dot(u)<=v.dot(v) and 2*abs(u.dot(v))<=u.dot(u)
    den=abs(int(B.det()))
    assert B.T*R==sp.eye(2)
    def cols(M):return [list(map(int,M[:,i])) for i in range(2)]
    return dict(basis=cols(B),transform=cols(U),determinant=int(B.det()),reciprocalNumerators=cols(R*den),reciprocalDenominator=den,steps=steps)
def exhaustive_minima(a,b,g):
    # Enumerate physical integer vectors, not coefficients of the reduced basis.
    u,v=g['basis'];n1=sum(x*x for x in u);n2=sum(x*x for x in v)
    if n2>100:return False
    A=sp.Matrix.hstack(sp.Matrix(a),sp.Matrix(b));inv=A.inv()
    best1=best2=n2
    for x,y in product(range(-math.isqrt(n2),math.isqrt(n2)+1),repeat=2):
        n=x*x+y*y
        if not 0<n<=n2:continue
        z=inv*sp.Matrix([x,y])
        if any(t.q!=1 for t in z):continue
        best1=min(best1,n)
        if u[0]*y-u[1]*x!=0:best2=min(best2,n)
    assert (best1,best2)==(n1,n2),(a,b,g,best1,best2)
    return True
def line_cf(a,b,g):return '|'.join(['cf',str(a),str(b),';'.join(','.join(map(str,r)) for r in g)])
def line_lat(a,b,g):
    vec=lambda z:','.join(map(str,z))
    return '|'.join(['lat',vec(a),vec(b),vec(sum(g['basis'],[])),vec(sum(g['transform'],[])),str(g['determinant']),vec(sum(g['reciprocalNumerators'],[])),str(g['reciprocalDenominator']),str(g['steps'])])
def main():
    rng=random.Random(138);lines=[];c=0;l=0;e=0;max_steps=0
    for a,b in list(product(range(-25,26),range(1,26)))+[(rng.randint(-10**6,10**6),rng.randint(1,10**6)) for _ in range(200)]+[(-10**6,1),(10**6,999999),(832040,514229),(-832040,514229),(0,10**6),(1,10**6),(-1,10**6)]:
        g=cf_oracle(a,b);assert continued_fraction(a,b)==g;c+=1
        if c%19==0 or c>1275 and c%3==0 or c>1475:lines.append(line_cf(a,b,g))
    raw=list(product(range(-2,3),repeat=4))+[tuple(rng.randint(-10000,10000) for _ in range(4)) for _ in range(180)]+[(10000,9999,9999,9998),(9999,9998,10000,9999),(10000,10000,-10000,10000),(1,0,10000,1),(1,0,-10000,-1),(2,0,1,1),(2,0,-1,1),(6765,4181,4181,2584),(4181,2584,6765,4181),(-6765,-4181,4181,2584),(1,1,10000,9999)]
    for x,y,z,w in raw:
        a,b=[x,y],[z,w]
        if x*w-y*z==0:
            try:reduce_lattice(a,b);raise AssertionError('singular accepted')
            except ValueError:pass
            continue
        g=lattice_oracle(a,b);assert reduce_lattice(a,b)==g;l+=1;max_steps=max(max_steps,g['steps'])
        e+=exhaustive_minima(a,b,g)
        if l%13==0 or l>496 and l%5==0 or (x,y,z,w) in raw[-11:]:lines.append(line_lat(a,b,g))
    print(f'Exact SymPy: {c} rational, {l} nonsingular lattice certificates, {e} exhaustive successive-minimum checks, max observed Gauss steps {max_steps}; {len(lines)} portable fixtures')
    if '--write' in sys.argv:Path('tests/fixtures/number-theory-lattices.txt').write_text('\n'.join(lines)+'\n')
if __name__=='__main__':main()
