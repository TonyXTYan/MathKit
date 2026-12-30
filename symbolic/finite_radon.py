"""Independent exact incidence matrices, cyclotomic slices, normal solves and disk reference."""
import sys,random,math
from pathlib import Path
import sympy as sp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from python.finite_radon import *
def incidence(p,dirs):
    # Build each grid line by parametrisation, independently of pixel binning.
    A=sp.zeros(len(dirs)*p,p*p)
    for j,d in enumerate(dirs):
        for b in range(p):
            points=[(b,y) for y in range(p)] if d==p else [(x,(d*x+b)%p) for x in range(p)]
            for x,y in points:A[j*p+b,y*p+x]=1
    return A
def tovec(x):return [int(v) for v in x]
def rows(a,p):return [a[i:i+p] for i in range(0,len(a),p)]
def arr(x):return ','.join(map(str,x))
def flat(x):return sum(x,[])
def main():
    rng=random.Random(141);lines=[];nfa=ns=nr=nd=0;noise=0
    for p in (2,3,5,7):
        n=p*p;ds=list(range(p+1));A=incidence(p,ds)
        assert A.T*A==p*sp.eye(n)+sp.ones(n)
        # Each row has exactly p pixels, full normal operator SPD.
        assert all(v==p for v in A*sp.ones(n,1))
        inverses={l:(A.T*A+l*sp.eye(n)).inv() for l in (0,1,7,100)}
        images=[[0]*n,[1]+[0]*(n-1),[3]*n,[(-1)**i*10000 for i in range(n)],list(range(-(n//2),n-(n//2)))]
        images += [[rng.randint(-10000,10000) for _ in range(n)] for _ in range(12)]
        for j,x in enumerate(images):
            dirs=ds if j%4==0 else list(reversed(ds)) if j%4==1 else [p,0] if j%4==2 else rng.sample(ds,rng.randint(1,p+1))
            T=incidence(p,dirs);image=sp.Matrix(x)
            y=[rng.randint(-1000000,1000000) for _ in range(len(dirs)*p)]
            f=tovec(T*image);b=tovec(T.T*sp.Matrix(y))
            assert radon_forward(p,x,dirs)==rows(f,p)
            assert radon_adjoint(p,rows(y,p),dirs)==b
            assert sum(u*v for u,v in zip(f,y))==sum(u*v for u,v in zip(x,b));nfa+=1
            if j<5 or j%4==0:lines.append('|'.join(['fa',str(p),arr(dirs),arr(x),arr(y),arr(f),arr(b)]))
            # Full exact and noisy data, plus regularised least squares.
            exact=tovec(A*image)
            error=[rng.randint(-3,3) for _ in exact]
            for l,data in ((0,exact),(0,[v+e for v,e in zip(exact,error)]),(1,exact),(7,[v+e for v,e in zip(exact,error)]),(100,[rng.randint(-1000000,1000000) for _ in exact])):
                back=A.T*sp.Matrix(data);want=inverses[l]*back
                got=radon_reconstruct(p,rows(data,p),l);den=got['denominator']
                assert sp.Matrix([sp.Rational(v,den) for v in got['numerators']])==want
                assert got['backprojection']==tovec(back) and all(v==0 for v in got['normalResidual'])
                if l==0 and data==exact:assert want==image
                if l==0 and data!=exact:
                    assert all(abs(v-u)<=sp.Rational(3*(2*p-1),p) for v,u in zip(want,image));noise+=1
                nr+=1
                if j in (0,1,3) and (l in (0,7,100)):
                    lines.append('|'.join(['rec',str(p),str(l),arr(data),arr(got['numerators']),str(den),arr(got['backprojection']),arr(got['normalResidual'])]))
        # All supported directions and frequencies for one nontrivial image.
        x=images[-1];z=sp.Symbol('z')
        for d in ds:
            T=incidence(p,[d]);proj=tovec(T*sp.Matrix(x))
            for k in range(p):
                frequency=[k,0] if d==p else [(-k*d)%p,k]
                # Compare polynomial coefficient vectors after reduction mod z^p-1.
                left=sp.Poly(sum(v*z**(k*b) for b,v in enumerate(proj)),z).rem(sp.Poly(z**p-1,z))
                right=sp.Poly(sum(v*z**(frequency[0]*(i%p)+frequency[1]*(i//p)) for i,v in enumerate(x)),z).rem(sp.Poly(z**p-1,z))
                assert left==right
                coeff=[int(left.nth(i)) for i in range(p)];got=radon_slice(p,x,d,k)
                assert got==dict(frequency=frequency,projectionBuckets=coeff,imageBuckets=coeff);ns+=1
                if (d+k)%3==0 or k==0:lines.append('|'.join(['slice',str(p),arr(x),str(d),str(k),arr(frequency),arr(coeff)]))
        # Sharp noise certificate for any selected pixel i=0: selected rays +δ, others −δ.
        errors=[1 if A[j,0] else -1 for j in range(A.rows)]
        got=radon_reconstruct(p,rows(errors,p));assert sp.Rational(got['numerators'][0],got['denominator'])==sp.Rational(2*p-1,p)
        # Single horizontal direction cannot distinguish two neighbouring pixels on one line.
        x=[1]+[0]*(n-1);y=[0,1]+[0]*(n-2)
        assert radon_forward(p,x,[0])==radon_forward(p,y,[0])
    for radius,offset,scale in [(r,o,s) for r in (1,2,9999,10000) for o in (-10000,-9999,-1,0,1,9999,10000) for s in (1,10000)]:
        c=sp.Integer(0) if abs(offset)>=radius else 2*sp.sqrt(radius**2-offset**2)/scale
        got=radon_disk(radius,offset,scale);sq=got['chordSquared']
        assert sp.Rational(*sq)==c*c
        assert abs(got['chord']-float(c))<=2e-14*max(float(c),1e-300);nd+=1
        if nd%2==0:lines.append('|'.join(['disk',str(radius),str(offset),str(scale),arr(sq),str(float(c))]))
    print(f'Exact independent incidence/adjoint {nfa}, slices {ns}, full ridge solves {nr} ({noise} noisy unregularised error checks), disks {nd}, 4 sharp noise examples; {len(lines)} portable fixtures')
    if '--write' in sys.argv:
        path=Path('tests/fixtures')
        for i in range(0,len(lines),40):(path/f'finite-radon-{i//40+1}.txt').write_text('\n'.join(lines[i:i+40])+'\n')
if __name__=='__main__':main()
