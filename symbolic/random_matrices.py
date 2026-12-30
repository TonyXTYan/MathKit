"""Independent NumPy eigvalsh/trace oracle for finite ensemble fixtures.
Run from the root: python symbolic/random_matrices.py [--write].
"""
import sys, pathlib, math
import numpy as np
import sympy as sp
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
from python.random_matrices import ensemble_normals,ensemble_spectrum,ensemble_matrix

def reference(kind,n,m,z):
    z=np.asarray(z,dtype=np.float64)
    if kind=='wishart':
        X=z.reshape(n,m); H=(X@X.T)/m
    else:
        H=np.zeros((n,n),dtype=complex if kind=='gue' else float)
        p=0
        for i,j in zip(*np.triu_indices(n)):
            if kind=='goe':
                v=z[p]*(np.sqrt(2.) if i==j else 1.)/np.sqrt(n);p+=1
            elif i==j: v=z[p]/np.sqrt(n);p+=1
            else: v=complex(z[p],z[p+1])/np.sqrt(2*n);p+=2
            H[i,j]=v;H[j,i]=np.conj(v)
    return H,np.linalg.eigvalsh(H),float(np.trace(H).real/n),float(np.trace(H@H).real/n)

def cases():
    rng=np.random.default_rng(291)
    for kind in ('goe','gue','wishart'):
        for n in (1,2,3,5,8,12,16):
            for m in ((1,3,32) if kind=='wishart' else (n,)):
                count=n*(n+1)//2 if kind=='goe' else n*n if kind=='gue' else n*m
                for mode,z in enumerate((np.zeros(count),rng.normal(size=count),rng.normal(size=count)*1e6/5,rng.normal(size=count)*1e-60,np.ones(count),np.arange(count)%3-1,ensemble_normals(kind,n,m,123456789))):
                    yield kind,n,m,mode,np.asarray(z,dtype=float)
def main():
    lines=[];maxerr=0.; maxmoment=0.;case_count=0
    for k,n,m,mode,z in cases():
        case_count+=1
        H,v,m1,m2=reference(k,n,m,z); scale=max(float(np.max(np.abs(H))),1e-300)
        edges=np.array([-4.123,-.73,.137,.91,4.12])*scale
        got=ensemble_spectrum(k,n,m,z.tolist(),edges.tolist()); re,im=ensemble_matrix(k,n,m,z.tolist())
        # Exact zeros not near bin thresholds; comparison is absolute relative to matrix scale.
        e=max(abs(np.asarray(got['values'])-v))/scale
        assert e<=2e-12,(k,n,m,e); maxerr=max(maxerr,e)
        assert np.max(abs(np.asarray(re)+1j*np.asarray(im)-H))/scale<=2e-14
        e1=abs(got['moment1']-m1)/scale;e2=abs(got['moment2']-m2)/max(scale*scale,1e-300)
        assert max(e1,e2)<=2e-12;maxmoment=max(maxmoment,e1,e2)
        # For all-zero matrices use edges far from underflow; numpy histogram last inclusive.
        counts=list(np.histogram(v,bins=edges)[0]);below=int(np.sum(v<edges[0]));above=int(np.sum(v>edges[-1]))
        assert (got['counts'],got['below'],got['above'])==(counts,below,above)
        def ser(a):return ','.join(map(str,a))
        if mode in (0,4,5,6) or (n<=3 and mode in (1,2,3)):
            lines.append('|'.join([k,str(n),str(m),('seed:123456789' if mode==6 else 'zero' if mode==0 else 'ones' if mode==4 else 'mod3' if mode==5 else ser(z)),ser(edges),ser(v),str(m1),str(m2),ser(counts),str(below),str(above),str(scale)]))
    # Exact symbolic realification identity: characteristic polynomial is square for 2x2 Hermitian matrix.
    a,b,c,d,t=sp.symbols('a b c d t',real=True)
    H=sp.Matrix([[a,b+sp.I*c],[b-sp.I*c,d]])
    B=sp.Matrix([[a,b,0,-c],[b,d,c,0],[0,c,a,b],[-c,0,b,d]])
    assert sp.expand(B.charpoly(t).as_expr()-H.charpoly(t).as_expr()**2)==0
    # Independent exact affine LCG closed form, high precision Box–Muller reference.
    import mpmath as mp
    mp.mp.dps=80
    for seed in (0,42,2**32-1):
        us=[]
        for j in range(1,11):
            state=(pow(1664525,j)*seed+1013904223*((pow(1664525,j)-1)//1664524))%2**32
            us.append((mp.mpf(state)+mp.mpf('0.5'))/2**32)
        normal=[]
        for u,v in zip(us[::2],us[1::2]):
            radius=mp.sqrt(-2*mp.log(u)); angle=2*mp.pi*v
            normal.extend((radius*mp.cos(angle),radius*mp.sin(angle)))
        got=ensemble_normals('gue',3,3,seed)
        assert len(got)==9 and len(normal)==10
        assert max(abs(mp.mpf(x)-y) for x,y in zip(got,normal))<mp.mpf('3e-15')
    print(f'NumPy {np.__version__}: {case_count} matrices; {len(lines)} portable fixtures; max scaled eigen error {maxerr:.4g}; max scaled trace moment error {maxmoment:.4g}; exact SymPy realification identity; 3 independent 80-digit RNG checks')
    if '--write' in sys.argv:
        p=pathlib.Path('tests/fixtures')
        for i in range(0,len(lines),40): (p/f'random-matrices-{i//40+1}.txt').write_text('\n'.join(lines[i:i+40])+'\n')
if __name__=='__main__': main()
