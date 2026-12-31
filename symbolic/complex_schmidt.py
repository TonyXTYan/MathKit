"""Independent exact SymPy reduced states and spectral-projector oracle.
Default read-only verification, --write regenerates. NumPy crosscheck.
"""
from random import Random
from pathlib import Path
import sys
import sympy as s
import numpy as np
D=Path(__file__).resolve().parents[1]/'tests/linear-algebra'
def vals(M):return list(M)
def pairs(seq):
    out=[]
    for z in seq:
        z=s.expand_complex(z)
        out += [int(s.re(z)),int(s.im(z))]
    return ','.join(map(str,out))
def fp(seq):
    out=[]
    for z in seq:
        z=s.expand_complex(z)
        out += [float(s.re(z).evalf(70)),float(s.im(z).evalf(70))]
    return ','.join(format(x,'.17g') for x in out)
def ref(w):
    M=s.Matrix([[x+s.I*y for x,y in r] for r in w]);n=M.cols
    A=(M*M.conjugate().T).applyfunc(s.expand);B=(M.T*M.conjugate()).applyfunc(s.expand);t=s.trace(A);det=s.det(A);disc=s.discriminant(A.charpoly().as_expr())
    # Independent full density partial traces.
    full=M.reshape(2*n,1);rho=full*full.conjugate().T
    assert A==s.Matrix(2,2,lambda i,k:s.expand(sum(rho[i*n+j,k*n+j] for j in range(n))))
    assert B==s.Matrix(n,n,lambda j,k:s.expand(sum(rho[i*n+j,i*n+k] for i in range(2))))
    lam=sorted([v for v,m in A.eigenvals().items() for _ in range(m)],key=lambda x:float(x),reverse=True)
    assert len(lam)==2
    repeat=lam[0]==lam[1];rank=int(det!=0)+1
    if repeat:U=[s.eye(2)[:,0],s.eye(2)[:,1]]
    else:
        U=[]
        for k in range(2):
            # Exact spectral projector applied to its maximum diagonal index,
            # with deterministic smaller-index tie, then normalized.
            P=s.simplify((A-lam[1-k]*s.eye(2))/(lam[k]-lam[1-k]))
            j=0 if float(P[0,0])>=float(P[1,1]) else 1
            U.append(P[:,j]/s.sqrt(P[j,j]))
    # Evaluate at higher precision before cancellation in low-mode contraction.
    U=[x.evalf(70) for x in U]
    V=[(u.conjugate().T*M/s.sqrt(lam[k])).evalf(65) if k<rank else None for k,u in enumerate(U)]
    prob=[v/t for v in lam];coeff=[s.sqrt(v) for v in prob];trunc=(coeff[0]*U[0]*V[0]).evalf(65)
    # Independent LAPACK complex singular spectrum and optimal norm.
    N=np.array(M.tolist(),dtype=complex);r=np.linalg.svd(N,compute_uv=False);r=(r*r)/float(t)
    assert np.allclose(np.pad(r,(0,2-len(r))),[float(x) for x in prob],rtol=2e-10,atol=1e-14)
    entropy=-sum(v*s.log(v) for v in prob if v!=0)
    return '|'.join([str(n),pairs(M),pairs(A),pairs(B),str(t),str(det),str(disc),str(rank),str(int(repeat)),str(s.simplify(s.trace(A*A)/t**2)),
        ','.join(format(float(x.evalf(70)),'.17g') for x in prob),format(float(entropy.evalf(70)),'.17g'),fp(list(U[0])+list(U[1])),
        fp(V[0]),'-' if V[1] is None else fp(V[1]),fp(trunc)])
def cases():
    yield [[(1,0),(0,0)],[(0,0),(0,1)]]
    yield [[(1,0)],[(0,1)]]
    yield [[(0,0),(1,0)],[(1,0),(0,0)]]
    yield [[(0,0),(0,0)],[(16,-16),(16,16)]]
    yield [[(16,0),(15,0)],[(15,0),(14,0)]]
    yield [[(16,16),(15,15)],[(15,15),(14,14)]]
    yield [[(1,2),(3,4)],[(2,1),(4,3)]]
    yield [[(1,2),(3,4)],[(1,2),(3,4)]]
    yield [[(1,2),(3,4)],[(-2,1),(-4,3)]]
    yield [[(0,0),(1,1)],[(1,-1),(0,0)]]
    rng=Random(63084)
    for n in range(1,9):
        for j in range(6):
            w=[[(rng.randrange(-16,17),rng.randrange(-16,17)) for _ in range(n)] for _ in range(2)]
            if j==0:w[1]=[(-y,x) for x,y in w[0]]
            if j==1:w[1]=[(x,-y) for x,y in w[0]]
            if all(x==y==0 for r in w for x,y in r):w[0][0]=(1,0)
            yield w
if __name__=='__main__':
    r=[ref(w) for w in cases()]
    for k in range(3):
        p=D/f'complex-schmidt-fixtures-{k+1}.txt'
        data='\n'.join(r[k::3])+'\n'
        if '--write' in sys.argv:p.write_text(data)
        assert p.read_text()==data
    print(f'{len(r)} independent exact SymPy Gram / high precision spectral-projector and NumPy SVD fixtures verified')
