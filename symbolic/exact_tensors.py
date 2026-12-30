"""Independent SymPy fixtures for exact rectangular tensor/operator arithmetic."""
from pathlib import Path
import random
import sympy as s
R=random.Random(121)
def mat(m,n): return s.Matrix(m,n,[R.randint(-16,16) for _ in range(m*n)])
def enc(a): return ';'.join(','.join(str(v) for v in row) for row in a.tolist())
def flat(*args): return ','.join(str(x) for a in args for x in (list(a) if isinstance(a,s.MatrixBase) else [a]))
rows=[]
for _ in range(48):
    m,k,n=[R.randint(1,4) for _ in range(3)]
    a,b=mat(m,k),mat(k,n)
    rows.append(('contract',enc(a),enc(b),'0',flat(a*b)))
    rows.append(('kron',enc(a),enc(b),'0',flat(s.kronecker_product(a,b))))
    a,b=mat(m,m),mat(m,m)
    rows.append(('commutator',enc(a),enc(b),'0',flat(a*b-b*a,s.trace(a),s.trace(b))))
    a=mat(m,n)
    if a.is_zero_matrix:a[0,0]=1
    l=a*a.T;r=a.T*a;d=s.trace(l)
    # Partial trace directly from the full density outer product using flattened product basis.
    v=s.Matrix(list(a));rho=v*v.T
    assert l==s.Matrix(m,m,lambda i,j:sum(rho[i*n+k,j*n+k] for k in range(n)))
    assert r==s.Matrix(n,n,lambda i,j:sum(rho[k*n+i,k*n+j] for k in range(m)))
    rows.append(('reduction',enc(a),'-','0',flat(l,r,d,s.trace(l*l),d*d)))
    # Random permutation/sign unitary maps, mixed with a second independent map.
    def perm():
        q=list(range(m));R.shuffle(q)
        signs=[R.choice([-1,1]) for _ in range(m)]
        return s.Matrix(m,m,lambda i,j:signs[i] if j==q[i] else 0)
    t,u=R.randint(1,16),R.randint(1,16);ks=[t*perm(),u*perm()];scale=t*t+u*u
    c=sum((k.T*k for k in ks),s.zeros(m));f=[k*a for k in ks]
    out=sum((k*l*k.T for k in ks),s.zeros(m))
    assert c==scale*s.eye(m) and s.trace(out)==scale*d
    rows.append(('channel',enc(a),'!'.join(map(enc,ks)),str(scale),flat(c,*f,out,scale*d)))
# Rectangular replacement channel: two scalar-output branches discard the left factor.
a=s.Matrix([[1,2],[3,4]]);ks=[s.Matrix([[1,0]]),s.Matrix([[0,1]])];f=[k*a for k in ks]
rows.append(('channel',enc(a),'!'.join(map(enc,ks)),'1',flat(s.eye(2),*f,s.Matrix([[30]]),30)))
path=Path(__file__).resolve().parents[1]/'tests/fixtures/exact-tensors.tsv'
content='\n'.join('|'.join(row) for row in rows)+'\n'
if '--write' in __import__('sys').argv:path.write_text(content)
else:assert path.read_text()==content
print(f'{len(rows)} independent exact SymPy fixture cases')
