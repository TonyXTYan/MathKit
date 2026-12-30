"""Independent exact SymPy matrix and ordered-word Clifford oracle."""
import random
import sys
from itertools import product
from pathlib import Path
import sympy as S
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'python'))
from sl2_clifford import sl2_representation,sl2_tensor_decomposition,clifford_product,sign
x,y=S.symbols("x y")
def matrep(m):
    # Derive generator entries by differentiating homogeneous monomials.
    basis=[x**(m-k)*y**k for k in range(m+1)]
    def matrix(operator):
        return S.Matrix.hstack(*[S.Matrix([S.Poly(operator(v),x,y).coeff_monomial(b) for b in basis]) for v in basis])
    H=matrix(lambda f:x*S.diff(f,x)-y*S.diff(f,y))
    E=matrix(lambda f:x*S.diff(f,y));F=matrix(lambda f:y*S.diff(f,x))
    assert H*E-E*H==2*E and H*F-F*H==-2*F and E*F-F*E==H
    Q=H*H+2*(E*F+F*E);assert Q==m*(m+2)*S.eye(m+1)
    # Inner product from independently normalized symmetric tensor multiplicity.
    g=[1/S.binomial(m,k) for k in range(m+1)];G=S.diag(*g);assert E.T*G==G*F
    def entries(a):return list(a.diagonal())
    return H,E,F,dict(highestWeight=m,dimension=m+1,weights=entries(H),raising=[0]+[E[k-1,k] for k in range(1,m+1)],lowering=[F[k+1,k] for k in range(m)]+[0],metricDiagonal=list(map(str,g)),commutatorDiagonal=entries(E*F-F*E),casimirDiagonal=entries(Q))
def sparse(v):return [[i,c] for i,c in enumerate(v) if c]
def ref_tensor(m,n):
    hm,em,fm,_=matrep(m);hn,en,fn,_=matrep(n);I=S.eye(m+1);J=S.eye(n+1)
    H=S.kronecker_product(hm,J)+S.kronecker_product(I,hn)
    E=S.kronecker_product(em,J)+S.kronecker_product(I,en)
    F=S.kronecker_product(fm,J)+S.kronecker_product(I,fn);Q=H*H+2*(E*F+F*E)
    d=(m+1)*(n+1);summands=[];vectors=[]
    for k in range(min(m,n)+1):
        h=m+n-2*k
        # Find highest vector independently as the exact nullspace on the target weight subspace.
        idx=[i for i in range(d) if H[i,i]==h];N=E[:,idx].nullspace();assert len(N)==1
        w=S.zeros(d,1);z=N[0]/N[0][0]
        for i,c in zip(idx,z):w[i]=c
        tower=[];prev=S.zeros(d,1)
        for r in range(h+1):
            assert w!=S.zeros(d,1) and H*w==(h-2*r)*w and E*w==r*(h-r+1)*prev and Q*w==h*(h+2)*w
            tower.append(sparse(w));vectors.append(w);prev=w;w=F*w
        assert w==S.zeros(d,1)
        summands.append(dict(highestWeight=h,casimir=h*(h+2),tower=tower))
    assert len(vectors)==d and S.Matrix.hstack(*vectors).rank()==d
    return dict(dimension=d,summands=summands)
def word(mask,d):return [i for i in range(d) if mask//(2**i)%2]
def reduce_word(seq,sig):
    z=1;seq=list(seq);i=0
    # Adjacent rewriting, not the bit-parity product formula.
    while i+1<len(seq):
        if seq[i]>seq[i+1]:seq[i],seq[i+1]=seq[i+1],seq[i];z=-z;i=max(0,i-1)
        elif seq[i]==seq[i+1]:z*=sig[seq[i]];del seq[i:i+2];i=max(0,i-1)
        else:i+=1
    return sum(2**i for i in seq),z
def blade(a,b,sig):return reduce_word(word(a,len(sig))+word(b,len(sig)),sig)
def mult(a,b,sig):
    r=[0]*len(a)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            k,z=blade(i,j,sig);r[k]+=z*x*y
    return r
def reversion(a,sig):
    r=[0]*len(a)
    for i,x in enumerate(a):
        k,z=reduce_word(reversed(word(i,len(sig))),sig);r[k]=z*x
    return r
def pauli(a):
    p=[S.Matrix([[0,1],[1,0]]),S.Matrix([[0,-S.I],[S.I,0]]),S.diag(1,-1)]
    out=S.zeros(2)
    for i,c in enumerate(a):
        M=S.eye(2)
        for k in word(i,3):M=M*p[k]
        out+=c*M
    return out
def pairs(m):return [[S.re(c),S.im(c)] for c in m]
def ref_clifford(sig,a,b):
    p=mult(a,b,sig);A=reversion(a,sig);B=reversion(b,sig);P=reversion(p,sig);assert P==mult(B,A,sig)
    pr=None
    if sig==[1,1,1]:
        X=pauli(a);Y=pauli(b);Z=pauli(p);assert (Z-X*Y).applyfunc(S.expand)==S.zeros(2)
        assert pauli(A)==X.conjugate().T and pauli(B)==Y.conjugate().T
        pr=dict(left=pairs(X),right=pairs(Y),product=pairs(Z),matrixProduct=pairs(X*Y))
    return dict(product=p,reverseA=A,reverseB=B,reverseProduct=P,normA=mult(a,A,sig),normB=mult(b,B,sig),pauliRepresentation=pr)
def csv(a):return ','.join(map(str,a))
def matrix(a):return ';'.join(csv(v) for v in a)
def towers(s):return '/'.join(f"{v['highestWeight']},{v['casimir']}:"+'~'.join(matrix(t) for t in v['tower']) for v in s)
def rows_r(r):return [str(r['highestWeight']),str(r['dimension']),csv(r['weights']),csv(r['raising']),csv(r['lowering']),csv(r['metricDiagonal']),csv(r['commutatorDiagonal']),csv(r['casimirDiagonal'])]
def rows_t(r):return [str(r['dimension']),towers(r['summands'])]
def rows_c(r):
    p=r['pauliRepresentation'];return [csv(r[k]) for k in ('product','reverseA','reverseB','reverseProduct','normA','normB')]+['null' if p is None else '/'.join(matrix(p[k]) for k in ('left','right','product','matrixProduct'))]
def blade_audit():
    pairs_count=triples=0
    pauli_basis=[S.Matrix([z for pair in pairs(pauli([int(j==i) for j in range(8)])) for z in pair]) for i in range(8)]
    assert S.Matrix.hstack(*pauli_basis).rank()==8
    for d in range(1,5):
        N=2**d
        for sig in product((-1,1),repeat=d):
            table={(a,b):blade(a,b,sig) for a in range(N) for b in range(N)}
            for i in range(d):
                assert table[1<<i,1<<i]==(0,sig[i])
                for j in range(i):
                    assert table[1<<i,1<<j][1]==-table[1<<j,1<<i][1]
            for (a,b),(k,z) in table.items():assert k==a^b and z==sign(a,b,sig);pairs_count+=1
            for a,b,c in product(range(N),repeat=3):
                k,z=table[a,b];l,y=table[k,c];m,w=table[b,c];q,x=table[a,m]
                assert l==q and z*y==w*x;triples+=1
    return pairs_count,triples
def fixture_cases():
    rng=random.Random(5962)
    for m in range(13):
        expected=rows_r(matrep(m)[3]);assert rows_r(sl2_representation(m))==expected
        yield '|'.join(['R',str(m)]+expected)
    for m,n in product(range(7),repeat=2):
        expected=rows_t(ref_tensor(m,n));assert rows_t(sl2_tensor_decomposition(m,n))==expected
        yield '|'.join(['T',str(m),str(n)]+expected)
    for i in range(60):
        d=rng.randint(1,4);sig=[rng.choice([-1,1]) for _ in range(d)]
        if i%4==0:sig=[1,1,1];d=3
        a=[rng.randint(-16,16) for _ in range(2**d)];b=[rng.randint(-16,16) for _ in range(2**d)]
        if i==0:a=[0,1,0,0,0,0,0,0];b=[0,0,1,0,0,0,0,0]
        if i==1:a=[0]*len(a)
        if i==2:a=[16]*len(a);b=[-16]*len(b)
        if i==3:b=a
        expected=rows_c(ref_clifford(sig,a,b));assert rows_c(clifford_product(sig,a,b))==expected
        yield '|'.join(['C',csv(sig),csv(a),csv(b)]+expected)
if __name__=='__main__':
    pairs_count,triples=blade_audit()
    output='\n'.join(fixture_cases())+'\n';path=Path(__file__).resolve().parents[1]/'tests/fixtures/sl2-clifford.txt'
    if '--write' in sys.argv:path.write_text(output)
    else:assert path.read_text()==output
    print(f'122 exact SymPy/word fixtures; {pairs_count} blade pairs and {triples} associative blade triples')
