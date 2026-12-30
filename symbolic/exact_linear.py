"""Independent exact SymPy certificates and deterministic fixtures."""
from pathlib import Path
from random import Random
import sympy as s

BASE = Path(__file__).resolve().parents[1]
def encode(v):
    return ",".join(str(x) for x in v)
def rows(a):
    return ";".join(encode(r) for r in a)
def corpus():
    cases=[([[0,0],[0,0]],[0,0]),([[0,0],[0,0]],[1,0]),
           ([[1,2,3],[2,4,6]],[4,8]),([[1,2,3],[2,4,6]],[4,9]),
           ([[0,2],[3,4]],[5,6]),([[1],[2],[3]],[2,4,6]),
           ([[1],[2],[3]],[2,4,7]),([[999,1000],[998,999]],[1,2]),
           ([[1,3],[2,1]],[1,1]),([[1,2,3,4,5,6]],[7])]
    rng=Random(431)
    for m,n in [(1,1),(2,3),(3,2),(3,4),(4,3),(6,6),(6,1),(1,6)]:
        for _ in range(4):
            a=[[rng.randint(-1000,1000) for j in range(n)] for i in range(m)]
            b=[rng.randint(-1000,1000) for i in range(m)]
            cases.append((a,b))
    return cases
def fixture(a,b):
    A=s.Matrix(a); B=s.Matrix(b); m,n=A.shape
    R,piv=A.rref()
    # RREF of A augmented with b eliminates a possibly nonzero b pivot.
    # Keep the coefficient RREF separate; exact particular and free basis via independent SymPy.
    kernel=[list(v) for v in A.nullspace()]
    sol=s.linsolve((A,B)); part="-"
    if sol != s.EmptySet:
        p=list(next(iter(sol)))
        symbols=set().union(*(x.free_symbols for x in p))
        part=encode(x.subs({t:0 for t in symbols}) for x in p)
        assert A*s.Matrix(part.split(","))==B
    # Independent exact elementary matrix composition. Certify E invertible and E[A|b].
    E=s.eye(m); ops=[]
    for k,j in enumerate(piv):
        C=E*A
        p=next(i for i in range(k,m) if C[i,j])
        if p!=k: ops.append(["swap",k,p])
        S=s.eye(m); S.row_swap(k,p); E=S*E
        C=E*A; D=s.eye(m); D[k,k]=1/C[k,j]
        if D[k,k]!=1: ops.append(["scale",k,D[k,k]])
        E=D*E
        C=E*A; T=s.eye(m)
        for i in range(m):
            if i!=k and C[i,j]:
                T[i,k]=-C[i,j]
                ops.append(["subtract",i,k,C[i,j]])
        E=T*E
    assert E.det()!=0 and E*A==R
    reduced=E*A.row_join(B)
    bad=next((i for i in range(m) if all(R[i,j]==0 for j in range(n)) and reduced[i,n]!=0),None)
    witness="-" if bad is None else encode(E.row(bad))
    return "|".join([rows(a),encode(b),encode(piv),rows(kernel),part,rows(reduced.tolist()),rows(E.tolist()),witness,rows(ops)])
def main():
    lines=[fixture(a,b) for a,b in corpus()]
    target=BASE/"tests/linear-algebra/exact-fixtures.txt"
    assert target.read_text()=="\n".join(lines)+"\n", "Stale exact fixtures"
    print(f"SymPy: {len(lines)} exact fixtures")
if __name__=="__main__":
    main()
