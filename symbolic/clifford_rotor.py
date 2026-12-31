"""Independent exact SymPy quaternion/Pauli action reference; no invocation of implementation."""
from pathlib import Path
import sympy as sp
I=sp.I
X=sp.Matrix([[0,1],[1,0]]);Y=sp.Matrix([[0,-I],[I,0]]);Z=sp.diag(1,-1)
basis=[X,Y,Z]
def U(q):
    a,b,c,d=map(sp.Integer,q)
    return a*sp.eye(2)-I*(b*X+c*Y+d*Z)
def vec(s):return list(map(int,s.split(',')))
def flat(x):return ','.join(map(str,x))
def raw(u):return [sp.simplify(sp.trace(u)/2),*[sp.simplify(I*sp.trace(u*m)/2) for m in basis]]
def enc(q,v):
    u=U(q);s=sum(x*x for x in q)
    m=sp.Matrix(3,3,lambda i,j:sp.simplify(sp.trace(basis[i]*u*basis[j]*u.H)/2))
    assert m.T*m==s*s*sp.eye(3) and m.det()==s**3
    return '|'.join([flat(q),str(s),flat(m),flat(m*sp.Matrix(v)),flat(raw(u.H)),flat(m.T)])
p=Path(__file__).resolve().parents[1]/'tests/fixtures/clifford-rotor.tsv'
rows=p.read_text().splitlines()
for line in rows:
    a,v,b,e=line.split('\t');a,v=vec(a),vec(v);actual=enc(a,v)
    if b!='-':
        b=vec(b);c=raw(U(b)*U(a));actual+='|'+enc(b,v)+'|'+enc(c,v)
    assert actual==e,(a,b)
assert len(rows)==120
print(len(rows),'independent exact Pauli rotor references')
