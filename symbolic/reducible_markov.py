"""Independent SymPy normalized solve, cycle enumeration, exact finite prefix.
Default read-only verification; --write regenerates deterministic fixtures."""
from pathlib import Path
from math import gcd,lcm
from itertools import permutations
from random import Random
import sys
import sympy as sp
F=Path(__file__).resolve().parents[1]/'tests/probability/reducible-markov-fixtures.txt'
def vec(x):return ','.join(map(str,x))
def rows(x):return ';'.join(vec(y) for y in x)
def reference(w,m,k):
    n=len(w);P=sp.Matrix([[sp.Rational(x,sum(r)) for x in r] for r in w]);mu=sp.Matrix([[sp.Rational(x,sum(m)) for x in m]])
    reach=[]
    for i in range(n):
        todo=[i];seen={i}
        while todo:
            for j,x in enumerate(w[todo.pop()]):
                if x and j not in seen:seen.add(j);todo.append(j)
        reach.append(seen)
    groups=[];unseen=set(range(n))
    while unseen:
        i=min(unseen);s=sorted(j for j in unseen if j in reach[i] and i in reach[j]);unseen.difference_update(s);groups.append(s)
    closed=[s for s in groups if all(j in s for i in s for j,x in enumerate(w[i]) if x)]
    classes=[]
    for s in groups:
        g=0
        if s in closed:
            for z in range(1,len(s)+1):
                for path in permutations(s,z):
                    if all(w[path[i]][path[(i+1)%z]] for i in range(z)):g=gcd(g,z)
        classes.append(vec(s)+':'+str(g))
    tr=sorted(set(range(n))-set(sum(closed,[])));basis=[]
    for s in closed:
        A=(P.extract(s,s).T-sp.eye(len(s)));A[-1,:]=sp.ones(1,len(s));b=sp.zeros(len(s),1);b[-1]=1
        v=A.inv()*b;basis.append([v[s.index(i)] if i in s else 0 for i in range(n)])
    H=sp.zeros(n,len(closed));T=sp.zeros(n,1)
    for j,s in enumerate(closed):
        for i in s:H[i,j]=1
    if tr:
        A=sp.eye(len(tr))-P.extract(tr,tr);B=A.inv()
        for j,s in enumerate(closed):
            x=B*sp.Matrix([sum(P[i,v] for v in s) for i in tr])
            for i,v in zip(tr,x):H[i,j]=v
        for i,v in zip(tr,B*sp.ones(len(tr),1)):T[i]=v
    a=mu*H;mix=a*sp.Matrix(basis);d=[mu*P**i for i in range(k+1)]
    avg=lambda xs:list(sum(xs,sp.zeros(1,n))/k)
    guarantee=all(not a[j] or classes[groups.index(s)].endswith(':1') for j,s in enumerate(closed))
    return '|'.join([rows(w),vec(m),str(k),';'.join(classes),vec(tr),rows(basis),rows(H.tolist()),vec(T),vec(a),vec(mix),'1' if guarantee else '0',rows([list(v) for v in d]),vec(avg(d[:-1])),vec(avg(d[1:])),str(lcm(*map(sum,w)))])
def generate():
    cases=[([[1]],[1],8),([[0,1,0,3],[0,0,1,0],[0,1,0,0],[0,0,0,1]],[1,0,0,0],8),([[0,1,0,3],[0,1,3,0],[0,3,1,0],[0,0,0,1]],[1,0,0,0],8),([[0,1,0,3],[0,0,1,0],[0,1,0,0],[0,0,0,1]],[0,0,0,1],8),([[0,1],[1,0]],[1,1],8)]
    rng=Random(3841)
    for n in range(1,7):
        for _ in range(10):
            w=[[rng.randrange(1,17) if rng.random()<.35 else 0 for j in range(n)] for i in range(n)]
            for i,r in enumerate(w):
                if not sum(r):r[i]=1
            m=[rng.randrange(0,17) for _ in range(n)]
            if not sum(m):m[0]=1
            k=1
            while k<8 and sum(m)*lcm(*map(sum,w))**(k+1)*(k+1)<=2**110:k+=1
            cases.append((w,m,k))
    return '\n'.join(reference(*c) for c in cases)+'\n'
if __name__=='__main__':
    out=generate()
    if '--write' in sys.argv:F.write_text(out)
    assert F.read_text()==out
    print('65 independent exact SymPy chain/prefix fixtures verified')
