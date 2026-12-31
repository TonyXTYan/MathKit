"""Independent exact complex 2x2 SymPy matrix reference for SU(2)."""
import random,sys
from pathlib import Path
import sympy as s
I=s.I
def mat(q):
    a,b,c,d,e=map(s.Rational,q)
    return s.Matrix([[(a+I*b)/e,(c+I*d)/e],[(-c+I*d)/e,(a-I*b)/e]])
def coords(m):
    a,b=s.expand_complex(m[0,0]).as_real_imag()
    c,d=s.expand_complex(m[0,1]).as_real_imag()
    vals=list(map(s.simplify,[a,b,c,d]));den=s.ilcm(*[v.q for v in vals])
    out=[int(v*den) for v in vals]+[int(den)]
    assert max(map(abs,out))<=2**26
    assert mat(out)==m.applyfunc(s.expand)
    return out
def csv(x):return ','.join(map(str,x))
def edges(es):return ';'.join(f"{u}:{v}:{csv(q)}" for u,v,q in es)
def qs(q):return ';'.join(map(csv,q))
def ref_path(es,p):
    lookup={}
    for u,v,q in es:
        m=mat(q);lookup[u,v]=m;lookup[v,u]=m.conjugate().T
    m=s.eye(2);factors=[]
    for u,v in zip(p,p[1:]):
        factors.append(coords(lookup[u,v]));m=(lookup[u,v]*m).applyfunc(s.expand)
    tr=s.simplify(s.trace(m));trace=csv([tr.p,tr.q]) if p[0]==p[-1] else "-"
    return coords(m),trace,factors
def generate():
    rng=random.Random(176);pool=[]
    for i in range(4):
        for sign in (-1,1):
            v=[0]*4;v[i]=sign;pool.append(v+[1])
    for i in range(4):
        for j in range(i+1,4):
            for sign in (-1,1):
                v=[0]*4;v[i]=3;v[j]=sign*4;pool.append(v+[5])
    pool.extend([[1,1,1,1,2],[-1,1,-1,1,2],[2,2,2,2,4],[5,0,0,0,5]])
    rows=[]
    for _ in range(60):
        p,q=rng.choices(pool,k=2);r=coords((mat(p)*mat(q)).applyfunc(s.expand));rows.append('|'.join(['m',csv(p),csv(q),csv(r)]))
        rows.append('|'.join(['i',csv(p),csv(coords(mat(p).conjugate().T))]))
        direct=r if rng.randrange(2) else [-x for x in r[:4]]+[r[4]]
        rows.append('|'.join(['c',csv(q),csv(p),csv(direct),csv(r),str(int(r==direct))]))
    for j in range(45):
        es=[(0,1,rng.choice(pool)),(1,2,rng.choice(pool)),(2,0,rng.choice(pool)),(2,3,rng.choice(pool)),(3,0,rng.choice(pool))]
        p=rng.choice([[0],[0,1,2,0],[0,2,1,0],[0,1,0],[2,0,3,2],[0,1,2,3,0],[1,0,3,2],[3,2,0,1,2]])
        g=rng.choices(pool,k=4)
        orig,tr,factors=ref_path(es,p)
        tes=[(u,v,coords((mat(g[v])*mat(q)*mat(g[u]).conjugate().T).applyfunc(s.expand))) for u,v,q in es]
        trn,tt,tf=ref_path(tes,p)
        expected=coords((mat(g[p[-1]])*mat(orig)*mat(g[p[0]]).conjugate().T).applyfunc(s.expand))
        assert trn==expected and (tr=='-' or tr==tt)
        rows.append('|'.join(['t',edges(es),csv(p),csv(orig),tr,qs(factors) or '-']))
        rows.append('|'.join(['g',edges(es),csv(p),qs(g),csv(orig),csv(trn),edges(tes),tt,qs(tf) or '-']))
    return '\n'.join(rows)+'\n'
if __name__=='__main__':
    p=Path(__file__).resolve().parents[1]/'tests/fixtures/su2-gauge-transport.tsv';data=generate()
    if '--write' in sys.argv:p.write_text(data)
    else:assert p.read_text()==data
    print(f'{len(data.splitlines())} exact independent complex-matrix fixtures')
