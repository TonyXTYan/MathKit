"""Independent SymPy integer Smith normal form and constructed exact chain quotient."""
import random,sys
from pathlib import Path
import sympy as s
from sympy.matrices.normalforms import smith_normal_form
from sympy.polys.domains import ZZ
def csv(xs):
    xs=list(xs);return ','.join(map(str,xs)) if xs else '-'
def diagonal(a):
    d=smith_normal_form(a,domain=ZZ)
    return [abs(int(d[i,i])) for i in range(min(a.rows,a.cols))]
def unimodular(n,rng):
    a=s.eye(n)
    if n<2:return a
    for _ in range(rng.randint(1,5)):
        i,j=rng.sample(range(n),2)
        if rng.randrange(3)==0:a.row_swap(i,j)
        else:
            q=rng.choice([-1,1]);a.row_op(i,lambda v,k:v+q*a[j,k])
    assert abs(a.det())==1
    return a
def diag_matrix(r,c,diag):
    a=s.zeros(r,c)
    for i,x in enumerate(diag):a[i,i]=x
    return a
def generate():
    rng=random.Random(181);rows=[]
    for r in range(6):
        for c in range(6):
            for _ in range(3):
                diag=[rng.randint(-5,5) for _ in range(min(r,c))]
                a=unimodular(r,rng)*diag_matrix(r,c,diag)*unimodular(c,rng)
                if any(abs(x)>32 for x in a):continue
                rows.append('|'.join(['s',str(r),str(c),csv(a),csv(diagonal(a))]))
    for _ in range(60):
        r,c=rng.randint(1,3),rng.randint(1,3);a=s.Matrix(r,c,[rng.randint(-12,12) for _ in range(r*c)])
        rows.append('|'.join(['s',str(r),str(c),csv(a),csv(diagonal(a))]))
    for p in range(6):
        for n in range(6):
            q=rng.randint(0,5);r=rng.randint(0,min(p,n));d=diag_matrix(p,n,[rng.randint(1,4) for _ in range(r)])
            v=unimodular(n,rng);u=unimodular(p,rng);lower=u*d*v.inv()
            k=n-r;C=diag_matrix(k,q,[rng.randint(0,8) for _ in range(min(k,q))]);C=unimodular(k,rng)*C*unimodular(q,rng)
            upper=v*s.zeros(r,q).col_join(C)
            assert lower*upper==s.zeros(p,q)
            if any(abs(x)>32 for x in lower) or any(abs(x)>32 for x in upper):continue
            dg=diagonal(C);rank=sum(x!=0 for x in dg);torsion=[x for x in dg if x>1]
            rows.append('|'.join(['h',str(p),str(n),str(q),csv(lower),csv(upper),str(r),str(rank),str(k-rank),csv(torsion)]))
    for p,n,q,lo,up,rank,upper_rank,torsion in [
        (0,1,1,[],[2],0,1,[2]),(0,2,1,[],[2,0],0,1,[2]),
        (1,3,2,[1,0,0],[0,0,2,0,0,3],1,2,[6]),
        (1,2,1,[2,-2],[3,3],1,1,[3]),(0,0,0,[],[],0,0,[]),
        (2,0,3,[],[],0,0,[])]:
        rows.append('|'.join(['h',str(p),str(n),str(q),csv(lo),csv(up),str(rank),str(upper_rank),str(n-rank-upper_rank),csv(torsion)]))
    # An independently verified impossible diagonal cap, not an implementation-selected failure.
    while True:
        a=s.Matrix(5,5,[rng.randint(-32,32) for _ in range(25)]);dg=diagonal(a)
        if dg[-1]>2**20:
            rows.append('|'.join(['x','5','5',csv(a),csv(dg)]));break
    return '\n'.join(rows)+'\n'
if __name__=='__main__':
    p=Path(__file__).resolve().parents[1]/'tests/fixtures/integral-homology-smith.tsv';data=generate()
    if '--write' in sys.argv:p.write_text(data)
    else:assert p.read_text()==data
    print(f'{len(data.splitlines())} independent exact Smith/constructed integral chain fixtures')
