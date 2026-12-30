"""Independent explicit graph matching enumeration and SymPy chain oracle."""
from itertools import combinations,product
from functools import lru_cache
from pathlib import Path
from math import prod
import random,sys
import sympy as s
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from python import gaussian_wick as runtime
@lru_cache(None)
def matchings(n):
    # Independently enumerate subsets of graph edges, filter disjoint full covers.
    if n%2:return ()
    edges=list(combinations(range(n),2));result=[]
    masks=[(1<<i)|(1<<j) for i,j in edges];full=(1<<n)-1
    for inds in combinations(range(len(edges)),n//2):
        covered=0
        for k in inds:
            if covered&masks[k]:break
            covered|=masks[k]
        else:
            if covered==full:result.append(tuple(edges[k] for k in inds))
    return tuple(result)
def reference(cov,labels):
    pairs=matchings(len(labels));weights=[prod(cov[labels[i]][labels[j]] for i,j in p) for p in pairs]
    branches=[]
    if labels and len(labels)%2==0:
        for j in range(1,len(labels)):
            child=labels[1:j]+labels[j+1:]
            cs=matchings(len(child));v=sum(prod(cov[child[i]][child[k]] for i,k in p) for p in cs);w=cov[labels[0]][labels[j]]
            branches.append([j,w,v,len(cs),w*v])
    return dict(momentNumerator=sum(weights),pairingCount=len(pairs),branches=branches)
def chain(m,q,l):
    n=len(q);a=2+m
    A=s.Matrix(n,n,lambda i,j:a if i==j else -1 if abs(i-j)==1 else 0)
    det=int(A.det());inv=A.inv();num=[[int(det*inv[i,j]) for j in range(n)] for i in range(n)]
    assert A*s.Matrix(num)==det*s.eye(n)
    th=[1]+[int(A[:j,:j].det()) for j in range(1,n+1)]
    assert all(x>0 for x in th)
    action=int((s.Matrix(q).T*A*s.Matrix(q))[0]);prec=[[int(A[i,j]) for j in range(n)] for i in range(n)]
    w=reference(num,l);den=1 if len(l)%2 else det**(len(l)//2)
    # Rational Wick sum directly on the independent SymPy inverse.
    val=sum(prod(inv[l[i],l[j]] for i,j in edges) for edges in matchings(len(l)))
    assert val==s.Rational(w['momentNumerator'],den)
    return dict(continuants=th,determinant=det,precision=prec,inverseNumerators=num,twiceAction=action,normalizationSquared=[1,det],**w,momentDenominator=den)
def csv(a):return ','.join(map(str,a)) or '-'
def flat(a):return csv([x for r in a for x in r])
def generate():
    rng=random.Random(132);lines=[];formal_count=chain_count=0
    cases=[([[1]],[0]*n) for n in range(11)]+[([[-8]],[0]*10),([[0]],[0]*10),([[1,2],[2,1]],[0,1,0,1]),([[0,-1],[-1,0]],[0,1,0,1])]
    for n,degree in product(range(1,9),range(11)):
        A=[[0]*n for _ in range(n)]
        for i in range(n):
            for j in range(i,n):A[i][j]=A[j][i]=rng.randint(-8,8)
        cases.append((A,[rng.randrange(n) for _ in range(degree)]))
    for A,l in cases:
        r=reference(A,l);assert runtime.formal_wick_certificate(A,l)==r;formal_count+=1
        lines.append('|'.join(['W',str(len(A)),flat(A),csv(l),csv([r['momentNumerator'],r['pairingCount']]),flat(r['branches'])]))
    for n,m,degree in product(range(1,9),range(5),range(5)):
        q=[rng.randint(-8,8) for _ in range(n)];l=[rng.randrange(n) for _ in range(degree)]
        r=chain(m,q,l);assert runtime.gaussian_chain_certificate(m,q,l)==r;chain_count+=1
        if degree in [0,4] or (n in [1,8] and m in [0,4]):
            vals=[r['determinant'],r['twiceAction'],*r['normalizationSquared'],r['momentNumerator'],r['pairingCount'],r['momentDenominator']]
            lines.append('|'.join(['G',str(m),csv(q),csv(l),csv(r['continuants']),flat(r['precision']),flat(r['inverseNumerators']),csv(vals),flat(r['branches'])]))
    print('independent explicit matching + SymPy exact chain cases',formal_count,chain_count,'shared fixtures',len(lines))
    return '\n'.join(lines)+'\n'
if __name__=='__main__':
    Path('tests/fixtures/gaussian-wick.txt').write_text(generate())
