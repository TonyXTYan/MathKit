"""Independent exact SymPy GF(2) rank/chain certificate and Z degree oracle."""
import random
import sys
from pathlib import Path
from itertools import combinations, permutations
import sympy as S
from sympy.polys.matrices import DomainMatrix
from sympy import GF
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"python"))
from simplicial_homology import simplicial_homology,simplicial_circle_degree
def rank(M):return DomainMatrix.from_Matrix(M).convert_to(GF(2)).rank()
def mat(columns,n):
    M=S.zeros(n,len(columns))
    for j,c in enumerate(columns):
        for i,s in c:M[i,j]=s
    return M
def chains(columns,n):
    M=S.zeros(n,len(columns))
    for j,c in enumerate(columns):
        assert c==sorted(set(c))
        for i in c:assert 0<=i<n;M[i,j]=1
    return M
def parity(M):return all(int(v)%2==0 for v in M)
def verify(facets,r):
    simplices=[sorted({tuple(v) for f in facets for v in combinations(sorted(f),k)}) for k in (1,2,3)]
    assert r['simplices']==[[list(v) for v in group] for group in simplices]
    n=list(map(len,simplices));D=[S.zeros(0,n[0])]
    for k in (1,2):
        # independent incidence via oriented deletion relation for each row.
        A=S.Matrix(n[k-1],n[k],lambda i,j:sum((-1)**s for s in range(k+1) if simplices[k][j][:s]+simplices[k][j][s+1:]==simplices[k-1][i]))
        assert A==mat(r['boundaryMatrices'][k-1],n[k-1]);D.append(A)
    D.append(S.zeros(n[2],0));assert D[1]*D[2]==S.zeros(n[0],n[2])
    ranks=list(map(rank,D));beta=[n[k]-ranks[k]-ranks[k+1] for k in range(3)]
    assert r['ranks']==ranks[1:3] and r['betti']==beta
    assert r['euler']==sum((-1)**k*n[k] for k in range(3))==sum((-1)**k*beta[k] for k in range(3))
    for k in range(3):
        C=chains(r['cycleBasis'][k],n[k]);B=chains(r['boundaryBasis'][k],n[k]);H=chains(r['homologyRepresentatives'][k],n[k])
        # cert: cycle/nullity, boundary membership plus independent span,
        # and one basis of cycles obtained by boundary + representatives.
        assert parity(D[k]*C) and parity(D[k]*B) and parity(D[k]*H)
        assert C.cols==rank(C)==n[k]-ranks[k]
        assert B.cols==rank(B)==ranks[k+1]
        assert rank(B.row_join(D[k+1]))==ranks[k+1]
        BH=B.row_join(H)
        assert H.cols==beta[k] and BH.cols==rank(BH)==C.cols
        assert rank(BH.row_join(C))==C.cols

def verify_degree(n,p,r):
    # Direct oriented chain map from each source edge to target edge.
    C=S.zeros(n,1);steps=[]
    for a,b in zip(p,p[1:]):
        if a==b:steps.append(0)
        elif (b-a)%n==1:C[a]+=1;steps.append(1)
        elif (a-b)%n==1:C[b]-=1;steps.append(-1)
        else:raise ValueError("bad independent edge")
    D=S.zeros(n,n)
    for i in range(n):D[i,i]=-1;D[(i+1)%n,i]=1
    assert D*C==S.zeros(n,1);assert all(v==C[0] for v in C)
    assert r==dict(steps=steps,edgeCoefficients=list(C),degree=C[0],collapsedEdges=steps.count(0),netSteps=sum(steps))

def csv(v):return ','.join(map(str,v))
def group(v):return ';'.join(csv(a) for a in v) if v else '-'
def groups(v):return '/'.join(group(a) for a in v)
def matrix(v):return '~'.join(group(c) for c in v) if v else '-'
def rows(r):
    return [groups(r['simplices']),'/'.join(matrix(m) for m in r['boundaryMatrices']),csv(r['ranks']),csv(r['betti']),str(r['euler']),groups(r['cycleBasis']),groups(r['boundaryBasis']),groups(r['homologyRepresentatives'])]
def drows(r):return [csv(r['steps']),csv(r['edgeCoefficients']),str(r['degree']),str(r['collapsedEdges']),str(r['netSteps'])]
def torus():
    idx=lambda i,j:(i%3)*3+j%3
    return [[idx(i,j),idx(i+1,j),idx(i+1,j+1)] for i in range(3) for j in range(3)]+[[idx(i,j),idx(i+1,j+1),idx(i,j+1)] for i in range(3) for j in range(3)]
def make():
    rng=random.Random(5789)
    cases=[[],[[0]],[[0],[1],[31]],[[0,1]],[[2,1],[1,0],[2,0]],[[2,0,1]],[[0,1,2],[0,1,3],[0,2,3],[1,2,3]],torus(),
        [[0,1,2],[0,1,3],[0,2,4],[0,3,5],[0,4,5],[1,2,5],[1,3,4],[1,4,5],[2,3,4],[2,3,5]],
        [[0,1,2],[2,1,0],[0,2],[1]],[[0,1,2],[10,11,12],[15]],[[0,1,2],[1,2,3],[0,2,3]],
        [[i] for i in range(32)]]
    while len(cases)<60:
        if len(cases)==59:
            while True:
                fs=[rng.sample(range(32),3) for _ in range(32)]
                if len({tuple(sorted(e)) for f in fs for e in combinations(f,2)})>64:break
        else:
            n=rng.randint(1,32);fs=[rng.sample(range(n),rng.randint(1,min(3,n))) for _ in range(rng.randint(0,32))]
        cases.append(fs)
    for i,facets in enumerate(cases):
        r=simplicial_homology(facets);verify(facets,r)
        if i==4:assert r['betti']==[1,1,0]
        if i==5:assert r['betti']==[1,0,0]
        if i==6:assert r['betti']==[1,0,1]
        if i==7:assert r['betti']==[1,2,1]
        if i==8:assert r['betti']==[1,1,1]
        shuffled=[list(reversed(f)) for f in reversed(facets)];assert simplicial_homology(shuffled)==r
        yield '|'.join(['H',group(facets)]+rows(r))
    for i in range(60):
        n=rng.randint(3,32);p=[rng.randrange(n)]
        for _ in range(rng.randint(1,180)):p.append((p[-1]+rng.choice([-1,0,1]))%n)
        while p[-1]!=p[0]:p.append((p[-1]+1)%n)
        if i<7:
            n,p=[(3,[0,1,2,0]),(3,[0,2,1,0]),(4,[0,0,1,2,3,0]),(4,[0,1,0]),(3,[0,0]),(32,[i%32 for i in range(257)]),(32,[(-i)%32 for i in range(257)])][i]
        r=simplicial_circle_degree(n,p);verify_degree(n,p,r)
        rev=simplicial_circle_degree(n,list(reversed(p)));assert rev['degree']==-r['degree']
        yield '|'.join(['D',str(n),csv(p)]+drows(r))
if __name__=='__main__':
    output='\n'.join(make())+'\n';path=Path(__file__).resolve().parents[1]/'tests/fixtures/simplicial-homology.txt'
    if '--write' in sys.argv:path.write_text(output)
    else:assert path.read_text()==output
    print('120 semi-independent fixtures: 60 exact GF(2) rank and full certificates, 60 integer degree chain maps; deterministic bases independently certified')
