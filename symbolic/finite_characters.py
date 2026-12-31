"""Independent exact finite group representation/character oracle.
Uses SymPy matrices and explicit group multiplication, no production imports.
Default verifies committed fixtures without writing; --write regenerates.
"""
from pathlib import Path
from itertools import permutations,product
from random import Random
import sys
import sympy as S
P=Path(__file__).resolve().parents[1]/'tests'
I=S.I
def sign(p):return (-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))
def std(p):
    n=len(p);return S.Matrix(n-1,n-1,lambda i,j:int(i==p[j])-int(i==p[-1]))
def perm_group(n,even=False):
    G=[p for p in permutations(range(n)) if not even or sign(p)==1];return G,tuple(range(n)),lambda a,b:tuple(a[i] for i in b)
def cyclic(n):return list(range(n)),0,lambda a,b:(a+b)%n
def dihedral(n):return list(product(range(n),range(2))),(0,0),lambda a,b:((a[0]+(-1)**a[1]*b[0])%n,a[1]^b[1])
def direct_sum(fs):
    return lambda g:S.diag(*(f(g) for f in fs))
def scalar(f):return lambda g:S.Matrix([[f(g)]])
def group_specs():
    for n in [1,2,3,4,8]:
        g,e,m=cyclic(n)
        fs=[scalar(lambda x,k=k:I**(k*x)) for k in range(4) if (k*n)%4==0]
        if n==3:fs=[scalar(lambda x:1)]
        yield ('C'+str(n),g,e,m,fs,direct_sum([fs[0],fs[-1]]))
    for n in [4,6]:
        g,e,m=dihedral(n)
        fs=[scalar(lambda x,a=a,b=b:a**x[0]*b**x[1]) for a,b in product([1,-1],repeat=2)]
        rot=S.Matrix([[0,-1],[1,0]]) if n==4 else S.Matrix([[0,-1],[1,1]])
        # reflection satisfying S R S = R^-1, exact integer non-unitary basis for D6
        flip=S.diag(1,-1) if n==4 else S.Matrix([[0,1],[1,0]])
        fs.extend(lambda x,k=k,R=rot,F=flip:R**(k*x[0])*F**x[1] for k in range(1,n//2))
        yield ('D'+str(n),g,e,m,fs,direct_sum([fs[1],fs[-1],fs[-1]]))
    g,e,m=perm_group(3);fs=[scalar(lambda p:1),scalar(sign),std]
    yield ('S3',g,e,m,fs,direct_sum([fs[0],std,std,fs[1]]))
    g,e,m=perm_group(4)
    matchings=[frozenset([frozenset(a),frozenset(b)]) for a,b in [((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))]]
    def action(p):
        return tuple(matchings.index(frozenset(frozenset(p[i] for i in pair) for pair in mm)) for mm in matchings)
    fs=[scalar(lambda p:1),scalar(sign),lambda p:std(action(p)),std,lambda p:sign(p)*std(p)]
    yield ('S4',g,e,m,fs,direct_sum([fs[1],fs[2],fs[-1]]))
    g,e,m=perm_group(4,True);fs=[scalar(lambda p:1),std]
    yield ('A4',g,e,m,fs,direct_sum(fs))
    # Q8 via exact 2x2 Gaussian matrices, group indexed (sign,i-power,j-power).
    g=list(product(range(2),range(2),range(2)));e=(0,0,0)
    A=S.diag(I,-I);B=S.Matrix([[0,1],[-1,0]])
    def qrep(x):return (-1)**x[0]*A**x[1]*B**x[2]
    lookup={tuple(qrep(x)):x for x in g}
    m=lambda a,b:lookup[tuple(qrep(a)*qrep(b))]
    fs=[scalar(lambda x,a=a,b=b:a**x[1]*b**x[2]) for a,b in product([1,-1],repeat=2)]+[qrep]
    yield ('Q8',g,e,m,fs,direct_sum([fs[0],qrep,qrep]))
    g=list(product(range(4),range(4)));e=(0,0);m=lambda a,b:tuple((x+y)%4 for x,y in zip(a,b))
    fs=[scalar(lambda x,a=a,b=b:I**(a*x[0]+b*x[1])) for a,b in g]
    yield ('C4xC4',g,e,m,fs,direct_sum([fs[3],fs[7],fs[7]]))
def cpair(z):return [int(S.re(z)),int(S.im(z))]
def vec(v):return ','.join(map(str,v))
def flatpair(v):return vec(y for x in v for y in cpair(x))
def rep(rs):return str(rs[0].rows)+':'+flatpair(x for a in rs for x in a)
def ref(name,G,e,op,fs,target,rng,k):
    G=list(G);rng.shuffle(G);n=len(G);ix={x:i for i,x in enumerate(G)};ee=ix[e]
    table=[[ix[op(a,b)] for b in G] for a in G];inv=[next(j for j in range(n) if table[i][j]==ee and table[j][i]==ee) for i in range(n)]
    classes=[];unseen=set(range(n))
    while unseen:
        i=min(unseen);c=sorted({table[table[g][i]][inv[g]] for g in range(n)});classes.append(c);unseen.difference_update(c)
    fs=list(fs);rng.shuffle(fs)
    if k==1 and len(fs)>1:fs=fs[:-1]
    if k==2:fs=[fs[0],fs[0]] if n>1 else fs
    if k==3:fs=[target]
    reps=[[f(g) for g in G] for f in fs];tar=[target(g) for g in G]
    def check(R):
        d=R[0].rows;assert R[ee]==S.eye(d)
        for a in range(n):
            for b in range(n):assert R[a]*R[b]==R[table[a][b]]
        return [S.expand(S.trace(A)) for A in R]
    ch=[check(r) for r in reps];tc=check(tar)
    def inner(a,b):return S.expand(sum(S.conjugate(x)*y for x,y in zip(a,b))/n)
    gram=[[inner(a,b) for b in ch] for a in ch]
    ortho=gram==S.eye(len(ch)).tolist();sd=sum(r[0].rows**2 for r in reps);complete=ortho and sd==n and len(ch)==len(classes)
    regular=[n if i==ee else 0 for i in range(n)]
    rm=[inner(c,regular) for c in ch] if complete else None;tm=[inner(c,tc) for c in ch] if complete else None
    if complete:
        assert rm==[r[0].rows for r in reps]
        assert [sum(m*c[i] for m,c in zip(tm,ch)) for i in range(n)]==tc
    def cert(R,c):
        d=R[0].rows;ker=[i for i,A in enumerate(R) if A==S.eye(d)]
        return '/'.join([str(d),flatpair(c),flatpair(c[q[0]] for q in classes),vec(ker),str(int(len(ker)==1)),str(inner(c,c)),str(int(inner(c,c)==1))])
    return '|'.join([name+str(k),str(n),str(ee),vec(x for r in table for x in r),vec(inv),';'.join(rep(r) for r in reps),rep(tar),';'.join(vec(c) for c in classes),';'.join(cert(r,c) for r,c in zip(reps,ch)),cert(tar,tc),vec(y for row in gram for x in row for y in (S.re(x),S.im(x))),str(int(ortho)),str(sd),str(int(complete)),flatpair(regular),'-' if rm is None else vec(rm),'-' if tm is None else vec(tm)])
if __name__=='__main__':
    rng=Random(2159);r=[ref(*spec,rng,k) for spec in group_specs() for k in range(4)]
    for j in range(4):
        out='\n'.join(r[j::4])+'\n';p=P/f'finite-characters-{j+1}.tsv'
        if '--write' in sys.argv:p.write_text(out)
        assert p.read_text()==out
    print(f'{len(r)} independent exact SymPy representation/character cases verified')
