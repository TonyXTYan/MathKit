"""Independent exact ordered-word, rational rank and exterior-minor oracle."""
import random
import sys
from pathlib import Path
from itertools import product
import sympy as S
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"python"))
from grassmann_koszul import grassmann_algebra,koszul_complex,koszul_chain_composition,wedge,delta
def word(m,d):return [i for i in range(d) if m//2**i%2]
def mask(w):return sum(2**i for i in w)
def wordblade(a,b,d):
    seq=word(a,d)+word(b,d);z=1
    if len(set(seq))!=len(seq):return 0,0
    # Independent adjacent swap insertion, not mask parity formula.
    for i in range(1,len(seq)):
        j=i
        while j and seq[j]<seq[j-1]:
            seq[j],seq[j-1]=seq[j-1],seq[j];z=-z;j-=1
    return mask(seq),z
def ext(a,b,d,graded=False):
    r=[0]*len(a)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            if graded:k,z=wordblade(j,i,d);z*=(-1)**(len(word(i,d))*len(word(j,d)))
            else:k,z=wordblade(i,j,d)
            r[k]+=z*x*y
    return r
def deriv(a,v):
    d=len(v);r=[0]*len(a)
    for i,x in enumerate(a):
        w=word(i,d)
        for j,k in enumerate(w):r[mask(w[:j]+w[j+1:])]+=(-1)**j*v[k]*x
    return r
def unit(n,m):return [int(i==m) for i in range(n)]
def ref_grass(v,a,b):
    d=len(v);p=ext(a,b,d);sw=ext(a,b,d,True);g=[x-y for x,y in zip(p,sw)];da=deriv(a,v);db=deriv(b,v);dp=deriv(p,v)
    rhs=[x+y for x,y in zip(ext(da,b,d),ext([(-1)**len(word(i,d))*x for i,x in enumerate(a)],db,d))]
    dda=deriv(da,v);ddb=deriv(db,v);assert not any(g) and dp==rhs and not any(dda) and not any(ddb)
    return dict(product=p,gradedSwapped=sw,gradedCommutator=g,dLeft=da,dRight=db,dProduct=dp,leibnizRhs=rhs,dSquaredLeft=dda,dSquaredRight=ddb,berezin=[a[-1],b[-1],p[-1],da[-1],db[-1]])
def sparse(a):return [[i,x] for i,x in enumerate(a) if x]
def ref_koszul(v):
    d=len(v);N=1<<d;grades=[[m for m in range(N) if len(word(m,d))==k] for k in range(d+1)];dimensions=list(map(len,grades))
    full=S.Matrix.hstack(*[S.Matrix(deriv(unit(N,m),v)) for m in range(N)])
    assert full*full==S.zeros(N)
    differential=[[sparse(list(full[:,m])) for m in g] for g in grades]
    ranks=[full[:,g].rank() for g in grades];betti=[dimensions[k]-ranks[k]-(ranks[k+1] if k<d else 0) for k in range(d+1)]
    pivot=next((i for i,x in enumerate(v) if x),None);h=hs=None
    if pivot is not None:
        hs=v[pivot];mat=S.Matrix.hstack(*[S.Matrix(ext(unit(N,1<<pivot),unit(N,m),d)) for m in range(N)])
        assert full*mat+mat*full==hs*S.eye(N)
        h=[[sparse(list(mat[:,m])) for m in g] for g in grades]
        assert not any(betti)
    return dict(grades=grades,dimensions=dimensions,differential=differential,ranks=ranks,betti=betti,exact=not any(betti),euler=sum((-1)**k*n for k,n in enumerate(dimensions)),pivot=pivot,homotopyScale=hs,homotopyNumerators=h)
def linear(g,d):
    A=S.zeros(d)
    for i,(j,c) in enumerate(g):A[j,i]=c
    return A
def exterior_matrix(A,d):
    N=2**d;out=S.zeros(N)
    for i in range(N):
        a=word(i,d)
        for j in range(N):
            b=word(j,d)
            if len(a)==len(b):out[j,i]=A.extract(b,a).det() if a else 1
    return out
def single_columns(A):
    out=[]
    for j in range(A.cols):
        p=sparse(list(A[:,j]));assert len(p)<=1
        out.append(p[0] if p else [0,0])
    return out
def ref_map(v,w,u,a,b):
    d=len(v);N=1<<d;A=linear(a,d);B=linear(b,d);G=B*A;gen=single_columns(G)
    # For zero columns the declared target index is still metadata from composition.
    for i,(j,c) in enumerate(a):
        if gen[i][1]==0:gen[i][0]=b[j][0]
    aa=exterior_matrix(A,d);bb=exterior_matrix(B,d);gg=exterior_matrix(G,d);qq=bb*aa
    D=[S.Matrix.hstack(*[S.Matrix(deriv(unit(N,m),z)) for m in range(N)]) for z in (v,w,u)]
    assert S.Matrix(v)==A.T*S.Matrix(w) and S.Matrix(w)==B.T*S.Matrix(u)
    assert D[1]*aa==aa*D[0] and D[2]*bb==bb*D[1] and D[2]*gg==gg*D[0] and gg==qq
    return dict(firstBladeMap=single_columns(aa),secondBladeMap=single_columns(bb),compositeGenerators=gen,compositeBladeMap=single_columns(gg),sequentialBladeMap=single_columns(qq),commuting=True)
def exhaustive():
    pairs=triples=relations=0
    for d in range(1,5):
        N=1<<d;table={(a,b):wordblade(a,b,d) for a in range(N) for b in range(N)}
        for (a,b),(m,c) in table.items():
            expected=[0]*N;expected[m]=c;assert wedge(unit(N,a),unit(N,b))==expected;pairs+=1
        for a,b,c in product(range(N),repeat=3):
            m,x=table[a,b];n,y=table[m,c];q,z=table[b,c];r,w=table[a,q]
            assert (x*y==0 and z*w==0) or (n==r and x*y==z*w);triples+=1
        for m,i,j in product(range(N),range(d),range(d)):
            a=unit(N,m);v=unit(d,i);w=unit(d,j);e=unit(N,1<<j)
            di=lambda a:deriv(a,v);dj=lambda a:deriv(a,w)
            assert all(x+y==0 for x,y in zip(di(dj(a)),dj(di(a))))
            assert [x+y for x,y in zip(di(ext(e,a,d)),ext(e,di(a),d))]==[int(i==j)*x for x in a]
            assert delta(a,v)==di(a)
            relations+=1
    return pairs,triples,relations
def csv(a):return ','.join(map(str,a))
def mat(a):return ';'.join(csv(v) for v in a) if a else '-'
def grades(a):return '/'.join(csv(v) for v in a)
def cols(a):return '/'.join('~'.join(mat(c) for c in g) for g in a)
def opt(a):return 'null' if a is None else str(a)
def rows_g(r):return [csv(r[k]) for k in ("product","gradedSwapped","gradedCommutator","dLeft","dRight","dProduct","leibnizRhs","dSquaredLeft","dSquaredRight","berezin")]
def rows_k(r):return [grades(r['grades']),csv(r['dimensions']),cols(r['differential']),csv(r['ranks']),csv(r['betti']),str(int(r['exact'])),str(r['euler']),opt(r['pivot']),opt(r['homotopyScale']),'null' if r['homotopyNumerators'] is None else cols(r['homotopyNumerators'])]
def rows_m(r):return [mat(r[k]) for k in ('firstBladeMap','secondBladeMap','compositeGenerators','compositeBladeMap','sequentialBladeMap')]+[str(int(r['commuting']))]
def cases():
    rng=random.Random(6497)
    for i in range(40):
        d=rng.randint(1,4);v=[rng.randint(-16,16) for _ in range(d)];a=[rng.randint(-16,16) for _ in range(2**d)];b=[rng.randint(-16,16) for _ in range(2**d)]
        if i==0:v,a,b=[1,2],[0,1,0,0],[0,0,1,0]
        if i==1:v,a,b=[1,2],[0,1,0,0],[0,1,0,0]
        if i==2:v=[0]*d
        if i==3:a=[16]*len(a);b=[-16]*len(b);v=[16]*d
        r=rows_g(ref_grass(v,a,b));assert rows_g(grassmann_algebra(v,a,b))==r
        yield '|'.join(['G',csv(v),csv(a),csv(b)]+r)
    for i in range(40):
        d=rng.randint(1,4);v=[rng.randint(-16,16) for _ in range(d)]
        if i<4:v=[0]*(i+1)
        if 4<=i<8:v=[0]*(i-3)+[-1];v=v[:4];v[-1]=-16
        r=rows_k(ref_koszul(v));assert rows_k(koszul_complex(v))==r
        yield '|'.join(['K',csv(v)]+r)
    for i in range(40):
        d=rng.randint(1,4);u=[rng.randint(-2,2) for _ in range(d)]
        a=[[rng.randrange(d),rng.randint(-2,2)] for _ in range(d)];b=[[rng.randrange(d),rng.randint(-2,2)] for _ in range(d)]
        if i==0:d=2;u=[1,2];a=[[1,1],[0,-2]];b=[[0,1],[1,1]]
        if i==1:d=3;u=[0,0,0];a=[[0,4],[0,4],[1,4]];b=[[2,4],[1,4],[0,4]]
        if i==2:d=4;u=[1,-1,1,0];a=[[0,4],[1,4],[2,4],[3,4]];b=[[0,4],[1,4],[2,4],[3,4]]
        if i==3:d=4;u=[1,2,-2,0];a=[[2,1],[1,1],[0,1],[3,1]];b=[[0,1],[1,1],[2,1],[3,1]]
        w=[c*u[j] for j,c in b];v=[c*w[j] for j,c in a]
        r=rows_m(ref_map(v,w,u,a,b));assert rows_m(koszul_chain_composition(v,w,u,a,b))==r
        yield '|'.join(['M',csv(v),csv(w),csv(u),mat(a),mat(b)]+r)
if __name__=='__main__':
    count=exhaustive();output='\n'.join(cases())+'\n';path=Path(__file__).resolve().parents[1]/'tests/fixtures/grassmann-koszul.txt'
    if '--write' in sys.argv:path.write_text(output)
    else:assert path.read_text()==output
    print(f'120 exact word/SymPy fixtures; {count[0]} basis pairs, {count[1]} associative triples, {count[2]} contraction/creation pairs')
