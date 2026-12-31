"""Independent GF(2) rank-invariant oracle, default read-only."""
from itertools import combinations
from pathlib import Path
import random,sys
from sympy.polys.matrices import DomainMatrix
from sympy import GF
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from python.persistent_homology import persistent_simplicial_homology as run
def rank(rows,n):
    return DomainMatrix.from_list(rows,GF(2)).rank() if rows and n else 0
def verify(fs,r):
    births={}
    for f,l in fs:
        for k in range(1,len(f)+1):
            for s in combinations(sorted(f),k):births[s]=min(l,births.get(s,l))
    levels=sorted(set(births.values()))
    for d in range(3):
        grade=sorted(s for s in births if len(s)==d+1)
        lower=sorted(s for s in births if len(s)==d)
        upper=sorted(s for s in births if len(s)==d+2)
        A=[[int(set(t)<=set(s)) for s in grade] for t in lower]
        B=[[int(set(t)<=set(s)) for t in grade] for s in upper]
        for a in levels:
            keep=[i for i,s in enumerate(grade) if births[s]<=a]
            local=[[row[i] for i in keep] for row in A]
            if not keep:Z=[]
            elif not A:Z=[[int(i==j) for i in range(len(keep))] for j in range(len(keep))]
            else:Z=DomainMatrix.from_list(local,GF(2)).nullspace().to_list()
            padded=[]
            for z in Z:
                row=[0]*len(grade)
                for i,v in zip(keep,z):row[i]=int(v)
                padded.append(row)
            for b in levels:
                if b<a:continue
                im=[row for s,row in zip(upper,B) if births[s]<=b]
                ref=rank(im+padded,len(grade))-rank(im,len(grade))
                got=sum(z["dimension"]==d and z["birthLevel"]<=a and (z["deathLevel"] is None or b<z["deathLevel"]) for z in r["intervals"])
                assert got==ref,(fs,d,a,b,got,ref)
def sig(out):
    return ";".join(",".join(map(str,[z["dimension"],z["birthIndex"],z["birthLevel"],z["deathIndex"] if z["deathIndex"] is not None else -1,z["deathLevel"] if z["deathLevel"] is not None else -1001]))+":"+','.join(map(str,z["representative"]))+":"+(','.join(map(str,z["boundingWitness"])) if z["boundingWitness"] is not None else "-") for z in out["intervals"]) or "-"
def cases():
    yield []
    yield [([0,1],0),([1,2],0),([0,2],0),([0,1,2],1)]
    yield [([0,1,2],0)]
    yield [(list(s),i-2) for i,s in enumerate(combinations(range(4),3))]
    yield [([1,0],-3),([0,1],3),([0],-4)]
    g=random.Random(182)
    for _ in range(75):
        yield [(g.sample(range(7),g.randint(1,3)),g.randint(-3,3)) for _ in range(g.randint(1,12))]
def lines():
    for fs in cases():
        r=run(fs);verify(fs,r)
        inp=';'.join(','.join(map(str,s))+':'+str(l) for s,l in fs) or "-"
        yield inp+'|'+sig(r)
if __name__=='__main__':
    target=Path(__file__).resolve().parents[1]/'tests/fixtures/persistent-homology.txt'
    data='\n'.join(lines())+'\n'
    if '--write' in sys.argv:target.write_text(data)
    else:assert target.read_text()==data
    print('80 exact independent rank-invariant cases')
