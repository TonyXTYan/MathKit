"""Independent Floyd–Warshall plus heap replay reference for exact graph fixtures."""
import heapq, random, sys
from pathlib import Path
from sympy import Matrix, Integer, oo

def floyd(n,e,s):
    d=[[0 if i==j else None for j in range(n)] for i in range(n)]
    for u,v,w in e:
        if d[u][v] is None or d[u][v]>w:d[u][v]=w
    for k in range(n):
        for i in range(n):
            for j in range(n):
                if d[i][k] is not None and d[k][j] is not None:
                    v=d[i][k]+d[k][j]
                    if d[i][j] is None or v<d[i][j]:d[i][j]=v
    return d[s]

def symbolic_floyd(n,e,s):
    d=Matrix(n,n,lambda i,j:Integer(0) if i==j else oo)
    for u,v,w in e:d[u,v]=min(d[u,v],Integer(w))
    for k in range(n):
        for i in range(n):
            for j in range(n):d[i,j]=min(d[i,j],d[i,k]+d[k,j])
    return [None if d[s,j]==oo else int(d[s,j]) for j in range(n)]

def heap_replay(n,e,s):
    adj=[[] for _ in range(n)]
    for i,(u,v,w) in enumerate(e):adj[u].append((v,w,i))
    d=[None]*n;p=[None]*n;order=[];seen=set();d[s]=0;heap=[(0,s)]
    while heap:
        x,u=heapq.heappop(heap)
        if u in seen:continue
        seen.add(u);order.append(u)
        for v,w,i in adj[u]:
            if v in seen:continue
            c=x+w
            if d[v] is None or c<d[v]:d[v]=c;p[v]=i;heapq.heappush(heap,(c,v))
    return d,p,order
def csv(xs):return ','.join('-' if x is None else str(x) for x in xs)
def fixture():
    rng=random.Random(189)
    cases=[(1,[],0),(4,[(0,1,0),(1,2,0),(2,1,0),(0,2,5),(2,2,0),(0,1,0)],0),
           (32,[(i,i+1,1000000) for i in range(31)],0),
           (32,[(i,i+1,1000000) for i in range(31)],31),
           (3,[(0,1,3),(0,1,1),(1,2,1),(0,2,2)],0),
           (3,[(2,0,0),(0,1,1),(1,0,0),(2,2,0)],2)]
    for _ in range(110):
        n=rng.randint(1,16);e=[(rng.randrange(n),rng.randrange(n),rng.choice([0,1,2,5,1000000])) for _ in range(rng.randint(0,min(256,4*n)))]
        cases.append((n,e,rng.randrange(n)))
    cases.append((32,[(rng.randrange(32),rng.randrange(32),rng.randrange(1000001)) for _ in range(256)],17))
    lines=[]
    for i,(n,e,s) in enumerate(cases):
        d,p,order=heap_replay(n,e,s);assert d==floyd(n,e,s)
        if n<=8 and i<30:assert d==symbolic_floyd(n,e,s)
        lines.append('\t'.join([f'{n},{s}',';'.join(csv(row) for row in e) or '-',csv(d),csv(p),csv(order)]))
    return '\n'.join(lines)+'\n'

if __name__=='__main__':
    p=Path(__file__).resolve().parents[1]/'tests/fixtures/shortest-path.tsv';s=fixture()
    if '--write' in sys.argv:p.write_text(s)
    else:assert p.read_text()==s
    print(len(s.splitlines()),'exact Floyd–Warshall and heap replay fixtures (selected SymPy exact crosschecks)')
