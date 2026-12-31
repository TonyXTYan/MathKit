"""Independent exact circumcircle enumeration via Fraction linear equations."""
import random, sys
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
from math import gcd
def reference(p):
    n=len(p)
    for t in combinations(range(n),2):
        if p[t[0]]==p[t[1]]: return 'duplicate:'+','.join(map(str,t))
    def orientation(t):
        a,b,c=[p[i] for i in t];return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
    for t in combinations(range(n),3):
        if not orientation(t):return 'collinear:'+','.join(map(str,t))
    def circle(t):
        a,b,c=[p[i] for i in t]
        A,B,C,D=2*(b[0]-a[0]),2*(b[1]-a[1]),2*(c[0]-a[0]),2*(c[1]-a[1])
        E=sum(v*v for v in b)-sum(v*v for v in a);G=sum(v*v for v in c)-sum(v*v for v in a)
        x,y=F(E*D-B*G,A*D-B*C),F(A*G-E*C,A*D-B*C)
        return x,y,(x-a[0])**2+(y-a[1])**2
    def distance(i,x,y):return (x-p[i][0])**2+(y-p[i][1])**2
    for t in combinations(range(n),4):
        x,y,r=circle(t[:3])
        if distance(t[3],x,y)==r:return 'cocircular:'+','.join(map(str,t))
    triangles=[];edge={}
    for t in combinations(range(n),3):
        x,y,r=circle(t)
        if not all(distance(i,x,y)>r for i in range(n) if i not in t):continue
        t=t if orientation(t)>0 else (t[0],t[2],t[1])
        for a,b in zip(t,t[1:]+t[:1]):edge.setdefault(tuple(sorted((a,b))),[]).append(len(triangles))
        triangles.append((t,x,y,r))
    tri=';'.join(','.join(map(str,t))+'@'+','.join(f'{v.numerator}/{v.denominator}' for v in (x,y,r)) for t,x,y,r in triangles)
    es=';'.join(','.join(map(str,s))+'@'+','.join(map(str,ts)) for s,ts in sorted(edge.items()))
    hull={};du=[]
    for (a,b),ts in sorted(edge.items()):
        if len(ts)==2:du.append(f'{a},{b}@s:'+','.join(map(str,ts)));continue
        if any(orientation((a,b,q))<0 for q in range(n) if q not in (a,b)):a,b=b,a
        hull[a]=b
        dx,dy=p[b][0]-p[a][0],p[b][1]-p[a][1];g=gcd(dx,dy)
        du.append(','.join(map(str,sorted((a,b))))+f'@r:{ts[0]},{dy//g},{-dx//g}')
    a=min(hull);cur=a;h=[a]
    while hull[cur]!=a:cur=hull[cur];h.append(cur)
    return '|'.join((tri,es,','.join(map(str,h)),';'.join(du)))
def fixture():
    rng=random.Random(188);cases=[[(0,0),(3,0),(0,2),(1,1)],[(0,0),(1,0),(0,1),(1,1)],[(0,0),(0,0),(1,2)],[(0,0),(1,1),(2,2)], [(-100000,-100000),(100000,-99999),(99999,100000),(-99998,99997),(0,1)]]
    cases += [[(rng.randint(-100000,100000),rng.randint(-100000,100000)) for _ in range(rng.randint(3,12))] for _ in range(80)]
    cases += [[(rng.randint(-4,4),rng.randint(-4,4)) for _ in range(rng.randint(3,10))] for _ in range(35)]
    return ''.join(';'.join(f'{x},{y}' for x,y in p)+'\t'+reference(p)+'\n' for p in cases)
if __name__=='__main__':
    path=Path(__file__).resolve().parents[1]/'tests/fixtures/delaunay-voronoi.tsv'
    data=fixture()
    if '--write' in sys.argv:path.write_text(data)
    else:assert path.read_text()==data
    print(len(data.splitlines()),'exact geometry references')
