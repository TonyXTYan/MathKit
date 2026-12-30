"""Independent finite metric graph, exact rational and SymPy matrix references."""
import pathlib,sys,itertools,random
from fractions import Fraction as F
import sympy as s
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
from python.finite_metric_measure import *
rng=random.Random(20261230)
rows=[]
def add(op,args,expected,actual):
    assert expected==actual,(op,args,expected,actual)
    rows.append((op,args,expected))
def metric_reference(n,d):
    M=s.Matrix(n,n,d)
    diag=[i for i in range(n) if M[i,i]!=0]
    if diag:return [1,diag[0],diag[0],-1]
    for i,j in itertools.combinations(range(n),2):
        if not M[i,j] or not M[j,i]:return [2,i,j,-1]
        if M[i,j]!=M[j,i]:return [3,i,j,-1]
    # Exhaustive matrix min-plus certificate, report lexicographically first witness.
    for i,j,k in itertools.product(range(n),repeat=3):
        if M[i,k]>M[i,j]+M[j,k]:return [4,i,j,k]
    return [0,-1,-1,-1]
def flatten_contract(r):
    return [int(r['valid']),r['fixed'] if r['valid'] else -1,len(r['witness']),*r['witness'],len(r['orbit']),*r['orbit'],*r['distances']]
def flatten_integral(r):
    out=[r['mass'],r['integral'],r['l1'],len(r['levels'])]
    for l in r['levels']:out.extend([l['value'],l['mass'],len(l['indices']),*l['indices']])
    return out
def flatten_deviation(r):
    return [r['badMass'],r['l1'],r['essentialMax'],r['pointwiseMax'],*r['bad']]
def flatten_product(r):
    return [r['direct'],r['rowTotal'],r['colTotal'],*r['rows'],*r['columns']]
metrics=[]
for n in (1,2,3,4,6,9,17):
    pts=sorted(rng.sample(range(1000),n));d=[abs(x-y) for x in pts for y in pts]
    metrics.append((n,d))
for n in (2,3,6,12,20):
    d=[0 if i==j else 2**max(i,j) for i in range(n) for j in range(n)]
    metrics.append((n,d))
for n,d in metrics:
    add('metric',[n,*d],metric_reference(n,d),finite_metric_check(n,d))
    M=s.Matrix(n,n,d)
    for center,num,den,closed in [(0,0,1,False),(n-1,0,1,True),(n//2,1,2,True),(0,100,1,False),(n-1,1_000_000,999_999,True)]:
        expected=[j for j in range(n) if (F(int(M[center,j]))<=F(num,den) if closed else F(int(M[center,j]))<F(num,den))]
        add('ball',[n,center,num,den,int(closed),*d],expected,finite_metric_ball(n,d,center,num,den,closed))
    for f,start,num,den in [([0]*n,n-1,0,1),(list(range(n)),0,1,2),([max(0,i-1) for i in range(n)],n-1,1,2),(list(reversed(range(n))),0,999999,1000000)]:
        bad=next(((i,j) for i,j in itertools.product(range(n),repeat=2) if F(int(M[f[i],f[j]]))>F(num,den)*int(M[i,j])),None)
        if bad is not None:expected=[0,-1,2,*bad,0]
        else:
            fixed=[i for i in range(n) if f[i]==i]
            assert len(fixed)==1
            # Independent exhaustive function graph: first occurrence of fixed node.
            chain=[start]
            while chain[-1]!=fixed[0]:
                nxt=f[chain[-1]];assert nxt not in chain;chain.append(nxt)
            assert len(chain)<=n
            ds=[int(M[j,fixed[0]]) for j in chain]
            assert all(den*ds[k+1]<=num*ds[k] for k in range(len(ds)-1))
            assert all((den-num)*ds[k]<=den*int(M[chain[k],f[chain[k]]]) for k in range(len(ds)))
            expected=[1,fixed[0],0,len(chain),*chain,*ds]
        add('contract',[n,start,num,den,*d,*f],expected,flatten_contract(finite_metric_contraction(n,d,f,start,num,den)))
    seq=[rng.randrange(n) for _ in range(12)]
    for num,den in [(1,1),(100,2),(1_000_000,1)]:
        diam=[max(int(M[i,j]) for i,j in itertools.product(seq[k:],repeat=2)) for k in range(len(seq))]
        first=next(k for k,z in enumerate(diam) if F(z)<F(num,den))
        r=finite_metric_cauchy_tail(n,d,seq,num,den)
        add('cauchy',[n,num,den,len(seq),*d,*seq],[first,*diam],[r['first'],*r['diameters']])
# Max bounded metric size, independent known line metric.
n=64;d=[abs(i-j)*10000 for i in range(n) for j in range(n)]
add('metric',[n,*d],[0,-1,-1,-1],finite_metric_check(n,d))
# Explicit malformed mathematical metrics (shape/domain rejection is tested in ports).
for d in ([1,1,1,0],[0,0,1,0],[0,1,2,0],[0,1,4,1,0,1,4,1,0]):
    n=int(len(d)**.5);add('metric',[n,*d],metric_reference(n,d),finite_metric_check(n,d))
# Integer extremes and zero-weight/zero-subset cases.
for n in (1,2,4,8,16,64):
    for _ in range(10):
        w=[rng.choice([0,1,7,1000000]) for _ in range(n)]
        v=[rng.choice([-1000000,-3,0,4,1000000]) for _ in range(n)]
        selected=rng.sample(range(n),rng.randrange(n+1))
        measure=sum(w[j] for j in selected)
        a=s.Matrix([w[j] for j in selected]);b=s.Matrix([v[j] for j in selected])
        integ=int(a.dot(b)) if selected else 0
        l1=sum(w[j]*abs(v[j]) for j in selected)
        levels=[]
        for val in sorted({v[j] for j in selected}):
            ix=sorted(j for j in selected if v[j]==val);levels.extend([val,sum(w[j] for j in ix),len(ix),*ix])
        want=[measure,integ,l1,len({v[j] for j in selected}),*levels]
        add('integral',[n,len(selected),*w,*v,*selected],want,flatten_integral(finite_atomic_integral(w,v,selected)))
        add('measure',[n,*w,*selected],[measure],[finite_atomic_measure(w,selected)])
        ref=[rng.choice([-1000000,-1,0,1,1000000]) for _ in range(n)];num,den=rng.choice([(1,1),(3,2),(1000000,1),(1,1000000)])
        diffs=[abs(x-y) for x,y in zip(v,ref)];bad=[j for j,t in enumerate(diffs) if F(t)>=F(num,den)]
        want=[sum(w[j] for j in bad),int(s.Matrix(w).dot(s.Matrix(diffs))),max([t for j,t in enumerate(diffs) if w[j]>0],default=0),max(diffs),*bad]
        add('deviation',[n,num,den,*w,*ref,*v],want,flatten_deviation(finite_atomic_deviation(w,ref,v,num,den)))
        # finite exact Markov bound for bad event (not stochastic sampling).
        assert den*want[1]>=num*want[0]
# Maximum signed magnitude accumulation and all-null measure.
n=64
for w,v in (([1000000]*n,[-1000000]*n),([0]*n,[1000000]*n)):
    selected=list(reversed(range(n)))
    mass=sum(w);integ=int(s.Matrix(w).dot(s.Matrix(v)));want=[mass,integ,abs(integ),1,v[0],mass,n,*range(n)]
    add('integral',[n,n,*w,*v,*selected],want,flatten_integral(finite_atomic_integral(w,v,selected)))
for n,m in ((1,1),(2,3),(3,2),(6,7),(32,32)):
    for _ in range(4):
        a=[rng.choice([0,1,7,1000]) for _ in range(n)];b=[rng.choice([0,2,8,1000]) for _ in range(m)]
        v=[rng.choice([-1000000,-2,0,1,1000000]) for _ in range(n*m)]
        if n==32 and _==0:a=[1000]*n;b=[1000]*m;v=[1000000]*(n*m)
        A=s.Matrix(a);B=s.Matrix(b);V=s.Matrix(n,m,v);rows_=list(V*B);cols_=list(A.T*V);total=int((A.T*V*B)[0])
        expected=[total,total,total,*map(int,rows_),*map(int,cols_)]
        add('product',[n,m,*a,*b,*v],expected,flatten_product(finite_atomic_product_integral(a,b,v)))
for m in (1,4,20,128):
    for threshold in (1,2,1000000000000001):
        v=[rng.choice([0,1,2,1000000000000000]) for _ in range(m)]
        first=next((i for i in range(m) if all(x<threshold for x in v[i:])),m)
        add('tail',[threshold,*v],[first],[finite_observed_tail_below(v,threshold)])
path=pathlib.Path(__file__).resolve().parents[1]/'tests/analysis/finite-metric-measure-fixtures.tsv'
content=''.join(op+'\t'+','.join(map(str,args))+'\t'+','.join(map(str,want))+'\n' for op,args,want in rows)
if '--write' in sys.argv:path.write_text(content)
else:assert path.read_text()==content
print(f'{len(rows)} independent exact finite metric/measure fixtures')
