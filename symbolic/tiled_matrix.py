"""Independent exact stored binary product/Fraction reduction and prefix oracle."""
import argparse,math,pathlib,random,sys
from fractions import Fraction as F
import numpy as np
import sympy as sp
ROOT=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from python.tiled_matrix import tiled_matmul,deterministic_reduction,deterministic_scan
def fmt(xs):return ','.join(map(str,xs))
def exact_matmul(a,b,m,k,n):
    return [float(sum((F(a[i*k+h])*F(b[h*n+j]) for h in range(k)),F(0))) for i in range(m) for j in range(n)]
def reduce_tree(x):
    if len(x)==1:return x[0]
    h=len(x)//2;return reduce_tree(x[:h])+reduce_tree(x[h:])
def prefix_tree(x,carry=0.):
    if len(x)==1:return [carry+x[0]]
    h=len(x)//2;return prefix_tree(x[:h],carry)+prefix_tree(x[h:],carry+reduce_tree(x[:h]))
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--write',action='store_true');args=ap.parse_args();rng=random.Random(150)
    rows=[];mc=pc=rc=0;worst=0;ulp=0;rec=0
    cases=[(1,3,1,2,[1e100,1.,-1e100],[1.,1.,1.]),
           (1,5,1,3,[1e100,1e50,1.,-1e100,-1e50],[1.]*5),
           (1,3,1,1,[2.**450,1.,-2.**450],[2.**450,1.,2.**450]),
           (1,2,1,2,[1.0000000000000002,-1.],[1.0000000000000002,1.0000000000000004]),
           (1,1,1,4,[2.**-450],[2.**-450]),(1,1,1,64,[2.**450],[2.**450]),
           (2,3,2,1,[0.,0.,0.,1.,2.,3.],[1.,2.,3.,4.,5.,6.])]
    # Exact-cancellation and exponent extremes, rectangular/tile tails.
    for i in range(70):
        m,k,n=rng.randint(1,7),rng.randint(1,11),rng.randint(1,9);tile=rng.choice([1,3,5,7,16,32,64])
        if i%3==0:
            a=[rng.choice([-1.,1.])*2.**rng.randint(-450,450) if rng.random()>.2 else 0. for _ in range(m*k)]
            b=[rng.choice([-1.,1.])*2.**rng.randint(-450,450) if rng.random()>.2 else 0. for _ in range(k*n)]
        else:
            a=[rng.uniform(-2,2) for _ in range(m*k)];b=[rng.uniform(-2,2) for _ in range(k*n)]
        cases.append((m,k,n,tile,a,b))
    for m,k,n,tile,a,b in cases:
        ref=exact_matmul(a,b,m,k,n);r=tiled_matmul(a,b,m,k,n,tile)
        for x,y in zip(r['values'],ref):
            err=abs(x-y)/max(1e-300,abs(y));worst=max(worst,err);assert err<2e-13,(a,b,x,y,err)
        # Independent dense BLAS only ordinary bounded values; exact Fraction
        # is authoritative for cancellation or huge exponent range.
        if max(map(abs,a+b))<3 and min(map(abs,a+b))>1e-10:
            npref=(np.array(a).reshape(m,k)@np.array(b).reshape(k,n)).ravel()
            assert np.max(np.abs(npref-np.array(ref)))<2e-13
        for t in (1,3,7,32,64):
            rr=tiled_matmul(a,b,m,k,n,t);assert rr['values']==r['values'] and rr['recovered']==r['recovered']
        rec+=r['recovered'];mc+=len(ref)
        rows.append('|'.join(['M',fmt([m,k,n,tile]),fmt(a),fmt(b),fmt(ref)]))
    vectors=[[1e100,1.,-1e100,1.],[1e100,1e50,1.,-1e100,-1e50],[2.**450,2.**-450,-2.**450],[1.],[0.,0.,0.]]
    for i in range(50):
        vectors.append([rng.choice([-1.,1.])*2.**rng.randint(-450,450) if rng.random()>.15 else 0. for _ in range(rng.randint(1,64))])
    for x in vectors:
        e=F(0);seq=0.;prefix=[]
        for v in x:e+=F(v);seq+=v;prefix.append(float(e))
        length=2**(len(x)-1).bit_length();pad=x+[0.]*(length-len(x));tr=reduce_tree(pad);ts=prefix_tree(pad)[:len(x)]
        red=deterministic_reduction(x);scan=deterministic_scan(x)
        assert red['sequential']==seq and red['tree']==tr and scan['tree']==ts
        for a,b in zip(scan['accurate'],prefix):
            if a!=b:
                err=abs(a-b)/math.ulp(b);ulp=max(ulp,err);assert err<=1,(a,b,err)
        assert abs(red['accurate']-prefix[-1])<=math.ulp(prefix[-1])
        assert red['treeAdds']==length-1 and scan['treeAdds']==2*(length-1)+len(x)
        rows.append('|'.join(['R',fmt(x),fmt([seq,tr,prefix[-1]]),str(length-1)]))
        rows.append('|'.join(['S',fmt(x),fmt(ts),fmt(prefix),str(2*(length-1)+len(x))]));pc+=len(x);rc+=1
    A=sp.Matrix([[1,2,3],[4,5,6]]);B=sp.Matrix([[1,2],[3,4],[5,6]]);assert list(A*B)==[22,28,49,64]
    chunks=[];part=''
    for row in rows:
        line=row+'\n'
        if part and len((part+line).encode())>40000:chunks.append(part);part=''
        part+=line
    if part:chunks.append(part)
    paths=[ROOT/f'tests/fixtures-tiled-matrix-{i+1}.txt' for i in range(len(chunks))]
    if args.write:
        for p,content in zip(paths,chunks):p.write_text(content)
    else:
        assert sorted((ROOT/'tests').glob('fixtures-tiled-matrix-*.txt'))==paths
        for p,content in zip(paths,chunks):assert p.read_text()==content
    print(f'{len(cases)} exact stored matrix cases, {mc} cells, {rec} recoveries, worst relative {worst:.3g}; {rc} exact reduction/scan cases, {pc} prefix values, worst {ulp:.3g} ULP; tile-order bit parity; independent NumPy/SymPy')
if __name__=='__main__':main()
