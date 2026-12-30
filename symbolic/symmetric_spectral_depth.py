"""Independent exact/high-precision eigen2 and LAPACK symmetric reference fixtures."""
import sys, math, random
from pathlib import Path
import mpmath as mp
import numpy as np
import sympy as sp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from python.random_matrices import real_eigen2,symmetric_eigen,spectral_projector,symmetric_resolvent
mp.mp.dps=140
rnd=random.Random(143); rng=np.random.default_rng(143)
fixtures=[];counts={'e2':0,'sym':0,'proj':0,'res':0}; max_e=max_q=max_r=0.
def csv(v):return ','.join(format(float(x),'.17g') for x in np.asarray(v).ravel())
def e2(a,expected=None):
    global max_e
    a=np.array(a,dtype=float);u,b,c,v=map(mp.mpf,a.ravel());m=(u+v)/2;delta=(u-v)**2/4+b*c
    if delta>0:kind='real';vals=[[m-mp.sqrt(delta),0],[m+mp.sqrt(delta),0]]
    elif delta<0:kind='complex';vals=[[m,-mp.sqrt(-delta)],[m,mp.sqrt(-delta)]]
    else:kind='scalar' if b==c==0 else 'defective';vals=[[m,0],[m,0]]
    g=real_eigen2(a.tolist())
    if expected=='unresolved':assert g['kind']==expected,(a,g,kind);vals=[];kind=expected
    else:
        assert g['kind']==kind,(a,g,kind)
        expected_vals=np.array(vals,dtype=float);diff=np.max(np.abs(np.array(g['values'])-expected_vals))/(np.max(np.abs(a)) or 1);assert diff<=3e-13,(a,g,vals)
        # The complex real center should retain the original stored trace, not scaled subtraction.
        if kind=='complex' and float(m)!=0:assert abs(g['values'][0][0]-float(m))<=2e-15*abs(float(m))
        max_e=max(max_e,diff)
    fixtures.append('|'.join(['E',csv(a),kind,csv(vals)]));counts['e2']+=1
for a in [[[0,0],[0,0]],[[2,0],[0,2]],[[1,1],[0,1]],[[1,1],[-1,-1]],[[1,2],[-2,1]],[[0,1],[-1,0]],[[1,2],[2,1]],[[1,1],[1,1]],[[16777216,1],[1,-16777216]],[[1e100,0],[0,1]],[[1e-100,0],[0,-1e-100]],[[5e99,9e99],[-1e100, -math.nextafter(5e99,0.)]]]:e2(a)
for _ in range(120):e2([[rnd.randrange(-30,31) for _ in range(2)] for _ in range(2)])
# Deliberately cancelled discriminant/determinant outside exact-small-integer branch.
for scale in [1e-100,1e99]:
    e2([[scale,scale],[-scale,-scale]],'unresolved');e2([[scale,scale],[scale,scale]],'unresolved')
    e2([[scale,2*scale],[-2*scale,scale]])
    e2([[scale,scale],[scale,-scale]])
# Exact symbolic characteristic polynomial and projectors/resolve examples.
for M in [sp.Matrix([[1,1],[-1,-1]]),sp.Matrix([[1,2],[-2,1]]),sp.Matrix([[2,1],[1,2]])]:
    l=sp.symbols('l');assert M.charpoly(l).as_expr().expand()==(l*l-M.trace()*l+M.det()).expand()
M=sp.Matrix([[2,1],[1,2]]);P=(3*sp.eye(2)-M)/2;assert P*P==P and M*P==P and M.inv()*M==sp.eye(2)
def sym(A,lo=None,hi=None,shift=None):
    global max_q,max_r
    A=np.array(A,dtype=float);n=len(A);scale=np.max(np.abs(A)) or 1.;S=A/scale
    vals,Q=np.linalg.eigh(S);g=symmetric_eigen(A.tolist());G=np.array(g['vectors']);gl=np.array(g['values'])/scale
    assert np.max(np.abs(vals-gl))<=3e-13
    err=np.linalg.norm(S@G-G*gl);orth=np.linalg.norm(G.T@G-np.eye(n));assert max(err,orth)<4e-13
    max_q=max(max_q,err,orth)
    if n<=6:fixtures.append('|'.join(['S',str(n),csv(A),csv(vals*scale)]))
    counts['sym']+=1
    if lo is not None:
        ids=np.where((vals>lo/scale)&(vals<hi/scale))[0];P=Q[:,ids]@Q[:,ids].T
        p=spectral_projector(A.tolist(),lo,hi);pp=np.array(p['projector']);assert p['rank']==len(ids) and np.linalg.norm(pp-P)<3e-12
        assert np.linalg.norm(pp@pp-pp)<3e-12 and np.linalg.norm(S@pp-pp@S)<3e-12
        if n<=6:fixtures.append('|'.join(['P',str(n),csv(A),csv([lo,hi]),str(len(ids)),csv(P)]))
        counts['proj']+=1
    if shift is not None:
        R=np.linalg.inv(S-(shift/scale)*np.eye(n))/scale;g=symmetric_resolvent(A.tolist(),shift);rr=np.array(g['matrix']);err=np.linalg.norm((S-shift/scale*np.eye(n))@(rr*scale)-np.eye(n))
        assert np.linalg.norm((rr-R)*scale)<3e-11 and err<1e-10
        max_r=max(max_r,err)
        if n<=6:fixtures.append('|'.join(['R',str(n),csv(A),csv([shift]),csv(R)]))
        counts['res']+=1
for scale in [1.,1e98,1e-98]:
    sym(np.zeros((2,2)), -2*scale,2*scale,3*scale if scale==1. else None) if scale==1. else None
    sym(np.diag([1.,1.,4.])*scale,0,2*scale,-scale)
    sym(np.array([[2,1],[1,2]])*scale,0,2*scale,-scale)
    sym(np.array([[1.,0],[0,1e-90]])*scale, None,None,-scale)
for n in [1,2,3,4,6,10,16,32]:
    for rep in range(4):
        # Build explicit separated repeated eigenspaces for stable projector comparison.
        Q,_=np.linalg.qr(rng.normal(size=(n,n)));ev=np.array([(-2 if i<n//2 else 2) if rep%2 else i+1 for i in range(n)])
        S=(Q*ev)@Q.T;S=(S+S.T)/2;scale=[1.,1e-98,1e98,1.][rep]
        # Sparse roundoff-scale components are valid except exact zeros; dynamic guards respected.
        sym(S*scale,(-3 if rep%2 else .5)*scale,(0 if rep%2 else n+.5)*scale,(-3 if rep%2 else -1)*scale)
for i in range(15):
    a=rng.normal(size=(4,4));a=(a+a.T)/2;sym(a)
# Ensure each fixture file is bounded for easy review and transport.
folder=Path(__file__).resolve().parents[1]/'tests'/'fixtures'
expected={folder/f'symmetric-spectral-depth-{i//40+1}.txt':'\n'.join(fixtures[i:i+40])+'\n' for i in range(0,len(fixtures),40)}
if '--write' in sys.argv[1:]:
    for old in folder.glob('symmetric-spectral-depth-*.txt'):old.unlink()
    for p,body in expected.items():p.write_text(body)
else:
    assert set(folder.glob('symmetric-spectral-depth-*.txt'))==set(expected)
    # Validate committed fixture semantics without requiring LAPACK bitwise
    # equality across machines; default never writes.
    for p,body in expected.items():
        stored=p.read_text().splitlines();fresh=body.splitlines();assert len(stored)==len(fresh)
        for previous,current in zip(stored,fresh):
            old,new=previous.split('|'),current.split('|');assert len(old)==len(new) and old[0]==new[0]
            for x,y in zip(old[1:],new[1:]):
                if x==y:continue
                u=np.array(list(map(float,x.split(','))));v=np.array(list(map(float,y.split(','))))
                assert len(u)==len(v) and np.max(np.abs(u-v))<=5e-12*(np.max(np.abs(v)) or 1.),(p,x,y)
gapA=[[1.,2e-15],[2e-15,1.+1e-13]]
a,b,c,d=map(mp.mpf,[gapA[0][0],gapA[0][1],gapA[1][0],gapA[1][1]])
r=mp.sqrt(((a-d)/2)**2+b*c);off=-b/(2*r)
assert abs(off)>mp.mpf('.019')
try:spectral_projector(gapA,.5,(gapA[0][0]+gapA[1][1])/2)
except ValueError as ex:assert 'subspace' in str(ex)
else:raise AssertionError('sensitive split projector accepted')
cluster=spectral_projector([[1,2e-15,0],[2e-15,1+1e-13,0],[0,0,3]],.5,1.5)
assert cluster['rank']==2 and np.max(np.abs(np.asarray(cluster['projector'])-np.diag([1,1,0])))<2e-15
print('Sensitive split projector refused; exact offdiagonal',mp.nstr(off,20),'full cluster accepted')
print('Independent mpmath(140 digits)/NumPy eigh/inverse',counts,'3 exact SymPy characteristic examples + projector/inverse;',len(fixtures),'fixtures; max scaled eigen2 error',max_e,'max eigensubspace residual/orthogonality',max_q,'max resolvent residual',max_r)
