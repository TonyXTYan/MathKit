"""Independent NumPy/LAPACK and mpmath exact-stored-input SVD/PCA reference."""
import sys,math
from pathlib import Path
import mpmath as mp
import numpy as np
import sympy as sp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from python.svd import economy_svd,truncated_economy_svd,economy_pca
rng=np.random.default_rng(144);mp.mp.dps=120
fixtures=[];counts={'svd':0,'pca':0,'mp':0};max_sv=max_rec=max_orth=max_tail=max_cov=0.
def csv(v):return ','.join(format(float(x),'.17g') for x in np.asarray(v).ravel())
def assert_close(a,b,scale,tol=2e-11):
    a=np.asarray(a);b=np.asarray(b);assert a.shape==b.shape,(a.shape,b.shape);assert np.max(np.abs(a-b),initial=0)<=tol*scale+5e-324,(a,b,scale)
def svd(A,k,rt=1e-12,high=False):
    global max_sv,max_rec,max_orth,max_tail
    A=np.asarray(A,dtype=float);m,n=A.shape;p=min(m,n);scale=np.max(np.abs(A)) or 1.;X=A/scale
    u,vals,vt=np.linalg.svd(X,full_matrices=False)
    if high:
        # mpmath converts the stored binary64 inputs, not short decimal approximations.
        a=mp.matrix([[mp.mpf(float(v)) for v in r] for r in A]);_,vs,_=mp.svd_r(a,full_matrices=False)
        vals=np.array([float(v/mp.mpf(scale)) for v in vs]);counts['mp']+=1
    g=economy_svd(A.tolist(),rt);S=np.asarray(g['singularValues'])/scale;U=np.asarray(g['left']);V=np.asarray(g['right'])
    assert U.shape==(m,p) and V.shape==(n,p)
    err=np.max(np.abs(S-vals));max_sv=max(max_sv,err);assert err<4e-12
    threshold=rt*vals[0];amb=threshold!=0 and any(threshold/2<=v<=2*threshold for v in vals)
    rank=int(np.sum(vals>threshold))
    if not amb:assert g['rank']==rank,(A,g,vals)
    assert g['rankAmbiguous']==amb or any(abs(v-threshold/2)<4e-15 or abs(v-2*threshold)<4e-15 for v in vals)
    assert np.all(np.array(g['effectiveSingularValues'])[g['rank']:]==0)
    orth=max(np.linalg.norm(U.T@U-np.eye(p)),np.linalg.norm(V.T@V-np.eye(p)));max_orth=max(max_orth,orth);assert orth<1e-10
    retained=np.asarray(g['effectiveSingularValues'])/scale;rec=(U*retained)@V.T
    res=np.linalg.norm(X-rec);max_rec=max(max_rec,abs(res-g['residualNorm']/scale));assert abs(res-g['residualNorm']/scale)<4e-12
    t=truncated_economy_svd(A.tolist(),k,rt);used=min(k,g['rank']);tail=np.linalg.norm(vals[used:]);observed=np.linalg.norm(X-np.asarray(t['matrix'])/scale)
    max_tail=max(max_tail,abs(observed-tail));assert abs(observed-tail)<5e-12 and abs(t['residualNorm']/scale-observed)<4e-12
    assert t['componentsUsed']==used and t['energyDiscrepancy']<1e-10
    # Only compare approximation matrix where the singular gap really resolves its uniqueness.
    if used==0 or used==p or (abs(vals[used-1]-vals[used])>1e-7):
        approx=(u[:,:used]*vals[:used])@vt[:used,:]
        if not high:assert_close(np.asarray(t['matrix'])/scale,approx,1.,2e-10)
    if max(m,n)<=8:fixtures.append('|'.join(['S',str(m),str(n),csv(A),format(rt,'.17g'),str(k),str(g['rank']),str(int(g['rankAmbiguous'])),csv(vals*scale),format(tail,'.17g')]))
    counts['svd']+=1
def pca(A,k,standardize,high=False):
    global max_cov,max_tail
    A=np.asarray(A,dtype=float);m,n=A.shape;p=min(m,n)
    # Independent exact 120-digit mean, centered entries, sample std/covariance.
    ar=[[mp.mpf(float(v)) for v in r] for r in A]
    mean=[mp.fsum(r[j] for r in ar)/m for j in range(n)]
    C=[[r[j]-mean[j] for j in range(n)] for r in ar]
    sd=[mp.sqrt(mp.fsum(r[j]**2 for r in C)/(m-1)) for j in range(n)]
    constant=[v==0 for v in sd];div=[v if standardize and v else mp.mpf(1) for v in sd]
    Y=[[r[j]/div[j] for j in range(n)] for r in C];y=np.array(Y,dtype=float);scale=np.max(np.abs(y)) or 1.
    xs=y/scale;u,sv,vt=np.linalg.svd(xs,full_matrices=False);rank=int(np.sum(sv>1e-12*sv[0]));used=min(k,rank)
    cov=np.array([[float(mp.fsum(r[i]*r[j] for r in Y)/(m-1)) for j in range(n)] for i in range(n)])
    variance=(sv*scale)**2/(m-1)
    g=economy_pca(A.tolist(),k,standardize)
    assert g['rank']==rank or g['rankAmbiguous'];assert g['componentsUsed']==min(k,g['rank']);used=g['componentsUsed']
    assert g['constantColumns']==constant;assert_close(g['mean'],list(map(float,mean)),np.max(np.abs(A)) or 1.)
    assert_close(g['standardDeviation'],list(map(float,sd)),max(map(float,sd)) or 1.)
    cs=np.max(np.abs(cov)) or 1.;err=np.max(np.abs(np.asarray(g['covariance'])-cov))/cs;max_cov=max(max_cov,err);assert err<5e-12,(A,g['covariance'],cov)
    assert_close(g['explainedVariance'],variance,max(variance) or 1.)
    total=sum(variance);assert_close(g['explainedVarianceRatio'],variance/total if total else np.zeros(p),1.)
    V=np.array(g['components']);assert V.shape==(n,p);assert np.linalg.norm(V.T@V-np.eye(p))<1e-10
    scores=np.array(g['scores']).reshape(m,used);assert_close(scores/scale,xs@V[:,:used],1.)
    proj=(scores/scale)@V[:,:used].T;tail=np.linalg.norm(sv[used:]);err=abs(np.linalg.norm(xs-proj)-tail);max_tail=max(max_tail,err);assert err<5e-12
    assert abs(g['residualNorm']/scale-tail)<5e-12
    if used==0 or used==p or abs(sv[used-1]-sv[used])>1e-7:
        projection=(u[:,:used]*sv[:used])@vt[:used,:]
        recon=np.array([[float(mean[j]+mp.mpf(float(projection[i,j]))*mp.mpf(scale)*div[j]) for j in range(n)] for i in range(m)])
        assert_close(g['reconstructed'],recon,np.max(np.abs(A)) or 1.,2e-10)
    if max(m,n)<=8:fixtures.append('|'.join(['P',str(m),str(n),csv(A),str(int(standardize)),str(k),str(g['rank']),csv(mean),csv(sd),csv(constant),csv(variance),csv(cov),format(tail,'.17g'),format(scale,'.17g')]))
    counts['pca']+=1
for A in [[[0,0,0],[0,0,0]],[[1,2,3],[1,2,3]],[[2,0,0],[0,2,0]],[[1,0,0],[0,1e-12,0]],[[1,0,0],[0,2e-12,0]],[[1,0,0],[0,1e-13,0]],[[1,1,1],[1,1,1+2e-10]],[[1e100,0,0],[0,1e90,0]],[[1e-100,0,0],[0,1e-110,0]],[[1,2,3]],[[1],[2],[3]]]:
    for k in range(min(len(A),len(A[0]))+1):svd(A,k,high=True)
for m,n in [(2,5),(5,2),(4,8),(8,4),(3,7),(7,3),(16,16),(16,128),(128,16)]:
    for j,scale in enumerate([1.,1e-98,1e98]):
        A=rng.normal(size=(m,n))*scale
        if j==1:A[-1,:]=A[0,:]  # rank deficiency when tall/wide geometry permits
        svd(A,min(m,n)//2,high=max(m,n)<=8)
# Synthetic image-like 16 x 64 rank-three signals, not a real image dataset.
x=np.arange(16)[:,None];y=np.arange(64)[None,:];A=np.sin(x/4)*np.cos(y/7)+np.cos(x/5)*np.sin(y/6)+.1
svd(A,3);svd(A,1)
pca_cases=[
 [[1,2,8,0],[2,6,8,1],[3,10,8,2]],
 [[5,5,5],[5,5,5]],
 [[1e16,2,0,4],[1e16+2,6,0,1],[1e16+4,1,0,2]],
 [[1e100,2e99,0],[1.,-1e99,0],[-1e100,3e99,0]],
 [[1e-100,2e-100,0],[2e-100,5e-100,0],[3e-100,3e-100,0]],
 [[1,1,0,0],[-1,-1,0,0],[1,-1,0,0],[-1,1,0,0]]
]
for A in pca_cases:
    for mode in [False,True]:
        for k in [0,1,min(len(A),len(A[0]))]:pca(A,k,mode)
for m,n in [(3,8),(8,3),(4,7),(7,4),(16,32),(32,16)]:
    for mode in [False,True]:
        A=rng.normal(size=(m,n));A[:,0]=3
        pca(A,min(m,n)//2,mode)
# Exact rank-k Frobenius residual and transpose witness.
A=sp.Matrix([[3,0,0],[0,2,0]]);assert A*A.T==sp.diag(9,4)
assert sum(v*v for v in A-sp.Matrix([[3,0,0],[0,0,0]]))==4
C=sp.Matrix([[1,2],[0,0],[-1,-2]]);assert C.T*C/2==sp.Matrix([[1,2],[2,4]])
folder=Path(__file__).resolve().parents[1]/'tests'/'fixtures'
expected={folder/f'wide-svd-pca-depth-{i//24+1}.txt':'\n'.join(fixtures[i:i+24])+'\n' for i in range(0,len(fixtures),24)}
if '--write' in sys.argv[1:]:
    folder.mkdir(parents=True,exist_ok=True)
    for old in folder.glob('wide-svd-pca-depth-*.txt'):old.unlink()
    for path,body in expected.items():path.write_text(body)
else:
    assert set(folder.glob('wide-svd-pca-depth-*.txt'))==set(expected)
    for path,body in expected.items():
        old=path.read_text().splitlines();new=body.splitlines();assert len(old)==len(new)
        for l,r in zip(old,new):
            for a,b in zip(l.split('|'),r.split('|')):
                if a!=b:
                    u=np.array(list(map(float,a.split(','))));v=np.array(list(map(float,b.split(','))))
                    assert_close(u,v,np.max(np.abs(v)) or 1.,5e-11)
print('Independent LAPACK/120-digit mpmath/SymPy',counts,len(fixtures),'shared fixtures; max scaled singular',max_sv,'reconstruction residual correspondence',max_rec,'orthogonality',max_orth,'tail norm discrepancy',max_tail,'covariance discrepancy',max_cov)
