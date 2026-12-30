"""Independent NumPy/SciPy/mpmath/SymPy dense factors, solve and stress oracle."""
import sys,math,random
from pathlib import Path
import numpy as np
import scipy.linalg as sla
import mpmath as mp
import sympy as sp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from python.pivoted_factorizations import pivoted_lu,pivoted_qr,solve_pivoted_lu,least_squares_qr
EPS=float(np.finfo(float).eps)
def rank_info(diag,threshold):
    rank=0;ambiguous=False;stopped=False
    for d in np.abs(diag):
        ambiguous |= threshold>0 and threshold/2<=d<=2*threshold
        if d>threshold:
            if stopped:ambiguous=True
            else:rank+=1
        else:stopped=True
    return rank,bool(ambiguous)
def serialize(a):return ','.join(str(float(x)) for x in np.asarray(a).flat)
def qr_check(A,tol):
    scale=np.max(abs(A)) or 1.;S=A/scale;f=pivoted_qr(A.tolist(),tol)
    Q,R=np.asarray(f['Q']),np.asarray(f['R']);perm=f['permutation'];m,n=A.shape
    assert sorted(perm)==list(range(n)) and Q.shape==(m,min(m,n)) and R.shape==(min(m,n),n)
    err=np.linalg.norm(S[:,perm]-Q@R)/max(np.linalg.norm(S),1.)
    ort=np.linalg.norm(Q.T@Q-np.eye(min(m,n)))
    assert err<2e-12 and ort<2e-12
    # Independent replay of the actual pivot and reflector trace, including
    # the pivot column annihilation that the implementation writes exactly zero.
    W=S.copy();order=list(range(n))
    for k,(pivot,u) in enumerate(zip(f['pivots'],f['reflectors'])):
        trailing=np.linalg.norm(W[k:,k:],axis=0)
        assert max(trailing)-trailing[pivot-k]<=2e-12*max(1.,max(trailing))
        W[:,[k,pivot]]=W[:,[pivot,k]];order[k],order[pivot]=order[pivot],order[k]
        if u:
            v=np.asarray(u);assert abs(np.linalg.norm(v)-1)<2e-12
            W[k:,k:]-=2*np.outer(v,v@W[k:,k:])
    assert order==perm and np.linalg.norm(W-np.vstack((R,np.zeros((m-min(m,n),n)))))<2e-12*max(1.,np.linalg.norm(S))
    # Independent LAPACK column pivoting; compare numerical rank only when unambiguous.
    _,Rref,_=sla.qr(S,mode='economic',pivoting=True)
    rr,amb=rank_info(np.diag(Rref),tol*np.linalg.norm(S));assert rr==f['rank'] or amb or f['ambiguous'],(A,rr,f)
    return f,err,ort
def lu_check(A,tol):
    scale=np.max(abs(A)) or 1.;S=A/scale;f=pivoted_lu(A.tolist(),tol);L,U=np.asarray(f['L']),np.asarray(f['U']);n=len(A)
    assert sorted(f['permutation'])==list(range(n)) and np.allclose(np.tril(L),L) and np.allclose(np.triu(U),U)
    err=np.linalg.norm(S[f['permutation'],:]-L@U)/max(np.linalg.norm(S),1.)
    assert err<2e-12
    order=list(range(n));parity=1
    for k,pivot in enumerate(f['pivots']):
        if k!=pivot:order[k],order[pivot]=order[pivot],order[k];parity=-parity
    assert order==f['permutation'] and parity==f['parity']
    p,l,u=sla.lu(S);assert np.linalg.norm(S-p@l@u)<2e-12*max(1,np.linalg.norm(S))
    assert abs(np.linalg.det(S)-f['parity']*np.prod(np.diag(U)))<2e-11*max(1,abs(np.linalg.det(S)))
    return f,err
def high_precision(A,b,kind):
    mp.mp.dps=100
    aa=mp.matrix([[mp.mpf(float(x)) for x in row] for row in A]);bb=mp.matrix([mp.mpf(float(x)) for x in b])
    sa=max(abs(v) for v in aa) or mp.mpf(1);sb=max(abs(v) for v in bb) or mp.mpf(1)
    aa=aa/sa;bb=bb/sb
    if kind=='ls' and aa.rows>aa.cols:x=mp.qr_solve(aa,bb)[0]
    else:x=mp.lu_solve(aa,bb)
    return np.array([float(v*sb/sa) for v in x])
def solve_check(A,b,tol,kind,high=False):
    f=(least_squares_qr if kind=='ls' else solve_pivoted_lu)(A.tolist(),b.tolist(),tol)
    s=np.max(abs(A)) or 1.;bs=np.max(abs(b)) or 1.;S=A/s;B=b/bs
    ref=high_precision(A,b,kind) if high else (np.linalg.lstsq(S,B,rcond=None)[0] if kind=='ls' else np.linalg.solve(S,B))*(bs/s)
    x=np.asarray(f['coefficients']);cond=np.linalg.cond(S)
    tolx=max(2e-11,128*EPS*cond)
    # Normalise by coefficient scale, not raw enormous squares.
    xs=x/(bs/s);refscaled=ref/(bs/s)
    e=np.linalg.norm(xs-refscaled)/max(np.linalg.norm(refscaled),1.)
    assert e<=tolx,(kind,e,tolx,A,b,x,ref)
    r=B-S@xs;den=np.linalg.norm(S)*np.linalg.norm(xs)+np.linalg.norm(B)
    berr=np.linalg.norm(r)/den if den else 0.
    assert abs(f['normalizedResidual']-berr)<=2e-12
    assert np.linalg.norm(np.asarray(f['residual'])/bs-r)<=2e-12*max(1.,np.linalg.norm(S)*np.linalg.norm(xs))
    if kind=='ls':assert np.linalg.norm(S.T@r)<=256*EPS*max(1.,np.linalg.norm(S)*den),(A.shape,np.linalg.cond(S),np.linalg.norm(S.T@r),np.linalg.norm(r),np.linalg.norm(xs),np.linalg.norm(B),f['normalizedResidual'])
    else:assert berr<=2e-12
    return f,ref,tolx,e
def main():
    rng=np.random.default_rng(142);lines=[];nq=nl=ns=hp=exact=0;maxf=maxo=maxs=0.
    base=[np.zeros((3,2)),np.eye(3),np.array([[0.,2.],[1.,3.]]),np.array([[1.,2.,3.],[2.,4.,6.]]),np.array([[1.,1.],[2.,2.],[3.,3.]]),np.array([[0.,1.],[0.,2.]]),np.array([[1.,0.],[0.,0.]]),np.array([[0.,0.,0.],[0.,0.,0.]])]
    base += [rng.normal(size=(m,n)) for m,n in [(1,1),(1,5),(5,1),(3,3),(8,4),(4,8),(12,12),(16,8),(8,16)] for _ in range(4)]
    base += [sla.hilbert(5),sla.hilbert(8),np.vander(np.linspace(-1,1,7),6,increasing=True)]
    for j,A0 in enumerate(base):
        for scale in (1.,1e-100,1e100):
            # Limit actual magnitude and preserve scale stress.
            A=A0/max(1.,np.max(abs(A0)))*scale;tol=max(A.shape)*EPS
            f,e,o=qr_check(A,tol);nq+=1;maxf=max(maxf,e);maxo=max(maxo,o)
            if j<8 or scale==1.:
                lines.append('|'.join(['q',str(A.shape[0]),str(A.shape[1]),str(tol),serialize(A),str(f['rank']),str(int(f['ambiguous']))]))
            if A.shape[0]==A.shape[1]:
                g,e=lu_check(A,tol);nl+=1;maxf=max(maxf,e)
                if j<8 or scale==1.:lines.append('|'.join(['u',str(len(A)),str(len(A)),str(tol),serialize(A),str(int(g['fullRank'])),str(int(g['ambiguous']))]))
            if A.shape[0]>=A.shape[1] and f['rank']==A.shape[1] and not f['ambiguous']:
                b=rng.normal(size=A.shape[0]);b=b/max(1.,np.max(abs(b)))*scale
                for kind in (['ls','lu'] if A.shape[0]==A.shape[1] and g['fullRank'] else ['ls']):
                    high=(len(A)<=8 and (j<8 or j>=len(base)-3))
                    z,ref,tolx,e=solve_check(A,b,tol,kind,high);ns+=1;hp+=high;maxs=max(maxs,e)
                    if scale==1. or j<8 or j>=len(base)-3:
                        lines.append('|'.join(['s',str(A.shape[0]),str(A.shape[1]),str(tol),serialize(A),serialize(b),kind,serialize(ref),str(tolx)]))
    # Fixed-rank threshold examples deliberately separated from roundoff boundaries.
    for d in (0.,2e-9,1e-8,4e-8):
        A=np.diag([1.,d]);tol=1e-8
        f,e,o=qr_check(A,tol);g,el=lu_check(A,tol);nq+=1;nl+=1
        lines += ['|'.join(['q','2','2',str(tol),serialize(A),str(f['rank']),str(int(f['ambiguous']))]),'|'.join(['u','2','2',str(tol),serialize(A),str(int(g['fullRank'])),str(int(g['ambiguous']))])]
    # Exact independent integer square solution and least squares references.
    for A,b in [(np.array([[0.,2.],[1.,3.]]),np.array([4.,7.])),(np.array([[1.,0.],[1.,1.],[1.,2.]]),np.array([1.,2.,4.])),(np.array([[1.,1.],[0.,1.]]),np.array([1.,1.]))]:
        M=sp.Matrix(A.astype(int).tolist());v=sp.Matrix(b.astype(int).tolist());ref=np.asarray(list(map(float,M.inv()*v if M.rows==M.cols else M.solve_least_squares(v))))
        kind='lu' if M.rows==M.cols else 'ls';z=(solve_pivoted_lu if kind=='lu' else least_squares_qr)(A.tolist(),b.tolist());assert np.max(abs(np.asarray(z['coefficients'])-ref))<1e-12
        exact+=1;lines.append('|'.join(['s',str(A.shape[0]),str(A.shape[1]),str(max(A.shape)*EPS),serialize(A),serialize(b),kind,serialize(ref),'2e-11']))
    # Full dimension cap, deterministic and no giant shared fixture.
    A=np.eye(128)+np.diag(np.full(127,.125),1)+np.diag(np.full(127,-.125),-1);b=np.linspace(-1,1,128);tol=128*EPS
    qr_check(A,tol);lu_check(A,tol);solve_check(A,b,tol,'ls');solve_check(A,b,tol,'lu');nq+=1;nl+=1;ns+=2
    # Exact cancellation adversary: x=1/2; relative precision is unresolved.
    b=[1e100,1.,1.,-1e100];A=[[1.]]*4
    assert sum(sp.Rational(x) for x in b)/4==sp.Rational(1,2)
    try:least_squares_qr(A,b);raise AssertionError('unresolved projected RHS accepted')
    except ValueError as e:assert 'projected RHS' in str(e)
    # Wilkinson matrix growth: retain exact factors, refuse inadequate direct solve.
    for n in (16,32,64):
        A=np.array([[1. if j==n-1 or i==j else -1. if i>j else 0. for j in range(n)] for i in range(n)])
        b=A@np.ones(n);f=pivoted_lu(A.tolist());assert f['growthFactor']==2**(n-1)
        if n==16:assert np.linalg.norm(np.asarray(solve_pivoted_lu(A.tolist(),b.tolist())['coefficients'])-1)<1e-8
        else:
            try:solve_pivoted_lu(A.tolist(),b.tolist());raise AssertionError('poor LU backward error accepted')
            except ValueError as e:assert 'backward error' in str(e)
    print(f'Independent NumPy {np.__version__}/SciPy QR+LU: {nq} QR, {nl} LU, {ns} solves ({hp} 100-digit references), {exact} exact SymPy examples; {len(lines)} portable fixtures; max scaled factor {maxf:.4g}, Q orthogonality {maxo:.4g}, coefficient reference discrepancy {maxs:.4g}; cancellation and Wilkinson growth rejected')
    if '--write' in sys.argv:
        path=Path('tests/fixtures')
        for f in path.glob('pivoted-factorizations-*'):f.unlink()
        batch=[];size=0;i=1
        for line in lines:
            if batch and size+len(line)>30000:
                (path/f'pivoted-factorizations-{i}.txt').write_text('\n'.join(batch)+'\n');i+=1;batch=[];size=0
            batch.append(line);size+=len(line)+1
        if batch:(path/f'pivoted-factorizations-{i}.txt').write_text('\n'.join(batch)+'\n')
if __name__=='__main__':main()
