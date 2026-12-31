"""Independent exact stored residual, mpmath real systems, SciPy sparse GMRES."""
import argparse,math,pathlib,random,sys
from fractions import Fraction as F
import mpmath as mp
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import gmres
ROOT=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from python.csr_iterative import csr_gmres,csr_stationary,csr_matvec_real
mp.mp.dps=100
def csr(a):
    rows,cols=len(a),len(a[0]);ptr=[0];cc=[];vv=[]
    for row in a:
        for j,x in enumerate(row):
            if x!=0:cc.append(j);vv.append(float(x))
        ptr.append(len(vv))
    return dict(rows=rows,cols=cols,rowPtr=ptr,columns=cc,values=vv)
def exact_residual(a,b,x):
    return [float(F(bb)-sum((F(v)*F(t) for v,t in zip(row,x)),F(0))) for row,bb in zip(a,b)]
def fmt(xs):return ','.join(map(str,xs))
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--write',action='store_true');args=ap.parse_args();rng=random.Random(149)
    rows=[];refcount=0;exactcount=0;worst=0.;worstx=0.;maxorth=0.
    def case(kind,a,b,restart,mi,tol,pre,expect=True):
        nonlocal refcount,exactcount,worst,worstx,maxorth
        m=csr(a);r=csr_gmres(m,b,restart,mi,tol,pre) if kind=='G' else csr_stationary(m,b,pre,mi,tol)
        er=exact_residual(a,b,r['solution'])
        assert all(abs(u-v)<=2e-15*max(1e-290,abs(v)) for u,v in zip(r['residualVector'],er)),(a,b,r,er)
        exactcount+=len(er);rn=math.hypot(*er);got=r['trace'][-1]['residual'];worst=max(worst,abs(rn-got)/max(1e-290,rn))
        assert abs(rn-got)<=3e-15*max(1e-290,rn)
        if expect:
            assert r['status']=='converged',(kind,a,b,pre,r['status'],r['trace'][-1])
            assert rn<=tol*math.hypot(*b)*(1+1e-14)
            scale=max(abs(v) for row in a for v in row)
            ma=mp.matrix([[mp.mpf(v)/mp.mpf(scale) for v in row] for row in a]);mb=mp.matrix([mp.mpf(v)/mp.mpf(scale) for v in b])
            sol=mp.lu_solve(ma,mb);ref=list(map(float,sol));refcount+=1
            err=np.linalg.norm(np.array(r['solution'])-ref)/max(1e-290,np.linalg.norm(ref));worstx=max(worstx,err);assert err<2e-6,(a,b,err)
            if kind=='G':
                # Independent SciPy algorithm on scaled dense data, CSR runtime.
                sp=csr_matrix(np.array(a)/scale);bb=np.array(b)/scale
                z,info=gmres(sp,bb,rtol=max(tol,1e-10),atol=0.,restart=min(restart,len(a)),maxiter=256)
                assert info==0 or np.linalg.norm(sp@z-bb)<=5e-8*np.linalg.norm(bb)
            refstr=fmt(ref)
        else:
            assert r['status']!='converged';refstr=''
        # Inspect last actual Arnoldi tape for converged, nonsingular cases
        # (happy-breakdown final missing subdiagonal vector is explicitly optional).
        ar=r['arnoldi']
        if ar and ar['basis']:
            V=np.array(ar['basis']).T
            if V.shape[1]>0:
                orth=np.max(abs(V.T@V-np.eye(V.shape[1])));maxorth=max(maxorth,orth);assert orth<1e-9
        rows.append('|'.join([kind,str(len(a)),fmt(m['rowPtr']),fmt(m['columns']),fmt(m['values']),fmt(b),str(restart),str(mi),str(tol),pre,r['status'],refstr]))
    for _ in range(18):
        n=rng.randint(2,10);a=[[0.]*n for _ in range(n)]
        for i in range(n):
            for j in range(n):
                if i!=j and rng.random()<.3:a[i][j]=rng.uniform(-.7,.7)
            a[i][i]=sum(abs(x) for x in a[i])+rng.uniform(1.,2.)
        b=[rng.uniform(-2,2) for _ in range(n)]
        case('G',a,b,min(4,n),128,1e-9,'none')
        case('G',a,b,min(3,n),128,1e-9,'diagonal')
        case('S',a,b,1,128,1e-9,'jacobi')
        case('S',a,b,1,128,1e-9,'gauss-seidel')
    for sc in (1e-99,1e99):
        a=[[4*sc,sc],[2*sc,3*sc]];b=[sc,2*sc]
        for pre in ('none','diagonal'):case('G',a,b,2,20,1e-12,pre)
        case('S',a,b,1,128,1e-10,'gauss-seidel')
    case('G',[[-4.,1.],[2.,3.]],[1.,2.],2,20,1e-12,'diagonal')
    case('G',[[1.,100.,0.],[0.,2.,100.],[0.,0.,3.]],[1.,2.,3.],3,20,1e-9,'none')
    case('G',[[1.,0.],[0.,1e-14]],[0.,1e-14],2,20,1e-12,'none')
    case('G',[[0.,1.],[1.,0.]],[1.,2.],2,20,1e-12,'none')
    case('G',[[0.,0.],[0.,0.]],[1.,0.],2,10,1e-10,'none',False)
    case('G',[[1.,1.],[1.,1.]],[1.,2.],2,10,1e-10,'none',False)
    case('G',[[1.,100.],[0.,1.]],[1.,1.],1,1,1e-12,'none',False)
    case('S',[[1.,2.],[2.,1.]],[1.,1.],1,8,1e-10,'jacobi',False)
    # Exact sparse cancellation and rectangular topology.
    m=csr([[1e100,1.,-1e100],[0.,.25,0.]])
    got=csr_matvec_real(m,[1.,1.,1.]);assert got==[1.,.25]
    content='\n'.join(rows)+'\n';p=ROOT/'tests/fixtures-csr-iterative.txt'
    if args.write:p.write_text(content)
    else:assert p.read_text()==content
    print(f'{len(rows)} sparse solve fixtures, {refcount} mpmath exact-stored solutions, {exactcount} Fraction final residual components; worst relative residual {worst:.3g}, relative solution {worstx:.3g}, Arnoldi orthogonality {maxorth:.3g}; independent SciPy GMRES and rectangular cancellation')
if __name__=='__main__':main()
