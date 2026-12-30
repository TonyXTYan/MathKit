"""Independent LAPACK/SymPy references for small SVD, PCA and regression.

NumPy uses its LAPACK SVD rather than our one-sided Jacobi loop. SymPy checks
exact ranks/pseudoinverses for integer fixtures, 2-column spectra and exact
centering/covariance/gradient identities. Numerical fixture comparison is
tolerance based so a different LAPACK build need not be bit-identical.
"""
from pathlib import Path
from random import Random
import numpy as np
import sympy as s
ROOT=Path(__file__).resolve().parents[1]
def fmt(x):return format(float(x),".17g")
def line(k,args,expected):return "|".join((k,",".join(map(fmt,args)),",".join(map(fmt,expected))))
def data(a):return np.array(a,dtype=np.float64)
def sv(a,rt):
    u,w,v=np.linalg.svd(a,full_matrices=False)
    r=int(np.count_nonzero(w>rt*w[0]))
    return u,w,v,r
def svd(a,rt=1e-12):
    x=data(a);m,n=x.shape;u,w,v,r=sv(x,rt)
    if n<=2 and all(float(vv).is_integer() and abs(vv)<10000 for vv in x.flat):
        A=s.Matrix(x.astype(int).tolist())
        exact=[]
        for eig,mult in (A.T*A).eigenvals().items():exact.extend([float(s.sqrt(eig))]*mult)
        assert np.allclose(w,sorted(exact,reverse=True),rtol=1e-10,atol=1e-10)
    return line("svd",[m,n,rt,*x.flat],[r,*w])
def truncate(a,k,rt=1e-12):
    x=data(a);m,n=x.shape;u,w,v,r=sv(x,rt);used=min(k,r)
    residual=np.linalg.norm(x-(u[:,:used]*w[:used])@v[:used,:])
    return line("truncate",[m,n,k,rt,*x.flat],[r,used,*w,residual,np.dot(w[used:],w[used:])])
def pca(a,k,rt=1e-12):
    x=data(a);m,n=x.shape
    # Exact centering and covariance from the actual binary64 input values.
    A=s.Matrix([[s.Rational(float(t)) for t in row] for row in x])
    means=[sum(A[:,j])/m for j in range(n)]
    C=A-s.ones(m,1)*s.Matrix([means]);cov=C.T*C/(m-1)
    c=np.array(C.tolist(),dtype=np.float64);mean=np.array([float(t) for t in means]);covariance=np.array(cov.tolist(),dtype=np.float64)
    u,w,v,r=sv(c,rt);used=min(k,r);variance=w*w/(m-1);total=sum(variance)
    ratio=variance/total if total else np.zeros(n)
    residual=np.linalg.norm(c-(u[:,:used]*w[:used])@v[:used,:])
    return line("pca",[m,n,k,rt,*x.flat],[r,used,*mean,*covariance.flat,*variance,*ratio,residual,int(np.max(abs(c))==0)])
def fit(a,b,rt=1e-12):
    x=data(a);y=data(b);m,n=x.shape;u,w,v,r=sv(x,rt)
    coeff=v[:r,:].T@((u[:,:r].T@y)/w[:r]) if r else np.zeros(n)
    fitted=x@coeff;residual=y-fitted
    if np.max(abs(x))<10000 and all(float(vv).is_integer() for vv in x.flat) and all(float(vv).is_integer() for vv in y):
        A=s.Matrix(x.astype(int).tolist());B=s.Matrix(y.astype(int).tolist())
        exact=np.array((A.pinv()*B).tolist(),dtype=np.float64).ravel()
        assert A.rank()==r and np.allclose(coeff,exact,rtol=2e-9,atol=2e-9)
    return line("fit",[m,n,rt,*x.flat,*y],[r,*coeff,*fitted,*residual,np.linalg.norm(residual)])
def step(a,b,beta,eta):
    x=data(a);y=data(b);w=data(beta);m,n=x.shape
    A=s.Matrix([[s.Rational(float(v)) for v in row] for row in x]);B=s.Matrix([s.Rational(float(v)) for v in y])
    W=s.Matrix([s.Rational(float(v)) for v in w]);E=s.Rational(float(eta))
    residual=A*W-B;gradient=A.T*residual/m;next_w=W-E*gradient;new=A*next_w-B
    curvature=sum(t*t for t in A)/m;safe=1/curvature if curvature else None
    return line("step",[m,n,eta,*x.flat,*y,*w],[*gradient,*next_w,residual.dot(residual)/(2*m),new.dot(new)/(2*m),
                -1 if safe is None else safe,int(bool(safe is None or E<=safe))])
def corpus():
    a=[[2,0,1],[1,4,-2],[2,3,4],[-1,2,5]]
    rank1=[[1,2],[2,4],[3,6]]
    rank2=[[1,2,3],[2,1,3],[3,-1,2],[4,0,4]]
    out=[svd([[0]]),svd([[3]]),svd([[1,0],[0,1]]),svd(rank1),svd(rank2),svd(a),
         svd([[1,0],[0,1e-10]]),svd([[1,0],[0,1e-13]]),svd([[1,1],[1,1+1e-10],[1,1-1e-10]]),
         svd([[1e100,2e100/2],[2e99,-1e100]]),svd([[1e-100,0],[0,2e-100]]),
         truncate(a,0),truncate(a,1),truncate(a,2),truncate(a,3),truncate(rank1,2),truncate([[1,0],[0,1]],1),
         pca([[1,2],[2,3],[3,4]],1),pca([[1,2],[2,3],[3,4]],2),pca([[2,3],[2,3],[2,3]],1),
         pca([[1,0],[-1,0],[0,1],[0,-1]],1),pca(a,2),pca([[1e16,0],[1e16+2,2],[1e16+4,4]],1),
         fit([[1,1],[1,2],[1,3]],[3,5,7]),fit([[1,1],[1,2],[1,3]],[2,6,5]),
         fit(rank1,[2,4,6]),fit(rank2,[1,2,0,-1]),fit(a,[1,2,3,4]),fit([[0,0],[0,0]],[1,-2]),
         fit([[1,0],[0,1e-13]],[1,2]),
         step([[1,1],[1,2],[1,3]],[3,5,7],[0,0],.1),step([[1,1],[1,2],[1,3]],[3,5,7],[0,0],1),
         step([[0,0],[0,0]],[1,-2],[3,4],10),step([[2,0],[0,1]],[1,1],[0,0],.25),
         step([[2,0],[0,1]],[1,1],[0,0],0)]
    rng=Random(318)
    for m,n in [(5,2),(6,3),(8,4),(12,8),(128,8)]:
        A=[[rng.randint(-7,7) for _ in range(n)] for _ in range(m)]
        out.extend([svd(A),truncate(A,n//2),pca(A,n//2)])
        if m<=12:out.append(fit(A,[rng.randint(-4,4) for _ in range(m)]))
    # Exact rank-three tall matrix with five dependent columns.
    B=np.array([[rng.randint(-4,4) for _ in range(3)] for _ in range(12)])
    C=np.concatenate((np.eye(3,dtype=int),np.array([[1,2,3,4,-1],[-2,0,2,1,3],[1,1,0,2,-2]])),axis=1)
    deficient=(B@C).tolist()
    out.extend([svd(deficient),truncate(deficient,2),pca(deficient,3),fit(deficient,[rng.randint(-3,3) for _ in range(12)])])
    return "\n".join(out)+"\n"
def adverse_exact():
    from itertools import permutations
    a=s.ones(3,1);z=s.Rational(float(1e100))
    for vals in permutations([z,s.Integer(1),-z]):
        b=s.Matrix(vals);mu=sum(vals)/3;assert mu==s.Rational(1,3)
        assert a.pinv()*b==s.Matrix([mu])
        g=a.T*(-b)/3;assert g==s.Matrix([-mu]);assert -g/2==s.Matrix([s.Rational(1,6)])
        assert (b-a*mu)[vals.index(1)]==s.Rational(2,3)
    b=s.Matrix([z,0,-z]);g=a.T*(a-b)/3;assert g==s.Matrix([1]);assert s.ones(1,1)-g/2==s.Matrix([s.Rational(1,2)])
    d=s.Rational(1,2**27);A=s.Matrix([1+d,1]);B=s.Matrix([1-d,-1]);assert -(A.T*B)[0]/2==s.Rational(1,2**55)
    X=s.Matrix([[z,0],[1,1],[-z,0]])
    mu=s.ones(1,3)*X/3;C=X-s.ones(3,1)*mu;assert (C.T*C/2)[0,1]==s.Rational(1,3)
    offset=s.Matrix([10**16,10**16+2]);mean=sum(offset)/2;assert mean==10**16+1
    assert offset-s.ones(2,1)*mean==s.Matrix([-1,1])

def main():
    adverse_exact()
    generated=corpus().splitlines();saved=(ROOT/"tests/linear-algebra/svd-fixtures.txt").read_text().splitlines()
    assert len(generated)==len(saved)
    for a,b in zip(generated,saved):
        ka,xa,ya=a.split("|");kb,xb,yb=b.split("|");assert ka==kb and xa==xb
        assert np.allclose([float(v) for v in ya.split(",")],[float(v) for v in yb.split(",")],rtol=5e-10,atol=5e-10)
    print(f"NumPy/SymPy: {len(saved)} independent reference cases")
if __name__=="__main__":main()
