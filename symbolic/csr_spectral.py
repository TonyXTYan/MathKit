"""Independent exact dense SymPy CSR/Rayleigh and 100-digit power/CG reference."""
import sys,pathlib,random,math
import sympy as s, numpy as np, mpmath as mp
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
from python.csr_spectral import *
mp.mp.dps=100;rng=random.Random(115);exact=[];numeric=[]
def csr(M):
    rows,cols=M.shape;ptr=[0];v=[];idx=[]
    for i in range(rows):
        for j in range(cols):
            if M[i,j]!=0:idx.append(j);v.append(int(M[i,j]))
        ptr.append(len(v))
    return dict(rows=rows,cols=cols,rowPtr=ptr,columns=idx,values=v)
def pack(m):return [m['rows'],m['cols'],len(m['values']),*m['rowPtr'],*m['columns'],*m['values']]
def rat(q):
    q=s.Rational(q);return [int(q.p),int(q.q)]
def eadd(op,args,want,got):
    assert want==got,(op,args,want,got);exact.append([op,args,want])
def nadd(op,args,status,it,lo,hi,want,tol,got):
    assert len(want)==len(got)==len(tol)
    for a,b,e in zip(want,got,tol):assert math.isfinite(b) and abs(a-b)<=e,(op,args,a,b,e)
    numeric.append([op,args,[status,it,lo,hi],want,tol])
for n,m in ((1,1),(1,5),(5,1),(3,7),(8,4),(12,12),(32,16),(256,256)):
    for _ in range(3 if n<256 else 1):
        if n==256:M=s.Matrix(n,m,lambda i,j:1000000 if (j-i)%256<16 else 0)
        else:M=s.Matrix(n,m,lambda i,j:rng.choice([0,0,-1000000,-1,1,1000000]))
        a=csr(M);x=[rng.choice([-1000000,-1,0,1,1000000]) for _ in range(m)]
        if n==256:x=[1000000]*m
        eadd('matvec',[*pack(a),*x],list(map(int,M*s.Matrix(x))),csr_matvec_exact(a,x))
        eadd('transpose',pack(a),pack(csr(M.T)),pack(csr_transpose_exact(a)))
        assert csr_transpose_exact(csr_transpose_exact(a))==a
def bounds(M):
    l=min(M[i,i]-sum(abs(M[i,j]) for j in range(M.cols) if j!=i) for i in range(M.rows))
    u=max(M[i,i]+sum(abs(M[i,j]) for j in range(M.cols) if j!=i) for i in range(M.rows))
    return int(l),int(u)
def mp_matrix(M):return mp.matrix([[mp.mpf(int(M[i,j])) for j in range(M.cols)] for i in range(M.rows)])
def norm(v):return mp.sqrt(mp.fsum(x*x for x in v))
matrices=[s.Matrix([[0]]),s.Matrix([[-3]]),s.diag(-9,1,4),s.diag(-2,2),s.diag(9,1),s.diag(1000,999),s.Matrix([[1,1],[1,1]]),s.diag(3,3,2),s.Matrix([[4,1,0],[1,3,1],[0,1,2]]),s.Matrix([[2,-1],[-1,2]]),s.Matrix([[1000,0],[0,1]])]
for n in (4,8,16,32):
    M=s.zeros(n)
    for i in range(n):
        for j in range(i+1,n):
            if rng.random()<.2:
                M[i,j]=M[j,i]=rng.choice([-3,-1,1,3])
    for i in range(n):M[i,i]=sum(abs(M[i,j]) for j in range(n))+rng.randrange(1,6)
    matrices.append(M)
for M in matrices:
    a=csr(M);n=M.rows;lo,hi=bounds(M)
    eig=np.linalg.eigvalsh(np.array(M.tolist(),dtype=float))
    for x in ([1]*n,[(-1)**i for i in range(n)],[1000 if i==0 else 0 for i in range(n)],[rng.randrange(-1000,1001) for _ in range(n)]):
        if not any(x):x[0]=1
        X=s.Matrix(x);Y=M*X;xx=X.dot(X);xy=X.dot(Y);yy=Y.dot(Y);lam=xy/xx;rs=(yy*xx-xy*xy)/xx**2
        assert min(abs(float(lam)-z) for z in eig)<=math.sqrt(float(rs))+1e-10
        assert lo-1e-10<=min(eig)<=max(eig)<=hi+1e-10
        r=csr_rayleigh_certificate(a,x);want=[*rat(lam),*rat(rs),int(xx),int(rs==0),lo,hi,*map(int,Y)]
        got=[*r['rayleigh'],*r['residualSquared'],r['normSquared'],int(r['exactEigenpair']),r['lower'],r['upper'],*r['image']]
        eadd('rayleigh',[*pack(a),*x],want,got)
    A=mp_matrix(M)
    for steps in (0,1,7,24):
        for x in ([1]*n,[(-1)**i for i in range(n)],[0]*(n-1)+[1]):
            V=mp.matrix(x);V=V/norm(V);trace=[];status='iterations'
            for k in range(steps+1):
                image=A*V;lam=mp.fsum(V[i]*image[i] for i in range(n))/mp.fsum(v*v for v in V);res=norm(image-lam*V)/norm(V);trace.extend([lam,res]);w=norm(image)
                if w==0:status='zero-image';break
                if k==steps:break
                V=image/w
            got=csr_power_sequence(a,x,steps);assert got['status']==status and got['iterations']==k
            want=[*map(float,V),*map(float,trace)];tol=[2e-12]*n+[max(2e-11,abs(t)*2e-12) for t in want[n:]]
            val=got['vector']+[z for row in got['trace'] for z in (row['rayleigh'],row['residual'])]
            nadd('power',[*pack(a),steps,*x],status,k,lo,hi,want,tol,val)
    if lo<=0:continue
    for steps,tol,b in ((0,1e-10,[1]*n),(4,1e-10,[0]*n),(128,1.,[1]*n),(128,1e-10,[rng.randrange(-1000,1001) for _ in range(n)]),(2,1e-12,[(-1)**i for i in range(n)])):
        B=mp.matrix(b);X=mp.matrix([0]*n);R=B.copy();P=R.copy();rr=mp.fsum(z*z for z in R);bn=norm(B)
        trace=[bn,bn/lo];status='converged' if bn==0 or bn<=tol*bn else 'iterations';k=0
        if status!='converged':
            for step in range(steps):
                AP=A*P;den=mp.fsum(P[i]*AP[i] for i in range(n))
                alpha=rr/den;X=X+alpha*P;RN=R-alpha*AP
                tr=norm(B-A*X);trace.extend([tr,tr/lo]);k+=1
                if tr<=tol*bn:status='converged';break
                rrn=mp.fsum(z*z for z in RN);P=RN+(rrn/rr)*P;R=RN;rr=rrn
        got=csr_conjugate_gradient(a,b,steps,tol);assert got['status']==status and got['iterations']==k,(M,got,status,k)
        ref=s.Matrix(M).inv()*s.Matrix(b)
        actual=mp.matrix([mp.mpf(v) for v in got['solution']]);true_res=norm(B-A*actual);error=norm(actual-mp.matrix([mp.mpf(str(v.evalf(100))) for v in ref]))
        assert error<=true_res/lo+mp.mpf('1e-90')
        assert abs(float(true_res)-got['trace'][-1]['residual'])<=2e-10*max(1,float(bn))
        want=[*map(float,X),*map(float,trace)]
        val=got['solution']+[z for row in got['trace'] for z in (row['residual'],row['errorBound'])]
        tol2=[max(2e-10,abs(v)*2e-10) for v in want]
        nadd('cg',[*pack(a),steps,tol,*b],status,k,lo,hi,want,tol2,val)
# Independent exact stored binary64 references. Near-stop cases deliberately
# compare the actual stored solution, not an ideal high-precision CG trajectory.
from fractions import Fraction as F
for u in ([1,2,-3],[2,-5,3],[3,-4,1],[-5,2,3]):
    M=s.Matrix(u)*s.Matrix(u).T;a=csr(M)
    for x in ([1,1,1],[-1,-1,-1],[2,2,2]):
        assert M*s.Matrix(x)==s.zeros(3,1)
        got=csr_power_sequence(a,x,128)
        assert got['status']=='zero-image' and got['iterations']==0 and got['trace']==[dict(rayleigh=0,residual=0)]
strict_count=0
r2=random.Random(291)
for i in range(1000):
    n=r2.choice([2,3,4]);M=s.zeros(n)
    for j in range(n):
        for k in range(j):
            M[j,k]=M[k,j]=-r2.randrange(900//(n-1),999//(n-1)+1)
    for j in range(n):M[j,j]=sum(abs(x) for x in M.row(j))+1
    b=[r2.choice([-1,1])*r2.randrange(1,1000001) for j in range(n)];a=csr(M)
    for steps in (2,128):
        result=csr_conjugate_gradient(a,b,steps,1e-12)
        stored=list(map(F,result['solution']))
        exact_components=[F(b[j])-sum(int(M[j,k])*stored[k] for k in range(n)) for j in range(n)]
        residual=math.hypot(*(float(v) for v in exact_components));actual=result['trace'][-1]['residual']
        assert abs(residual-actual)<=2*math.ulp(residual),(M,b,stored,residual,actual)
        if result['status']=='converged':
            assert sum(v*v for v in exact_components)<=F(1e-12)**2*sum(v*v for v in b)
        strict_count+=1
# Specific formerly false-stopping case (exact residual components are signed).
M=s.Matrix([[954,-953],[-953,954]]);b=[709868,782892];a=csr(M)
result=csr_conjugate_gradient(a,b,2,1e-12);x,y=map(F,result['solution'])
r=[F(b[0])-954*x+953*y,F(b[1])+953*x-954*y]
assert result['status']=='iterations' and sum(v*v for v in r)>F(1e-12)**2*sum(v*v for v in b)
assert abs(result['trace'][-1]['residual']-1.0701193052383245e-6)<3e-21
print(f'{strict_count} strict independent exact stored-product CG residual/stop checks and 12 exact nullspace starts')
root=pathlib.Path(__file__).resolve().parents[1]/'tests/linear-algebra'
for name,rows in [('csr-exact-fixtures.tsv',exact),('csr-numeric-fixtures.tsv',numeric)]:
    path=root/name
    text=''.join(op+'\t'+'\t'.join(','.join(map(str,a)) for a in cols)+'\n' for op,*cols in rows)
    if '--write' in sys.argv:path.write_text(text)
    else:assert path.read_text()==text
print(f'{len(exact)} exact SymPy and {len(numeric)} high-precision iterative fixtures')
