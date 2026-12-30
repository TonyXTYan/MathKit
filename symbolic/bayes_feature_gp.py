"""Independent Fraction/SymPy exact finite Bayes, beta-binomial, SPD and GP references."""
import sys,random
from fractions import Fraction as F
from math import comb
from pathlib import Path
import sympy as sp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from python.bayes_feature_gp import finite_bayes_exact,beta_binomial_exact,exact_spd_conditioning_solve,exact_feature_gaussian
R=random.Random(7172);P=Path("tests/fixtures")
def emit(name,rows):
    data="\n".join("\t".join(str(v) for v in r) for r in rows)+"\n"
    f=P/name
    if "--write" in sys.argv:f.write_text(data)
    else:assert f.read_text()==data
def seq(v):return ",".join(map(str,v))
def mat(v):return ";".join(seq(r) for r in v)
def pair(q):q=F(q);return [q.numerator,q.denominator]
def pairs(v):return [pair(a) for a in v]
def matrix(M):return [[pair(M[i,j]) for j in range(M.cols)] for i in range(M.rows)]
def integer_matrix(M):return [[int(M[i,j]) for j in range(M.cols)] for i in range(M.rows)]
def flat(o):
    if o is None:return "-"
    if isinstance(o,list):return ",".join(flat(x) for x in o)
    return str(o)
bayes=[([1,2,3],[10000,0,5000]),([0,1],[10000,0]),([0,0,10000],[0,0,10000]),([10000]*128,[10000]*128),([1],[0]),([1],[1])]
for _ in range(60):
    n=R.randint(1,32);p=[R.randrange(10001) for _ in range(n)];l=[R.randrange(10001) for _ in range(n)];bayes.append((p,l))
rows=[]
for p,l in bayes:
    prior=[F(a,sum(p)) for a in p];u=[a*F(b,10000) for a,b in zip(prior,l)];e=sum(u);post=None if not e else [a/e for a in u]
    ans=dict(evidence=pair(e),prior=pairs(prior),posterior=None if post is None else pairs(post))
    assert finite_bayes_exact(p,l)==ans
    if post is not None:assert sum(post)==1
    rows.append([seq(p),seq(l),flat(ans['evidence']),flat(ans['prior']),flat(ans['posterior'])])
emit("finite-bayes.tsv",rows)
def beta(a,b,n,k):
    # Independent exact integrated likelihood using beta integral factorials.
    return F(comb(n,k))*F(sp.beta(a+k,b+n-k).rewrite(sp.gamma))/F(sp.beta(a,b).rewrite(sp.gamma))
B=[]
cases=[(1,1,0,0,0),(1,1,1,1,2),(16,16,16,16,16),(16,16,16,0,16),(16,16,16,8,16),(1,16,16,0,16),(16,1,16,16,16)]
for _ in range(65):
    n=R.randrange(17);cases.append((R.randint(1,16),R.randint(1,16),n,R.randrange(n+1),R.randrange(17)))
for a,b,n,k,f in cases:
    ap=a+k;bp=b+n-k;t=ap+bp;pred=[beta(ap,bp,f,j) for j in range(f+1)]
    assert sum(pred)==1 and sum(j*v for j,v in enumerate(pred))==F(f*ap,t)
    ans=dict(posterior=[ap,bp],countEvidence=pair(beta(a,b,n,k)),mean=pair(F(ap,t)),variance=pair(F(ap*bp,t*t*(t+1))),predictive=pairs(pred))
    assert beta_binomial_exact(a,b,n,k,f)==ans
    B.append([seq([a,b,n,k,f]),flat(ans['posterior']),flat(ans['countEvidence']),flat(ans['mean']),flat(ans['variance']),flat(ans['predictive'])])
emit("beta-binomial.tsv",B)
S=[]
cases=[([[1]],[0]),([[2,-1],[-1,2]],[1,0]),([[4096,0],[0,4096]],[4096,-4096]),([[1,1],[1,2]],[3,4])]
for _ in range(55):
    n=R.randint(1,5);A=sp.Matrix([[R.randint(-3,3) for j in range(n)] for i in range(n)]);H=A*A.T+sp.eye(n)*R.randint(1,8)
    cases.append((integer_matrix(H),[R.randint(-64,64) for _ in range(n)]))
for h,y in cases:
    H=sp.Matrix(h);b=sp.Matrix(y);L,D=H.LDLdecomposition(hermitian=False);x=H.inv()*b
    ans=dict(L=matrix(L),diagonal=pairs(D.diagonal()),solution=pairs(x),residual=pairs(H*x-b))
    assert exact_spd_conditioning_solve(h,y)==ans
    S.append([mat(h),seq(y),*[flat(v) for v in ans.values()]])
emit("spd-conditioning.tsv",S)
G=[]
cases=[
    ([[1]],[[1],[0],[-1]],[2],1),
    ([[1,1],[1,1]],[[1,1],[1,-1],[0,0]],[1,-1],1),
    ([[0,0],[0,0]],[[1,0],[0,1]],[3,4],64),
    ([[8,8,8,8]]*6,[[8,8,8,8],[-8,-8,-8,-8],[0,0,0,0]],[64,-64,0,1,-1,0],1),
    ([[1,0],[0,1]],[[1,1],[1,-1],[0,0]],[-4,3],2),
]
for _ in range(55):
    n=R.randint(1,5);p=R.randint(1,3);m=R.randint(1,4)
    cases.append(([[R.randint(-3,3) for j in range(p)] for i in range(n)],[[R.randint(-3,3) for j in range(p)] for i in range(m)],[R.randint(-64,64) for _ in range(n)],R.randint(1,16)))
for x,u,y,noise in cases:
    X=sp.Matrix(x);U=sp.Matrix(u);Y=sp.Matrix(y);K=X*X.T;C=U*X.T;T=U*U.T;H=K+noise*sp.eye(X.rows);L,D=H.LDLdecomposition(hermitian=False)
    Hinv=H.inv();alpha=Hinv*Y;beta=X.T*alpha;mean=C*alpha;cov=T-C*Hinv*C.T
    # Independent weight-space precision inverse: mathematically equal and positive semidefinite.
    P0=(sp.eye(X.cols)+X.T*X/noise).inv()
    assert cov==U*P0*U.T and beta==P0*X.T*Y/noise and cov.is_positive_semidefinite
    ans=dict(kernelTrain=integer_matrix(K),kernelCross=integer_matrix(C),kernelTest=integer_matrix(T),system=integer_matrix(H),L=matrix(L),diagonal=pairs(D.diagonal()),alpha=pairs(alpha),linearWeights=pairs(beta),posteriorMean=pairs(mean),posteriorCovariance=matrix(cov),observationVariance=pairs(cov.diagonal()+noise*sp.ones(1,U.rows)),residual=pairs(H*alpha-Y),crossResiduals=matrix((H*Hinv*C.T-C.T).T))
    assert exact_feature_gaussian(x,u,y,noise)==ans
    G.append([mat(x),mat(u),seq(y),noise,*[flat(v) for v in ans.values()]])
emit("feature-gp.tsv",G)
# Explicit impossible finite evidence and non-SPD. No numerical clipping or jitter.
for a in [[[0]],[[1,1],[1,1]],[[1,2],[2,1]],[[1,2],[3,1]]]:
    try:exact_spd_conditioning_solve(a,[1]*len(a))
    except ValueError:pass
    else:raise AssertionError(a)
print(f"{len(rows)} finite Bayes, {len(B)} beta-binomial exact beta-integral/predictive, {len(S)} exact SPD, {len(G)} feature GP Schur and independent weight-space PSD/inverse fixtures")
