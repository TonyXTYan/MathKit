"""Bounded exact rational Bayes and feature Gaussian conditioning."""
from math import gcd,comb
LIMIT=2**53-1
def _int(x,l,u):
    if type(x) is not int or not l<=x<=u:raise ValueError("invalid bounded integer")
    return x
def _seq(v):
    if not isinstance(v,(list,tuple)):raise ValueError("expected list or tuple")
    return v
def _vector(v,n,l,u):
    if len(_seq(v))!=n:raise ValueError("invalid vector shape")
    return [_int(x,l,u) for x in v]
def _rows(a,m,d,l,u):
    if not 1<=len(_seq(a))<=m:raise ValueError("invalid matrix shape")
    return [_vector(v,d,l,u) for v in a]
def F(n,d=1):
    if d==0:raise ValueError("zero denominator")
    if d<0:n,d=-n,-d
    g=gcd(n,d);n//=g;d//=g
    if abs(n)>LIMIT or d>LIMIT:raise ValueError("reduced rational exceeds safe range")
    return [n,d]
def A(x,y):return F(x[0]*y[1]+y[0]*x[1],x[1]*y[1])
def B(x,y):return F(x[0]*y[1]-y[0]*x[1],x[1]*y[1])
def M(x,y):return F(x[0]*y[0],x[1]*y[1])
def D(x,y):return F(x[0]*y[1],x[1]*y[0])
def dot(x,y):
    v=F(0)
    for a,b in zip(x,y):v=A(v,M(a,b))
    return v
def _mass(a,b,n,k):return F(comb(a+k-1,k)*comb(b+n-k-1,n-k),comb(a+b+n-1,n))
def finite_bayes_exact(prior,likelihood):
    n=len(_seq(prior))
    if not 1<=n<=128:raise ValueError("invalid support size")
    p=_vector(prior,n,0,10000);l=_vector(likelihood,n,0,10000);P=sum(p)
    if P==0:raise ValueError("zero prior mass")
    u=[a*b for a,b in zip(p,l)];Z=sum(u)
    return dict(evidence=F(Z,P*10000),prior=[F(v,P) for v in p],posterior=None if Z==0 else [F(v,Z) for v in u])
def beta_binomial_exact(a,b,n,k,future):
    a=_int(a,1,16);b=_int(b,1,16);n=_int(n,0,16);k=_int(k,0,n);future=_int(future,0,16)
    ap=a+k;bp=b+n-k;t=ap+bp
    return dict(posterior=[ap,bp],countEvidence=_mass(a,b,n,k),mean=F(ap,t),variance=F(ap*bp,t*t*(t+1)),predictive=[_mass(ap,bp,future,j) for j in range(future+1)])
def _factor(H):
    n=len(H);L=[[F(0) for _ in H] for _ in H];diag=[]
    for j in range(n):
        d=H[j][j]
        for k in range(j):d=B(d,M(M(L[j][k],L[j][k]),diag[k]))
        if d[0]<=0:raise ValueError("matrix is not positive definite")
        diag.append(d);L[j][j]=F(1)
        for i in range(j+1,n):
            v=H[i][j]
            for k in range(j):v=B(v,M(M(L[i][k],L[j][k]),diag[k]))
            L[i][j]=D(v,d)
    for i in range(n):
        for j in range(n):
            z=F(0)
            for k in range(n):z=A(z,M(M(L[i][k],diag[k]),L[j][k]))
            if z!=H[i][j]:raise ArithmeticError("LDL reconstruction failure")
    return L,diag
def _solve(H,L,diag,b):
    n=len(b);y=[];z=[];x=[F(0) for _ in b]
    for i in range(n):
        v=b[i]
        for k in range(i):v=B(v,M(L[i][k],y[k]))
        y.append(v);z.append(D(v,diag[i]))
    for i in reversed(range(n)):
        v=z[i]
        for k in range(i+1,n):v=B(v,M(L[k][i],x[k]))
        x[i]=v
    r=[B(dot(a,x),v) for a,v in zip(H,b)]
    if any(v[0]!=0 for v in r):raise ArithmeticError("nonzero exact residual")
    return x,r
def exact_spd_conditioning_solve(matrix,rhs):
    n=len(_seq(matrix));H=_rows(matrix,6,n,-4096,4096);b=_vector(rhs,n,-4096,4096)
    if any(H[i][j]!=H[j][i] for i in range(n) for j in range(i)):raise ValueError("matrix must be symmetric")
    K=[[F(v) for v in r] for r in H];L,d=_factor(K);s,r=_solve(K,L,d,[F(v) for v in b])
    return dict(L=L,diagonal=d,solution=s,residual=r)
def _gram(X,Y):return [[sum(a*b for a,b in zip(x,y)) for y in Y] for x in X]
def exact_feature_gaussian(train,test,observations,noise):
    if not _seq(train) or not 1<=len(_seq(train[0]))<=4:raise ValueError("invalid feature dimension")
    p=len(train[0]);X=_rows(train,6,p,-8,8);U=_rows(test,6,p,-8,8);y=_vector(observations,len(X),-64,64);noise=_int(noise,1,64)
    K=_gram(X,X);C=_gram(U,X);T=_gram(U,U);system=[[v+(noise if i==j else 0) for j,v in enumerate(r)] for i,r in enumerate(K)]
    H=[[F(v) for v in r] for r in system];L,d=_factor(H);alpha,residual=_solve(H,L,d,[F(v) for v in y]);cross=[[F(v) for v in r] for r in C];sol=[_solve(H,L,d,r) for r in cross]
    mean=[dot(r,alpha) for r in cross];cov=[[B(F(v),dot(cross[i],sol[j][0])) for j,v in enumerate(r)] for i,r in enumerate(T)]
    if any(cov[i][i][0]<0 or any(cov[i][j]!=cov[j][i] for j in range(i)) for i in range(len(U))):raise ArithmeticError("invalid posterior covariance")
    beta=[dot([F(r[j]) for r in X],alpha) for j in range(p)]
    if [dot([F(v) for v in r],beta) for r in U]!=mean:raise ArithmeticError("feature inverse identity failure")
    return dict(kernelTrain=K,kernelCross=C,kernelTest=T,system=system,L=L,diagonal=d,alpha=alpha,linearWeights=beta,posteriorMean=mean,posteriorCovariance=cov,observationVariance=[A(r[i],F(noise)) for i,r in enumerate(cov)],residual=residual,crossResiduals=[r[1] for r in sol])
