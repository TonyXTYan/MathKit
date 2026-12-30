module BayesFeatureGP
export finite_bayes_exact,beta_binomial_exact,exact_spd_conditioning_solve,exact_feature_gaussian
const LIMIT=Int128(2)^53-1
function integer(x,l,u)
    x isa Integer && !(x isa Bool) && l<=x<=u||throw(ArgumentError("invalid bounded integer"))
    Int(x)
end
seq(x)=(x isa AbstractVector||x isa Tuple) ? x : throw(ArgumentError("expected vector"))
function vector(v,n,l,u)
    length(seq(v))==n||throw(ArgumentError("invalid vector shape"))
    [integer(x,l,u) for x in v]
end
function rows(a,m,d,l,u)
    1<=length(seq(a))<=m||throw(ArgumentError("invalid matrix shape"))
    [vector(v,d,l,u) for v in a]
end
function F(n,d=1)
    n=Int128(n);d=Int128(d);d!=0||throw(ArgumentError("zero denominator"))
    if d<0;n=-n;d=-d;end
    g=gcd(n,d);n÷=g;d÷=g
    abs(n)<=LIMIT&&d<=LIMIT||throw(ArgumentError("reduced rational exceeds safe range"))
    [Int(n),Int(d)]
end
A(x,y)=F(Int128(x[1])*y[2]+Int128(y[1])*x[2],Int128(x[2])*y[2])
B(x,y)=F(Int128(x[1])*y[2]-Int128(y[1])*x[2],Int128(x[2])*y[2])
M(x,y)=F(Int128(x[1])*y[1],Int128(x[2])*y[2])
D(x,y)=F(Int128(x[1])*y[2],Int128(x[2])*y[1])
function dot(x,y)
    v=F(0)
    for (a,b) in zip(x,y);v=A(v,M(a,b));end
    v
end
function choose(n,k)
    k=min(k,n-k);z=Int128(1)
    for i in 1:k;z=z*(n-i+1)÷i;end
    z
end
mass(a,b,n,k)=F(choose(a+k-1,k)*choose(b+n-k-1,n-k),choose(a+b+n-1,n))
function finite_bayes_exact(prior,likelihood)
    n=length(seq(prior));1<=n<=128||throw(ArgumentError("invalid support size"))
    p=vector(prior,n,0,10000);l=vector(likelihood,n,0,10000);P=sum(p);P>0||throw(ArgumentError("zero prior mass"))
    u=p.*l;Z=sum(u)
    (evidence=F(Z,P*10000),prior=[F(v,P) for v in p],posterior=Z==0 ? nothing : [F(v,Z) for v in u])
end
function beta_binomial_exact(a,b,n,k,future)
    a=integer(a,1,16);b=integer(b,1,16);n=integer(n,0,16);k=integer(k,0,n);future=integer(future,0,16)
    ap=a+k;bp=b+n-k;t=ap+bp
    (posterior=[ap,bp],countEvidence=mass(a,b,n,k),mean=F(ap,t),variance=F(ap*bp,t*t*(t+1)),predictive=[mass(ap,bp,future,j) for j in 0:future])
end
function factor(H)
    n=length(H);L=[[F(0) for _ in 1:n] for _ in 1:n];diag=Vector{Int}[]
    for j in 1:n
        d=H[j][j];for k in 1:j-1;d=B(d,M(M(L[j][k],L[j][k]),diag[k]));end
        d[1]>0||throw(ArgumentError("matrix is not positive definite"));push!(diag,d);L[j][j]=F(1)
        for i in j+1:n
            v=H[i][j];for k in 1:j-1;v=B(v,M(M(L[i][k],L[j][k]),diag[k]));end
            L[i][j]=D(v,d)
        end
    end
    for i in 1:n,j in 1:n
        z=F(0);for k in 1:n;z=A(z,M(M(L[i][k],diag[k]),L[j][k]));end
        z==H[i][j]||error("LDL reconstruction failure")
    end
    L,diag
end
function solve(H,L,d,b)
    n=length(b);y=Vector{Int}[];z=Vector{Int}[];x=[F(0) for _ in b]
    for i in 1:n
        v=b[i];for k in 1:i-1;v=B(v,M(L[i][k],y[k]));end
        push!(y,v);push!(z,D(v,d[i]))
    end
    for i in n:-1:1
        v=z[i];for k in i+1:n;v=B(v,M(L[k][i],x[k]));end
        x[i]=v
    end
    r=[B(dot(a,x),v) for (a,v) in zip(H,b)];all(v[1]==0 for v in r)||error("nonzero exact residual")
    x,r
end
ratmat(m)=[[F(v) for v in r] for r in m]
function exact_spd_conditioning_solve(a,b)
    n=length(seq(a));H=rows(a,6,n,-4096,4096);b=vector(b,n,-4096,4096)
    all(H[i][j]==H[j][i] for i in 1:n for j in 1:i-1)||throw(ArgumentError("matrix must be symmetric"))
    K=ratmat(H);L,d=factor(K);s,r=solve(K,L,d,[F(v) for v in b])
    (L=L,diagonal=d,solution=s,residual=r)
end
gram(X,Y)=[[sum(x.*y) for y in Y] for x in X]
function exact_feature_gaussian(train,test,observations,noise)
    length(seq(train))>=1&&1<=length(seq(first(train)))<=4||throw(ArgumentError("invalid feature dimension"))
    p=length(first(train));X=rows(train,6,p,-8,8);U=rows(test,6,p,-8,8);y=vector(observations,length(X),-64,64);noise=integer(noise,1,64)
    K=gram(X,X);C=gram(U,X);T=gram(U,U);system=[[v+(i==j ? noise : 0) for (j,v) in enumerate(r)] for (i,r) in enumerate(K)]
    H=ratmat(system);L,d=factor(H);alpha,residual=solve(H,L,d,[F(v) for v in y])
    cross=ratmat(C);sol=[solve(H,L,d,r) for r in cross]
    mean=[dot(r,alpha) for r in cross];cov=[[B(F(v),dot(cross[i],sol[j][1])) for (j,v) in enumerate(r)] for (i,r) in enumerate(T)]
    for i in eachindex(U)
        cov[i][i][1]>=0||error("negative posterior variance")
        all(cov[i][j]==cov[j][i] for j in 1:i-1)||error("asymmetric posterior covariance")
    end
    beta=[dot([F(r[j]) for r in X],alpha) for j in 1:p]
    [dot(r,beta) for r in ratmat(U)]==mean||error("feature inverse identity failure")
    (kernelTrain=K,kernelCross=C,kernelTest=T,system=system,L=L,diagonal=d,alpha=alpha,linearWeights=beta,posteriorMean=mean,posteriorCovariance=cov,observationVariance=[A(r[i],F(noise)) for (i,r) in enumerate(cov)],residual=residual,crossResiduals=[r[2] for r in sol])
end
end
