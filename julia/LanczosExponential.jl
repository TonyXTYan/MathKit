module LanczosExponential
include("random_matrices.jl")
using .RandomMatrices: symmetric_eigen
export matrix_exp_taylor,symmetric_lanczos
function bounded(x,lo,hi)
    x isa Integer&&!(x isa Bool)&&lo<=x<=hi||throw(ArgumentError("bounded integer"))
    Int128(x)
end
function rat(a,b=Int128(1))
    g=gcd(a,b);a=div(a,g);b=div(b,g);b==1 ? string(a) : string(a,"/",b)
end
function matrix_exp_taylor(A,p,q,degree)
    A isa AbstractMatrix&&1<=size(A,1)<=4&&size(A,1)==size(A,2)||throw(ArgumentError("bounded square matrix"))
    a=map(x->bounded(x,-16,16),A);n=size(a,1);m=Int(bounded(degree,0,12));P=bounded(p,-16,16);Q=bounded(q,1,16)
    Q in (1,2,4,8,16)||throw(ArgumentError("dyadic denominator"))
    B=P.*a;M=maximum(sum(abs,B[i,:]) for i in 1:n)
    2M<=Q||throw(ArgumentError("argument infinity norm exceeds 1/2"))
    D=Q^m*factorial(Int128(m));I=[i==j ? Int128(1) : Int128(0) for i in 1:n,j in 1:n]
    power=I;poly=D.*I;den=Int128(1)
    for j in 1:m
        power=[sum(power[i,k]*B[k,l] for k in 1:n) for i in 1:n,l in 1:n];den*=Q*j;poly+=div(D,den).*power
    end
    (matrix=map(x->rat(x,D),poly),argumentNormInfinity=rat(M,Q),tailBound=rat(M^(m+1)*(m+2),Q^m*factorial(Int128(m+1))*(Q*(m+2)-M)),degree=m)
end
const EPS=eps(Float64)
valid(x)=x isa Real&&!(x isa Bool)&&isfinite(x)&&-1e100<=x<=1e100&&(x==0||x<=-1e-200||x>=1e-200)
function grow(e,x)
    q=x;out=Float64[]
    for a in e
        ss=q+a;b=ss-q;y=(q-(ss-b))+(a-b)
        y!=0&&push!(out,y);q=ss
    end
    q!=0&&push!(out,q);out
end
function product(a,b)
    (a==0||b==0)&&return (0.,0.)
    p=a*b
    isfinite(p)&&abs(p)>=2.0^-800||throw(ArgumentError("unresolved tiny Krylov product"))
    ca=134217729*a;ah=ca-(ca-a);al=a-ah;cb=134217729*b;bh=cb-(cb-b);bl=b-bh
    p,al*bl-(((p-ah*bh)-al*bh)-ah*bl)
end
function dot(a,b,ea=0.,eb=0.)
    e=Float64[]
    for (x,y) in Iterators.flatten((zip(a,b),((ea,eb),)))
        p,r=product(x,y);p!=0&&(e=grow(e,p));r!=0&&(e=grow(e,r))
    end
    s=foldl(+,e;init=0.)
    isfinite(s)&&(isempty(e)||s!=0)||throw(ArgumentError("unresolved Krylov expansion"))
    s
end
pow2(x)=x==0 ? 1. : ldexp(1.,frexp(x)[2]-1)
norm(v)=foldl(hypot,v;init=0.)
matvec(A,v)=[dot(A[i,:],v) for i in axes(A,1)]
orth(rows)=norm([dot(r,s)-(i==j) for (i,r) in enumerate(rows) for (j,s) in enumerate(rows)])
function symmetric_lanczos(A,start,k)
    A isa AbstractMatrix&&1<=size(A,1)<=32&&size(A,1)==size(A,2)||throw(ArgumentError("bounded matrix"))
    n=size(A,1);k=Int(bounded(k,1,min(8,n)));all(valid,A)||throw(ArgumentError("bounded matrix"));a=Float64.(A)
    a==transpose(a)||throw(ArgumentError("stored symmetric matrix required"))
    (start isa AbstractVector||start isa Tuple)&&length(start)==n&&all(valid,start)||throw(ArgumentError("bounded start"))
    start=Float64.(collect(start));scale=pow2(maximum(abs,a));s0=maximum(abs,start);sc=pow2(s0);s0!=0||throw(ArgumentError("nonzero start required"))
    S=a./scale;v=start./sc
    any(a[i,j]!=0&&abs(S[i,j])<1e-100 for i in 1:n,j in 1:n)&&throw(ArgumentError("unresolved scale"))
    any(start[i]!=0&&abs(v[i])<1e-100 for i in 1:n)&&throw(ArgumentError("unresolved scale"))
    Q=[v./norm(v)];AQ=Vector{Float64}[];betas=Float64[];stop="iteration-limit";beta=0.;threshold=0.
    for j in 1:k
        aq=matvec(S,Q[j]);push!(AQ,aq);w=copy(aq)
        for _ in 1:2,q in Q
            c=dot(q,w);w=[dot([x],[1.],-c,y) for (x,y) in zip(w,q)]
        end
        beta=norm(w);threshold=64n*EPS*max(1.,norm(aq));isfinite(beta)||throw(ArgumentError("nonfinite Krylov residual"))
        if beta==0;stop="computed-zero-residual";break;end
        if beta<=threshold;stop="near-breakdown";break;end
        j==k&&break
        push!(betas,beta);push!(Q,w./beta)
    end
    m=length(Q);H=zeros(m,m);asym=0.;defect=0.
    for i in 1:m,j in i:m
        x,y=dot(Q[i],AQ[j]),dot(Q[j],AQ[i]);asym=max(asym,abs(x-y));H[i,j]=H[j,i]=x
        j>i+1&&(defect=max(defect,abs(x)))
    end
    oo=orth(Q);tol=128n*m*EPS;isfinite(oo)&&oo<=tol&&asym<=tol||throw(ArgumentError("unresolved Krylov basis"))
    e=symmetric_eigen(H);ritz=e.values;Y=e.vectors;QY=[[dot([q[i] for q in Q],Y[:,j]) for i in 1:n] for j in 1:m]
    rorth=orth(QY);isfinite(rorth)&&rorth<=tol||throw(ArgumentError("unresolved Ritz vectors"))
    residual=[norm([dot(S[i,:],q,-ritz[j],q[i]) for i in 1:n]) for (j,q) in enumerate(QY)];rnorm=norm.(QY);values=ritz.*scale;near=residual./rnorm
    all(isfinite,values)&&all(i->ritz[i]==0||abs(values[i])>=floatmin(Float64),1:m)&&all(isfinite,near)||throw(ArgumentError("unresolved physical Ritz value"))
    (scale=scale,basisDimension=m,basis=hcat(Q...),projected=H,betas=betas,terminalBeta=beta,breakdownThreshold=threshold,stopReason=stop,basisOrthogonality=oo,projectedAsymmetry=asym,tridiagonalDefect=defect,
    values=values,valuesScaled=ritz,ritzVectors=hcat(QY...),ritzOrthogonality=rorth,ritzVectorNorms=rnorm,residualNormsScaled=residual,spectralNeighborhoodScaled=near)
end
end
