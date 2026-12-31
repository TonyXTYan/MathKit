module NumericalGP
export covariance_kernel,gaussian_process_condition,gaussian_prior_draw,gaussian_posterior_draw
const EPS=eps(Float64)
function realnum(x,lo,hi)
    x isa Real&&!(x isa Bool)&&lo<=x<=hi||throw(ArgumentError("real domain"))
    v=Float64(x);isfinite(v)&&lo<=v<=hi&&(x==0||v!=0)||throw(ArgumentError("real domain"));v
end
seq(a)=a isa AbstractVector||a isa Tuple
function points(a,kind,d=nothing)
    seq(a)&&1<=length(a)<=32||throw(ArgumentError("point count"));lim=kind=="linear" ? 1. : 1e6
    q=Vector{Float64}[]
    for r in a
        seq(r)&&1<=length(r)<=4||throw(ArgumentError("coordinate shape"))
        v=Float64[realnum(x,-lim,lim) for x in r]
        if kind=="linear"&&any(x->x!=0&&abs(x)<2.0^-200,v);throw(ArgumentError("feature magnitude under resolution"));end
        push!(q,v)
    end
    d=d===nothing ? length(q[1]) : d
    all(r->length(r)==d,q)||throw(ArgumentError("coordinate dimension"));q
end
function model(kind,l,var)
    kind in ("rbf","matern12","matern32","linear")||throw(ArgumentError("kernel kind"))
    l=realnum(l,1e-6,1e6);kind=="linear"&&l!=1&&throw(ArgumentError("linear kernel length must be 1"))
    (kind=kind,length=l,variance=realnum(var,1e-100,1e100))
end
function esum(a)
    e=Float64[]
    for x in a
        q=x;out=Float64[]
        for v in e;t=q+v;b=t-q;l=(q-(t-b))+(v-b);l!=0&&push!(out,l);q=t;end
        q!=0&&push!(out,q);e=out
    end
    foldl(+,e;init=0.)
end
function dot2(a,b,offset=0.,sign=1.)
    t=Float64[offset]
    for (x,y) in zip(a,b);z=sign*y;p=x*z;push!(t,p,fma(x,z,-p));end
    esum(t)
end
function logkernel(a,b,m)
    d=foldl(hypot,((x-y)/m.length for (x,y) in zip(a,b));init=0.)
    m.kind=="rbf"&&return -.5*d*d
    m.kind=="matern12"&&return -d
    r=sqrt(3.)*d;log1p(r)-r
end
kernel(a,b,m)=m.kind=="linear" ? dot2(a,b) : exp(logkernel(a,b,m))
function physical(a,b,m)
    m.kind=="linear"&&return dot2(a,b)*m.variance
    l=logkernel(a,b,m);v=exp(l);v>=2.0^-900 ? v*m.variance : exp(log(m.variance)+l)
end
matrix(a,b,m)=[[kernel(x,y,m) for y in b] for x in a]
unresolvedtail(a,b,m)=m.kind!="linear"&&any(kernel(x,y,m)<2.0^-900&&physical(x,y,m)>0 for x in a for y in b)
scale(A,v)=[r.*v for r in A]
function covariance_kernel(first,second,kind,length,variance=1)
    m=model(kind,length,variance);a=points(first,kind);b=points(second,kind,Base.length(a[1]));[[physical(x,y,m) for y in b] for x in a]
end
failure(q)=(resolved=false,reason=q)
function chol(A)
    n=length(A);L=[zeros(n) for _=1:n];scale=maximum(A[i][i] for i=1:n);guard=64*n*EPS;minp=Inf
    scale>0||return failure("nonpositive or unresolved pivot")
    for i=1:n,j=1:i
        s=dot2(L[i][1:j-1],L[j][1:j-1],A[i][j],-1.)
        if i==j
            s>guard*scale||return failure("nonpositive or unresolved pivot");minp=min(minp,s);L[i][j]=sqrt(s)
        else;L[i][j]=s/L[j][j];end
    end
    defect=maximum(abs(dot2(L[i],L[j],A[i][j],-1.))/scale for i=1:n,j=1:n)
    defect<=guard||return failure("factor residual unresolved")
    (resolved=true,L=L,minPivotRelative=minp/scale,reconstructionResidual=defect)
end
function forward(L,b)
    x=Float64[]
    for i in eachindex(b);push!(x,dot2(L[i][1:i-1],x,b[i],-1.)/L[i][i]);end
    x
end
function backward(L,b)
    n=length(b);x=zeros(n)
    for i=n:-1:1;x[i]=dot2(x[i+1:end],[r[i] for r in L[i+1:end]],b[i],-1.)/L[i][i];end
    x
end
norminf(a)=maximum(abs,a)
matrixnorm(A)=maximum(esum(abs.(r)) for r in A)
function inversenorm(L)
    n=length(L);cols=[backward(L,forward(L,Float64[i==j for j=1:n])) for i=1:n];matrixnorm([[c[i] for c in cols] for i=1:n])
end
function residual(A,x,b)
    den=matrixnorm(A)*norminf(x)+norminf(b);num=maximum(abs(dot2(r,x,v,-1.)) for (r,v) in zip(A,b))
    den==0 ? 0. : num/den
end
function scaled(a,n,s)
    seq(a)&&length(a)==n||throw(ArgumentError("vector shape"));q=Float64[]
    for x in a
        x=realnum(x,-floatmax(Float64),floatmax(Float64));v=realnum(x/s,-1e6,1e6)
        x!=0&&abs(v)<2.0^-200&&throw(ArgumentError("scaled vector magnitude under resolution"));push!(q,v)
    end
    q
end
function prepare(train,y,test,m,noise)
    a=points(train,m.kind);b=points(test,m.kind,length(a[1]));n=length(a);t=length(b);s=sqrt(m.variance);obs=scaled(y,n,s);noise=realnum(noise,0.,floatmax(Float64));eta=realnum(noise/m.variance,2.0^-40,2.0^20)
    (unresolvedtail(a,a,m)||unresolvedtail(a,b,m)||unresolvedtail(b,b,m))&&return failure("normalized covariance tail under resolution")
    A=matrix(a,a,m);C=matrix(a,b,m);B=matrix(b,b,m)
    for i=1:n;A[i][i]+=eta;end
    f=chol(A);f.resolved||return f;L=f.L;z=forward(L,obs);alpha=backward(L,z);v=[forward(L,[r[j] for r in C]) for j=1:t];guard=64*n*EPS
    beta=[backward(L,r) for r in v];anorm=matrixnorm(A);condition=guard*anorm*inversenorm(L);condition<=1e-3||return failure("conditioning unresolved")
    back=residual(A,alpha,obs)
    for j=1:t;back=max(back,residual(A,beta[j],[r[j] for r in C]));end
    back<=guard||return failure("solve residual unresolved")
    post=[zeros(t) for _=1:t];sens=0.
    for i=1:t,j=1:i
        d=dot2(v[i],v[j],B[i][j],-1.)
        if i==j
            source=B[i][i];loss=dot2(v[i],v[i]);source==0&&loss==0&&continue
            d>0||return failure("posterior variance unresolved");q=guard*(source+loss)/d;q<=1e-3||return failure("posterior variance cancellation unresolved");sens=max(sens,q)
        end
        post[i][j]=post[j][i]=d
    end
    normalizedMean=[dot2(r,z) for r in v];alphaNorm=norminf(alpha);obsNorm=norminf(obs);meanSensitivity=0.
    for j=1:t;bn=esum(abs.(beta[j]));cn=esum(abs(r[j]) for r in C);estimate=guard*(bn*anorm*alphaNorm+cn*alphaNorm+bn*obsNorm);meanSensitivity=max(meanSensitivity,estimate/max(abs(normalizedMean[j]),sqrt(post[j][j]),2.0^-200));end
    meanSensitivity<=1e-3||return failure("posterior mean conditioning unresolved");mean=normalizedMean.*s;latent=scale(post,m.variance);lv=[latent[i][i] for i=1:t];ov=[esum([x,noise]) for x in lv]
    quad=dot2(z,z);ll=-.5*(quad+2*esum(log(L[i][i]) for i=1:n)+n*(log(m.variance)+log(2*pi)));likelihood=condition*(1+quad+n)/max(1,abs(ll));likelihood<=1e-3||return failure("likelihood conditioning unresolved")
    publicResult=(resolved=true,mean=mean,latentCovariance=latent,latentVariance=lv,observationVariance=ov,logMarginalLikelihood=ll,minPivotRelative=f.minPivotRelative,reconstructionResidual=f.reconstructionResidual,solveResidual=back,varianceSensitivity=sens,conditionIndicator=condition,meanSensitivity=meanSensitivity,likelihoodSensitivity=likelihood,noiseRatio=eta)
    (resolved=true,post=post,publicResult=publicResult)
end
function gaussian_process_condition(train,y,test,kind,len,var,noise)
    r=prepare(train,y,test,model(kind,len,var),noise);r.resolved ? r.publicResult : r
end
function draw(B,mean,var,normals)
    z=scaled(normals,length(B),1.);f=chol(B);f.resolved||return f;s=sqrt(var)
    (resolved=true,draw=[esum([mean[i],dot2(r,z)*s]) for (i,r) in enumerate(f.L)],minPivotRelative=f.minPivotRelative,reconstructionResidual=f.reconstructionResidual)
end
function gaussian_prior_draw(at,kind,len,var,normals)
    m=model(kind,len,var);a=points(at,kind);draw(matrix(a,a,m),zeros(length(a)),m.variance,normals)
end
function gaussian_posterior_draw(train,y,test,kind,len,var,noise,normals)
    seq(test)||throw(ArgumentError("test point shape"));scaled(normals,length(test),1.);m=model(kind,len,var);r=prepare(train,y,test,m,noise);r.resolved ? draw(r.post,r.publicResult.mean,m.variance,normals) : r
end
end
