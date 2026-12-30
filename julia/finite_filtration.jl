module FiniteFiltration
export finite_conditional_mean_exact, finite_filtration_certificate, exponential_distribution_reference, exponential_quantile_reference, geometric_distribution_reference
const BOUND=10^6
function integer(x,l,u)
    x isa Integer && !(x isa Bool) && l<=x<=u || throw(ArgumentError("invalid exact integer"))
    Int(x)
end
seq(x)=(x isa AbstractVector || x isa Tuple) ? x : throw(ArgumentError("expected vector or tuple"))
function row(x,n,l,u)
    length(seq(x))==n||throw(ArgumentError("invalid row shape"))
    [integer(v,l,u) for v in x]
end
function weights(w)
    1<=length(seq(w))<=128||throw(ArgumentError("invalid outcome count"))
    row(w,length(w),1,BOUND)
end
function fraction(p,q)
    g=gcd(p,q);[p÷g,q÷g]
end
mean(w,v)=fraction(sum(w.*v),sum(w))
function conditional(w,v,p)
    m=zeros(Int,length(w));s=copy(m)
    for i in eachindex(w)
        j=p[i]+1;m[j]+=w[i];s[j]+=w[i]*v[i]
    end
    [fraction(s[j+1],m[j+1]) for j in p]
end
function finite_conditional_mean_exact(w,v,p)
    w=weights(w);n=length(w);conditional(w,row(v,n,-BOUND,BOUND),row(p,n,0,n-1))
end
function measurable(p,v)
    seen=Dict{Int,eltype(v)}()
    for (a,b) in zip(p,v)
        haskey(seen,a)&&seen[a]!=b&&return false
        seen[a]=b
    end
    true
end
function certificates(w,P,X,refining)
    adapted=all(measurable(p,v) for (p,v) in zip(P,X))
    next=[conditional(w,X[t+1],P[t]) for t in 1:length(P)-1]
    martingale=refining&&adapted&&all(all(d==1&&n==x for ((n,d),x) in zip(a,b)) for (a,b) in zip(next,X))
    adapted,martingale,next
end
function finite_filtration_certificate(w,partitions,values,stops)
    w=weights(w);n=length(w);T=length(seq(partitions))
    1<=T<=32&&length(seq(values))==T||throw(ArgumentError("invalid process shape"))
    P=[row(p,n,0,n-1) for p in partitions];X=[row(v,n,-BOUND,BOUND) for v in values];tau=row(stops,n,0,T-1)
    refining=all(measurable(P[t],P[t-1]) for t in 2:T)
    events=all(measurable(P[t],[s<=t-1 for s in tau]) for t in 1:T)
    adapted,martingale,next=certificates(w,P,X,refining)
    stopped=[[X[min(s+1,t)][i] for (i,s) in enumerate(tau)] for t in 1:T]
    sa,sm,_=certificates(w,P,stopped,refining)
    (refining=refining,adapted=adapted,martingale=martingale,stoppingTime=refining&&events,nextMeans=next,stopped=stopped,
      stoppedAdapted=sa,stoppedMartingale=sm,initialExpectation=mean(w,X[1]),terminalExpectation=mean(w,X[end]),stoppedExpectation=mean(w,stopped[end]))
end
function realparam(x,l,u)
    x isa Real && !(x isa Bool) && isfinite(x) && l<=x<=u || throw(ArgumentError("invalid real parameter"))
    y=Float64(x);isfinite(y)&&y==x&&l<=y<=u||throw(ArgumentError("invalid rounded parameter"));y==0 ? 0.0 : y
end
function non_tiny(x)
    x!=0 && abs(x)<1e-100 && throw(ArgumentError("outside supported scale"))
    x
end
rate(r)=realparam(r,1e-100,1e100)
function exponential_distribution_reference(r,x)
    r=rate(r);x=non_tiny(realparam(x,-1e100,1e100));m=1/r;v=m*m
    x<0&&return (pdf=0.0,cdf=0.0,survival=1.0,logPdf=nothing,logSurvival=0.0,mean=m,variance=v)
    z=r*x;lp=log(r)-z;s=exp(-z);pdf=s>=floatmin(Float64) ? r*s : exp(lp)
    (pdf=pdf,cdf=z==0 ? 0.0 : -expm1(-z),survival=s,logPdf=lp,logSurvival=z==0 ? 0.0 : -z,mean=m,variance=v)
end
function exponential_quantile_reference(r,u)
    r=rate(r);u=non_tiny(realparam(u,0,1));u==1&&throw(ArgumentError("finite quantile requires u<1"))
    u==0 ? 0.0 : -log1p(-u)/r
end
function geometric_distribution_reference(p,k)
    p=realparam(p,1e-100,1);k=integer(k,0,10^6);q=1-p;m=q/p;v=m/p
    p==1&&return (pmf=k==0 ? 1.0 : 0.0,cdf=1.0,survival=0.0,logPmf=k==0 ? 0.0 : nothing,logSurvival=nothing,mean=m,variance=v)
    lq=log1p(-p);ls=(k+1)*lq;lp=log(p)+k*lq;f=exp(k*lq)
    (pmf=f>=floatmin(Float64) ? p*f : exp(lp),cdf=-expm1(ls),survival=exp(ls),logPmf=lp,logSurvival=ls,mean=m,variance=v)
end
end
