module FiniteCumulantTilt
export finite_cumulant,finite_tilt_for_mean
const EPS=eps(Float64);const MIN_THETA=1e-140
bounded(x,a,b)=x isa Integer && !(x isa Bool) && a<=x<=b ? Int64(x) : throw(ArgumentError("bounded integer"))
function finite_real(x,a,b)
    (x isa Integer || x isa Union{Float16,Float32,Float64}) && !(x isa Bool) && a<=x<=b || throw(ArgumentError("bounded finite real"))
    y=Float64(x);isfinite(y)&&a<=y<=b||throw(ArgumentError("bounded finite real"));y
end
function csum(xs)
    s=0.;c=0.
    for v in xs
        t=s+v;c+=abs(s)>=abs(v) ? (s-t)+v : (v-t)+s;s=t
    end
    s+c
end
seq(x)=x isa AbstractVector || x isa Tuple
function prepare(values,weights)
    seq(values)&&seq(weights)&&length(values)==length(weights)&&1<=length(values)<=64 || throw(ArgumentError("1..64 weighted support entries"))
    m=Dict{Int64,Int64}()
    for (xx,ww) in zip(values,weights)
        x=bounded(xx,-1000,1000);w=bounded(ww,0,1000000)
        w!=0 && (m[x]=get(m,x,0)+w)
    end
    isempty(m)&&throw(ArgumentError("positive total weight"))
    xs=sort!(collect(keys(m)));ws=[m[x] for x in xs];total=sum(ws);num=sum(x*w for (x,w) in zip(xs,ws));mean=num/total;g=gcd(num,total);span=Float64(last(xs)-first(xs));limit=span!=0 ? min(64.,500/span) : 64.;z=[(x*total-num)/total for x in xs]
    (;xs,ws,total,num,mean,span,limit,rational=(num÷g,total÷g),z)
end
function exp_residual(u)
    abs(u)>0.5 && return expm1(u)-u
    term=u*u/2;s=term
    for k in 3:28;term*=u/k;s+=term;end
    s
end
function kl_factor(u)
    abs(u)>0.5 && return exp(u)*u-expm1(u)
    term=u*u/2;s=term
    for k in 3:28;term*=u/k;s+=(k-1)*term;end
    s
end
function exact_mean_equal(p,x)
    dy=x*2^26;isinteger(dy)&&Int128(dy)*Int128(p.total)==Int128(p.num)*Int128(2)^26
end
function exact_mean_offset(p,x)
    split=134217729.;b=Float64(p.total);prod=x*b;ca=split*x;cb=split*b;ah=ca-(ca-x);al=x-ah;bh=cb-(cb-b);bl=b-bh
    err=((ah*bh-prod)+ah*bl+al*bh)+al*bl;((prod-p.num)+err)/b
end
function evaluate(p,theta)
    theta=finite_real(theta,-p.limit,p.limit);theta!=0&&abs(theta)<MIN_THETA&&throw(ArgumentError("nonzero tilt under-resolution"))
    anchor=theta>=0 ? last(p.xs) : first(p.xs);anchorBase=(anchor*p.total-p.num)/p.total;d=Float64.(p.xs.-anchor);t=theta.*p.z;m=theta*anchorBase
    normalized=[w*exp(theta*x) for (w,x) in zip(p.ws,d)];den=csum(normalized);probabilities=normalized./den
    anchorOffset=csum(v*x for (v,x) in zip(normalized,d))/den;variance=csum(v*(x-anchorOffset)^2 for (v,x) in zip(normalized,d))/den
    if m<=32
        delta=csum(w*exp_residual(u) for (w,u) in zip(p.ws,t))/p.total
        centeredCgf=log1p(delta);meanShift=csum(w*z*expm1(u) for (w,z,u) in zip(p.ws,p.z,t))/p.total/(1+delta);logs=t.-centeredCgf
    else
        lognorm=log(den/p.total);centeredCgf=m+lognorm;meanShift=anchorBase+anchorOffset;logs=theta.*d.-lognorm
    end
    cgf=theta*p.mean+centeredCgf;mean=theta!=0&&abs(anchorOffset)<0.25*p.span ? anchor+anchorOffset : p.mean+meanShift
    rate=csum(w*kl_factor(u) for (w,u) in zip(p.ws,logs))/p.total;logProbabilities=[probabilities[i]>=0.5 ? -log1p(csum(normalized[j] for j in eachindex(normalized) if j!=i)/normalized[i]) : log(p.ws[i]/p.total)+logs[i] for i in eachindex(normalized)]
    all(isfinite,(centeredCgf,cgf,meanShift,mean,variance,rate,probabilities...,logProbabilities...))&&min(centeredCgf,variance,rate)>=0||throw(ArgumentError("numerical tilt unresolved"))
    (;support=copy(p.xs),weights=copy(p.ws),baseMean=p.mean,baseMeanRational=p.rational,theta,thetaLimit=p.limit,centeredCgf,cgf,cgfRelativeResolved=abs(cgf)>1024EPS*(abs(theta*p.mean)+centeredCgf),mean,meanShift,meanRelativeResolved=abs(mean)>1024EPS*(abs(p.mean)+abs(meanShift)),variance,rate,probabilities,logProbabilities,anchor,anchorOffset)
end
finite_cumulant(values,weights,theta)=evaluate(prepare(values,weights),theta)
function finite_tilt_for_mean(values,weights,target)
    p=prepare(values,weights);target=finite_real(target,-1000,1000);lx=first(p.xs);hx=last(p.xs);tol=128EPS*max(1,p.span);shift=exact_mean_offset(p,target)
    empty(status)=(;status,target,theta=nothing,rate=nothing,meanResidual=nothing,meanTolerance=tol,bracket=nothing)
    (target<lx||target>hx)&&return empty("outside-support")
    exact_mean_equal(p,target)&&return (;status="base-mean",target,theta=0.,rate=0.,meanResidual=0.,meanTolerance=tol,bracket=(0.,0.),state=evaluate(p,0.))
    if target==lx||target==hx
        w=target==lx ? first(p.ws) : last(p.ws)
        return (;status="endpoint",target,theta=nothing,direction=target==lx ? -1 : 1,rate=log1p((p.total-w)/w),meanResidual=0.,meanTolerance=tol,bracket=nothing)
    end
    (abs(shift)<=tol||min(target-lx,hx-target)<=tol)&&return empty("unresolved-target")
    near=abs(shift)>0.25*p.span;diff(s)=near ? s.anchorOffset-(target-s.anchor) : s.meanShift-shift
    lo,hi=shift>0 ? (0.,p.limit) : (-p.limit,0.);dl=diff(evaluate(p,lo));du=diff(evaluate(p,hi))
    (dl>tol||du< -tol)&&return empty("tilt-limit")
    (abs(dl)<=tol||abs(du)<=tol)&&return empty("unresolved-target")
    best=nothing;error=Inf;iterations=0
    for k in 1:160
        iterations=k;mid=lo+(hi-lo)/2;(mid==lo||mid==hi)&&break
        state=evaluate(p,mid);residual=diff(state)
        if abs(residual)<error;best=state;error=abs(residual);end
        if residual==0;lo=hi=mid;break;end
        if residual<0;lo=mid;else;hi=mid;end
        hi-lo<=8EPS*max(abs(lo),abs(hi))&&break
    end
    (best===nothing||error>tol)&&return empty("unresolved-target")
    (;status="resolved",target,theta=best.theta,rate=best.rate,meanResidual=error,meanTolerance=tol,bracket=(min(lo,best.theta),max(hi,best.theta)),iterations,state=best)
end
end
