module StochasticReference
export dyadic_increment_certificate, paired_gbm_dyadic, dyadic_importance_estimate
const S=1024
function integer(x,l,u)
    x isa Integer && !(x isa Bool) && l<=x<=u || throw(ArgumentError("invalid integer tick or size"))
    Int(x)
end
function vec(v,m,l,u)
    (v isa AbstractVector||v isa Tuple)&&1<=length(v)<=m||throw(ArgumentError("invalid vector"))
    [integer(x,l,u) for x in v]
end
function coarse(v,b)
    b=integer(b,1,length(v));length(v)%b==0||throw(ArgumentError("block must divide path length"))
    [sum(v[i:i+b-1]) for i in 1:b:length(v)]
end
function trace(v)
    w=0;q=0;l=0;r=0;path=[0]
    for d in v;l+=w*d;q+=d*d;w+=d;r+=w*d;push!(path,w);end
    (increments=copy(v),path=path,quadraticVariation=q,leftIntegral=l,rightIntegral=r,twiceMidpointIntegral=l+r)
end
function dyadic_increment_certificate(d,b)
    d=vec(d,4096,-8192,8192);(fine=trace(d),coarse=trace(coarse(d,b)))
end
function factor(m,s,t,d,milstein)
    m,s,t,d,b=Int128.((m,s,t,d,S));b2=b*b;a=b2+m*t+s*d
    milstein ? Float64(2*b2*a+s*s*(d*d-t*b))/Float64(2*b2*b2) : Float64(a)/Float64(b2)
end
function state(x,f)
    (x==0||f==0)&&return 0.0
    y=x*f;isfinite(y)&&abs(y)>=floatmin(Float64)||throw(ArgumentError("nonzero step leaves normal finite range"));y
end
function integrate(x,m,s,t,v)
    e=[x];mi=[x]
    for d in v;push!(e,state(e[end],factor(m,s,t,d,false)));push!(mi,state(mi[end],factor(m,s,t,d,true)));end
    (euler=e,milstein=mi)
end
function paired_gbm_dyadic(x0,m,s,dt,d,b)
    x0=integer(x0,0,10^6);m=integer(m,-2048,2048);s=integer(s,0,2048);dt=integer(dt,1,1024)
    d=vec(d,512,-8192,8192);b=integer(b,1,length(d));c=coarse(d,b);t=dt*length(d)
    t<=65536||throw(ArgumentError("time horizon exceeds 64"))
    x=x0/S;w=sum(d);g=(2*S*(m*t+s*w)-s*s*t)/(2*S^3)
    exact=x==0 ? 0.0 : abs(g)<=700 ? x*exp(g) : exp(log(x)+g)
    x==0||(isfinite(exact)&&exact>=floatmin(Float64))||throw(ArgumentError("exact nonzero path leaves normal finite range"))
    (fine=integrate(x,m,s,dt,d),coarse=integrate(x,m,s,dt*b,c),exactFinal=exact,time=t/S,terminalBrownian=w/S,logGrowth=g)
end
function fraction(p,q)
    g=gcd(p,q);[p÷g,q÷g]
end
function dyadic_importance_estimate(y,w)
    y=vec(y,128,-8192,8192);w=vec(w,128,0,8192);length(y)==length(w)||throw(ArgumentError("sample length mismatch"))
    n=length(y);z=y.*w;Z=sum(z);W=sum(w);W2=sum(w.*w);Q=sum(Int128(a)*a for a in z)
    v=n==1 ? nothing : Float64(Int128(n)*Q-Int128(Z)*Z)/Float64(Int128(n)*(n-1)*S^4)
    (ordinary=fraction(Z,n*S*S),selfNormalized=W==0 ? nothing : fraction(Z,S*W),effectiveSize=W==0 ? nothing : fraction(W*W,W2),meanWeight=fraction(W,n*S),sampleVariance=v,standardError=v===nothing ? nothing : sqrt(v/n))
end
end
