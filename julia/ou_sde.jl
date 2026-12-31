module OuSde
include("continuous_probability.jl")
using .ContinuousProbability: continuous_samples
export ou_coefficients,ou_moments,brownian_trace,seeded_brownian,ou_coupled_step,coupled_ou_path,seeded_ou_path,ou_ensemble,gbm_drift_conversion
const INPUT_MIN=2.0^-350
const STATE_MIN=2.0^-450
const MOD=Int(2)^32
function realnum(x,lo,hi,min=0)
    x isa Real&&!(x isa Bool)&&lo<=x<=hi&&(x==0||abs(x)>=min)||throw(ArgumentError("real domain"))
    v=Float64(x);isfinite(v)&&lo<=v<=hi&&(v==0||abs(v)>=min)||throw(ArgumentError("real domain"));v==0 ? 0. : v
end
function count(n,lo,hi)
    n isa Integer&&!(n isa Bool)&&lo<=n<=hi||throw(ArgumentError("integer domain"));Int(n)
end
timeval(dt)=realnum(dt,0,64,2.0^-20)
rate(k)=realnum(k,0,64,2.0^-40)
state(x)=realnum(x,-1e100,1e100,STATE_MIN)
function vector(a,limit)
    (a isa AbstractVector||a isa Tuple)&&1<=length(a)<=limit||throw(ArgumentError("normal vector shape"));Float64[realnum(x,-8,8,INPUT_MIN) for x in a]
end
function blocksize(b,n)
    b=count(b,1,n);n%b==0||throw(ArgumentError("block must divide steps"));b
end
function grow(e,x)
    q=x;out=Float64[]
    for v in e
        t=q+v;b=t-q;low=(q-(t-b))+(v-b);low!=0&&push!(out,low);q=t
    end
    q!=0&&push!(out,q);out
end
total(e)=foldl(+,e;init=0.)
function esum(xs)
    e=Float64[];for v in xs;e=grow(e,v);end;total(e)
end
function addprod(e,a,b)
    (a==0||b==0)&&return e
    p=a*b;isfinite(p)&&abs(p)>=floatmin(Float64)||throw(ArgumentError("product unresolved"));grow(grow(e,fma(a,b,-p)),p)
end
function combine(pairs)
    e=Float64[];for (a,b) in pairs;e=addprod(e,a,b);end;total(e)
end
function trace(d,b)
    e=Float64[];q=Float64[];p=[0.]
    for v in d;e=grow(e,v);q=addprod(q,v,v);push!(p,total(e));end
    c=Float64[];cp=[0.];cq=Float64[]
    for i=1:b:length(d)
        v=esum(d[i:i+b-1]);push!(c,v);cq=addprod(cq,v,v);push!(cp,p[i+b])
    end
    (fine=(increments=copy(d),path=p,quadraticVariation=total(q)),coarse=(increments=c,path=cp,quadraticVariation=total(cq)))
end
function brownian_trace(normals,dt,block)
    z=vector(normals,4096);dt=timeval(dt);b=blocksize(block,length(z));dt*length(z)<=64||throw(ArgumentError("time horizon"))
    merge((time=dt*length(z),dt=dt,block=b),trace([state(sqrt(dt)*v) for v in z],b))
end
function seeded_brownian(seed,n,dt,block)
    seed=count(seed,0,MOD-1);n=count(n,1,4096);dt=timeval(dt);b=blocksize(block,n);dt*n<=64||throw(ArgumentError("time horizon"))
    r=continuous_samples("normal",seed,n);merge(brownian_trace(r.values,dt,b),(seed=r.seed,normals=r.values))
end
function coeff(k,dt)
    h=k*dt;h<=64||throw(ArgumentError("k*dt exceeds 64"))
    h==0&&return (h=h,decay=1.,relaxation=0.,c=1.,v=1.,s=0.,integralVariance=dt,covariance=dt,conditionalVariance=0.)
    decay=exp(-h);r=-expm1(-h);c=r/h;v=-expm1(-2h)/(2h)
    if h<=1
        term=1/12;series=term
        for n=2:31
            term*=h*h*(2*n)/((2*n-2)*(2*n+2)*(2*n+1));series+=term
            term<=2e-16*series&&break
        end
        s=h*sqrt(decay*series)
    else;s=sqrt(v-c*c);end
    s>0&&isfinite(s)||throw(ArgumentError("conditional OU covariance unresolved"))
    (h=h,decay=decay,relaxation=r,c=c,v=v,s=s,integralVariance=dt*v,covariance=dt*c,conditionalVariance=dt*s*s)
end
ou_coefficients(k,dt)=coeff(rate(k),timeval(dt))
params(x,k,t,s)=(state(x),rate(k),realnum(t,-1e6,1e6,INPUT_MIN),realnum(s,0,1000,INPUT_MIN))
function exact(x,t,s,a,i)
    r=a.relaxation
    state(a.h<=.5 ? combine(((1.,x),(r,t),(-r,x),(s,i))) : combine(((a.decay,x),(r,t),(s,i))))
end
euler(x,t,s,a,d)=state(combine(((1.,x),(a.h,t),(-a.h,x),(s,d))))
function ou_moments(x,k,t,s,dt)
    x,k,t,s=params(x,k,t,s);a=coeff(k,timeval(dt));merge((mean=exact(x,t,0.,a,0.),variance=s*s*a.integralVariance),a)
end
function noise(a,dt,z,b)
    rt=sqrt(dt);state(rt*z),state(combine(((rt*a.c,z),(rt*a.s,b))))
end
function ou_coupled_step(x,k,t,s,dt,z,b)
    x,k,t,s=params(x,k,t,s);dt=timeval(dt);z=realnum(z,-8,8,INPUT_MIN);b=realnum(b,-8,8,INPUT_MIN);a=coeff(k,dt);d,i=noise(a,dt,z,b)
    merge((dw=d,integral=i,exact=exact(x,t,s,a,i),euler=euler(x,t,s,a,d)),a)
end
function pathinputs(x,k,t,s,dt,n,b)
    x,k,t,s=params(x,k,t,s);dt=timeval(dt);b=blocksize(b,n);T=dt*n
    T<=64&&k*T<=64||throw(ArgumentError("time or k*time exceeds 64"));x,k,t,s,dt,b
end
function path(x,k,t,s,dt,z,bs,b)
    a=coeff(k,dt);ac=coeff(k,dt*b);d=Float64[];ints=Float64[];ep=[x];em=[x]
    for (v,w) in zip(z,bs)
        dw,i=noise(a,dt,v,w);push!(d,dw);push!(ints,i);push!(ep,exact(ep[end],t,s,a,i));push!(em,euler(em[end],t,s,a,dw))
    end
    brown=trace(d,b);ce=[x];cm=[x];ci=Float64[]
    for j=1:b:length(ints)
        i=0.;for v in ints[j:j+b-1];i=state(combine(((a.decay,i),(1.,v))));end
        push!(ci,i);push!(ce,exact(ce[end],t,s,ac,i));push!(cm,euler(cm[end],t,s,ac,brown.coarse.increments[(j-1)÷b+1]))
    end
    (time=dt*length(z),dt=dt,block=b,brownian=brown,fine=(integrals=ints,exact=ep,euler=em),coarse=(integrals=ci,exact=ce,euler=cm),exactFinal=ep[end],coarseExactFinal=ce[end])
end
function coupled_ou_path(x,k,t,s,dt,z,bs,b)
    z=vector(z,1024);bs=vector(bs,1024);length(z)==length(bs)||throw(ArgumentError("normal length mismatch"))
    x,k,t,s,dt,b=pathinputs(x,k,t,s,dt,length(z),b);path(x,k,t,s,dt,z,bs,b)
end
function paired(seed,n)
    r=continuous_samples("normal",seed,2*n);r.values[1:2:end],r.values[2:2:end],r.seed
end
function seeded_ou_path(x,k,t,s,dt,seed,n,b)
    seed=count(seed,0,MOD-1);n=count(n,1,1024);x,k,t,s,dt,b=pathinputs(x,k,t,s,dt,n,b)
    z,bs,seed=paired(seed,n);merge(path(x,k,t,s,dt,z,bs,b),(seed=seed,normals=z,bridges=bs))
end
function stats(xs)
    n=length(xs);scale=maximum(abs,xs)
    scale==0&&return (mean=0.,rmse=0.,se=n==1 ? nothing : 0.,sampleVariance=n==1 ? nothing : 0.,rmseSe=nothing)
    q=(xs./scale).^2;qb=esum(q)/n;qo=((abs.(xs).-abs(xs[1]))./scale).*((abs.(xs).+abs(xs[1]))./scale);qm=esum(qo)/n;qv=n==1 ? nothing : esum((qo.-qm).^2)/(n-1)
    off=xs.-xs[1];os=maximum(abs,off);sv=se=nothing
    if n>1
        if os==0;sv=se=0.
        else;v=off./os;m=esum(v)/n;vn=esum((v.-m).^2)/(n-1);sv=os*os*vn;se=os*sqrt(vn/n);end
    end
    (mean=os<=abs(xs[1])/2 ? xs[1]+esum(off)/n : esum(xs)/n,rmse=scale*sqrt(qb),se=se,sampleVariance=sv,rmseSe=qv===nothing||qb==0 ? nothing : scale*sqrt(qv/n)/(2sqrt(qb)))
end
function ou_ensemble(x,k,t,s,dt,seed,n,blocks,repetitions)
    seed=count(seed,0,MOD-1);n=count(n,1,1024);repetitions=count(repetitions,1,512);2*n*repetitions<=16384||throw(ArgumentError("draw budget"))
    (blocks isa AbstractVector||blocks isa Tuple)&&1<=length(blocks)<=8||throw(ArgumentError("blocks shape"));blocks=[blocksize(b,n) for b in blocks];length(unique(blocks))==length(blocks)||throw(ArgumentError("duplicate blocks"))
    x,k,t,s,dt,_=pathinputs(x,k,t,s,dt,n,blocks[1]);errors=[Float64[] for b in blocks];ex=Float64[]
    for _=1:repetitions
        z,bs,seed=paired(seed,n)
        for (j,b) in enumerate(blocks)
            f=path(x,k,t,s,dt,z,bs,b);j==1&&push!(ex,f.exactFinal);push!(errors[j],f.coarse.euler[end]-f.exactFinal)
        end
    end
    v=stats(ex);a=ou_moments(x,k,t,s,dt*n);levels=[begin q=stats(e);(block=b,dt=b*dt,strongRmse=q.rmse,meanError=q.mean,weakSe=q.se,rmseSe=q.rmseSe) end for (b,e) in zip(blocks,errors)]
    (seed=seed,count=repetitions,exactMean=a.mean,exactVariance=a.variance,sampleMean=v.mean,sampleVariance=v.sampleVariance,sampleMeanSe=v.se,levels=levels)
end
function gbm_drift_conversion(drift,sigma,convention)
    drift=realnum(drift,-64,64,INPUT_MIN);sigma=realnum(sigma,0,8,INPUT_MIN);convention in ("ito","stratonovich")||throw(ArgumentError("unknown convention"));c=sigma*sigma/2
    (itoDrift=convention=="ito" ? drift : combine(((1.,drift),(sigma,sigma/2))),stratonovichDrift=convention=="stratonovich" ? drift : combine(((1.,drift),(-sigma,sigma/2))),correction=c)
end
end
