"""Bounded continuous/discrete probability and standardized estimator reference."""
module ContinuousProbability
include("probability.jl")
using .Probability: next_seed
export normal_law, normal_quantile, poisson_law, poisson_quantile, open_uniform, continuous_samples, mean_coverage
const MOD=Int(2)^32
const SQRT2PI=sqrt(2pi)
function realnum(x,lo,hi)
    x isa Real && !(x isa Bool) && lo<=x<=hi || throw(ArgumentError("outside supported real domain"))
    a=Float64(x);isfinite(a)&&lo<=a<=hi || throw(ArgumentError("outside supported binary64 domain"));a
end
function count(n,lo,hi)
    n isa Integer && !(n isa Bool) && lo<=n<=hi || throw(ArgumentError("outside supported integer domain"));Int(n)
end
function prob(p)
    p=realnum(p,1e-300,1.0);p<1 || throw(ArgumentError("probability must be less than 1"));p
end
function central(z)
    t=z/SQRT2PI;s=t;x=z*z/2
    for n=1:128
        t*=(-x/n)*(2*n-1)/(2*n+1);s+=t
        (abs(t)<=2e-16*abs(s)||t==0) && return s
    end
    throw(ArgumentError("central series unresolved"))
end
function upper(z)
    x=z*z/2;x<1.5 && return .5-central(z)
    b=x+.5;c=1e300;d=1/b;h=d
    for i=1:256
        a=-i*(i-.5);b+=2;d=a*d+b;abs(d)<1e-300 && (d=1e-300)
        c=b+a/c;abs(c)<1e-300 && (c=1e-300)
        d=1/d;delta=d*c;h*=delta
        abs(delta-1)<=2e-15 && return .5*exp(-x+.5*log(x)-log(pi)/2)*h
    end
    throw(ArgumentError("tail fraction unresolved"))
end
function normal_law(z)
    z=realnum(z,-38,38);q=upper(abs(z))
    (pdf=exp(-z*z/2)/SQRT2PI,cdf=z<0 ? q : 1-q,survival=z<0 ? 1-q : q)
end
function normal_quantile(p,upper_tail=false)
    p=prob(p);upper_tail isa Bool || throw(ArgumentError("upper_tail must be boolean"))
    p==.5 && return 0.
    sign=(p<.5 ? -1 : 1)*(upper_tail ? -1 : 1);tail=min(p,1-p);use=tail>.25;target=use ? abs(p-.5) : tail
    use&&target<=1e-9 && return sign*target*SQRT2PI
    lo=0.;hi=use ? 1. : 38.
    for _=1:64
        mid=lo+(hi-lo)/2;(mid==lo||mid==hi) && break
        if use ? central(mid)<target : upper(mid)>target;lo=mid;else;hi=mid;end
    end
    sign*(lo+(hi-lo)/2)
end
function rate(x)
    x=realnum(x,0,64);(x==0||x>=.125) || throw(ArgumentError("positive lambda below supported range"));x
end
function add!(a,x)
    t=a[1]+x;a[2]+=abs(a[1])>=abs(x) ? (a[1]-t)+x : (x-t)+a[1];a[1]=t
end
total(a)=a[1]+a[2]
function poisson_law(lam,k)
    lam=rate(lam);k=count(k,0,256)
    lam==0 && return (pmf=k==0 ? 1. : 0.,cdf=1.,survival=0.)
    term=exp(-lam);lower=[term,0.]
    for i=1:k;term*=lam/i;add!(lower,term);end
    pmf=term;tail=[0.,0.]
    for i=k+1:2048
        term*=lam/i;add!(tail,term)
        i>lam&&(term==0||term<=2e-16*total(tail)) && break
    end
    cdf=total(lower);survival=total(tail)
    if cdf<survival;survival=1-cdf;else;cdf=1-survival;end
    (pmf=pmf,cdf=cdf,survival=survival)
end
function poisson_quantile(lam,p)
    lam=rate(lam);p=prob(p);lam==0 && return 0
    lo=-1;hi=256
    while hi-lo>1
        m=(lo+hi)÷2;r=poisson_law(lam,m)
        if p<=.5 ? r.cdf>=p : r.survival<=1-p;hi=m;else;lo=m;end
    end
    target=p<=.5 ? p : 1-p
    for k in (hi-1,hi)
        if k>=0
            r=poisson_law(lam,k);v=p<=.5 ? r.cdf : r.survival
            abs(v-target)<=2e-12*max(v,target) && throw(ArgumentError("quantile boundary unresolved"))
        end
    end
    hi
end
function open_uniform(seed)
    s=next_seed(count(seed,0,MOD-1));(value=(s+.5)/MOD,seed=s)
end
function continuous_samples(kind,seed,n,lam=0)
    seed=count(seed,0,MOD-1);n=count(n,0,16384)
    if kind=="poisson";lam=rate(lam);elseif kind=="normal";realnum(lam,0,0);else;throw(ArgumentError("unsupported law"));end
    values=Float64[]
    for _=1:n
        u=open_uniform(seed);seed=u.seed;push!(values,kind=="normal" ? normal_quantile(u.value) : poisson_quantile(lam,u.value))
    end
    (values=values,seed=seed)
end
function mean_coverage(seed,n,repetitions,confidence=.95)
    n=count(n,1,256);repetitions=count(repetitions,1,4096);seed=count(seed,0,MOD-1)
    n*repetitions<=16384 || throw(ArgumentError("draw budget exceeded"))
    confidence=realnum(confidence,.01,.999999);critical=normal_quantile((1-confidence)/2,true);se=1/sqrt(n)
    estimates=Float64[];s=[0.,0.];sq=[0.,0.];hits=0
    for _=1:repetitions
        d=continuous_samples("normal",seed,n);seed=d.seed;a=[0.,0.]
        for x in d.values;add!(a,x);end
        m=total(a)/n;push!(estimates,m);add!(s,m);add!(sq,m*m)
        abs(m)<=critical*se && (hits+=1)
    end
    coverage=hits/repetitions
    (estimates=estimates,seed=seed,hits=hits,coverage=coverage,mc_se=sqrt(coverage*(1-coverage)/repetitions),bias=total(s)/repetitions,rmse=sqrt(total(sq)/repetitions),standard_error=se,critical=critical,half_width=critical*se)
end
end
