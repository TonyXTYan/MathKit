"""Finite probability, deterministic reference sampling and row-stochastic chains."""
module Probability
include("implicit.jl")
using .Implicit: solve_linear
export finite_pmf, finite_cdf, cdf_at, quantile, finite_moments, sample_statistics, next_seed,
       seeded_samples, binomial_pmf, markov_step, markov_propagate, markov_path, classify_markov,
       stationary_distribution, hitting_times
const MAX_SUPPORT=4096
const MAX_STATES=128
const MAX_DRAWS=1_000_000
const RNG_MOD=Int(2)^32
const TOL=1e-12
function finite(x)
    x isa Real && !(x isa Bool) && isfinite(Float64(x)) || throw(ArgumentError("Expected finite real numbers"))
    Float64(x)
end
function vector(a,limit=MAX_SUPPORT)
    (a isa AbstractVector || a isa Tuple) && 1<=length(a)<=limit || throw(ArgumentError("Invalid vector length"))
    Float64[finite(x) for x in a]
end
function _count(n,maxn=MAX_DRAWS)
    n isa Integer && !(n isa Bool) && 0<=n<=maxn || throw(ArgumentError("Invalid count"))
    Int(n)
end
function checked_sum(a)
    s=c=0.0
    for x in a
        y=finite(x-c);t=finite(s+y);c=finite((t-s)-y);s=t
    end
    s
end
function normalize(w)
    w=vector(w);scale=maximum(w)
    scale>0 && minimum(w)>=0 || throw(ArgumentError("Expected nonnegative weights with positive total"))
    z=w./scale;p=z./checked_sum(z)
    any(x<floatmin(Float64)&&v>0 for (x,v) in zip(p,w)) && throw(ArgumentError("Positive weight is under-resolved"))
    p
end
function cdf(p)
    s=c=prev=0.0;last=findlast(>(0),p);out=Float64[]
    for (i,x) in enumerate(p)
        if i>=last
            prev=1.0
        elseif x!=0
            y=x-c;t=s+y;c=(t-s)-y;s=t;prev=max(prev,min(1.0,s))
        end
        push!(out,prev)
    end
    out
end
function pmf(s,w)
    s,p=vector(s),normalize(w)
    length(s)==length(p) && all(s[i]>s[i-1] for i in 2:length(s)) ||
        throw(ArgumentError("Support must be strictly increasing, one weight per point"))
    s,p
end
finite_pmf(s,w)=pmf(s,w)[2]
finite_cdf(s,w)=cdf(pmf(s,w)[2])
function cdf_at(s,w,x)
    xs,p=pmf(s,w);x=finite(x);i=findfirst(>(x),xs)
    i===nothing ? 1.0 : i==1 ? 0.0 : cdf(p)[i-1]
end
function quantile(s,w,u)
    xs,p=pmf(s,w);u=finite(u)
    0<=u<=1 || throw(ArgumentError("Expected quantile in [0,1]"))
    u==0 ? xs[findfirst(>(0),p)] : u==1 ? xs[findlast(>(0),p)] : xs[findfirst(>=(u),cdf(p))]
end
function midpoint(lo,hi)
    span=hi-lo
    isfinite(span) ? lo+span/2 : lo/2+hi/2
end
function checked_variance(v,spread)
    spread && v<floatmin(Float64) && throw(ArgumentError("Variance is under-resolved"))
    v
end
function finite_moments(s,w)
    xs,p=pmf(s,w)
    lo,hi=xs[findfirst(>(0),p)],xs[findlast(>(0),p)]
    origin=midpoint(lo,hi)
    d=[q==0 ? 0.0 : finite(x-origin) for (x,q) in zip(xs,p)]
    shifted_mean=checked_sum(x*q for (x,q) in zip(d,p))
    variance=checked_variance(checked_sum(q==0 ? 0.0 :
        finite((sqrt(q)*finite(x-shifted_mean))^2) for (x,q) in zip(d,p)),lo!=hi)
    checked_sum(x*q for (x,q) in zip(xs,p)),variance
end
function sample_statistics(values)
    values=vector(values,MAX_DRAWS);n=length(values)
    lo,hi=extrema(values);origin=midpoint(lo,hi)
    d=[finite(x-origin) for x in values]
    shifted_mean=checked_sum(x/n for x in d)
    mean=finite(origin+shifted_mean)
    n==1 && return (n,mean,nothing,nothing)
    scale=1/sqrt(n-1)
    variance=checked_variance(checked_sum(finite((scale*finite(x-shifted_mean))^2) for x in d),lo!=hi)
    n,mean,variance,sqrt(variance)/sqrt(n)
end
next_seed(seed)=mod(1664525*_count(seed,RNG_MOD-1)+1013904223,RNG_MOD)
function sample_index(edges,u)
    lo,hi=1,length(edges)+1
    while lo<hi
        m=(lo+hi)÷2
        if edges[m]>u;hi=m;else;lo=m+1;end
    end
    lo
end
function seeded_samples(s,w,seed,n)
    xs,p=pmf(s,w);edges=cdf(p);seed,n=_count(seed,RNG_MOD-1),_count(n)
    values=Float64[]
    for _ in 1:n
        seed=next_seed(seed);push!(values,xs[sample_index(edges,seed/RNG_MOD)])
    end
    values,seed
end
function binomial_pmf(n,p)
    n,p=_count(n,512),finite(p);0<=p<=1 || throw(ArgumentError("Expected probability in [0,1]"))
    support=collect(0:n);w=zeros(n+1)
    if p==0||p==1
        w[p==0 ? 1 : n+1]=1;return support,w
    end
    mode=min(n,floor(Int,(n+1)*p));w[mode+1]=1
    for i in mode:-1:1
        w[i]=finite(w[i+1]*(i/(n-i+1))*((1-p)/p))
    end
    for i in mode:n-1
        w[i+2]=finite(w[i+1]*((n-i)/(i+1))*(p/(1-p)))
    end
    any(iszero,w) && throw(ArgumentError("Positive binomial probability underflows"))
    support,normalize(w)
end
function probability(a,n)
    a=vector(a,MAX_STATES)
    length(a)==n && all(0<=v<=1 for v in a) && abs(checked_sum(a)-1)<=TOL ||
        throw(ArgumentError("Expected a normalized probability vector"))
    normalize(a)
end
function matrix(P)
    if P isa AbstractMatrix
        n,m=size(P);1<=n<=MAX_STATES && n==m || throw(ArgumentError("Invalid transition matrix size"))
        return [probability(P[i,:],n) for i in 1:n]
    end
    P isa AbstractVector && 1<=length(P)<=MAX_STATES || throw(ArgumentError("Invalid transition matrix size"))
    [probability(row,length(P)) for row in P]
end
step(P,p)=normalize([checked_sum(v*P[i][j] for (i,v) in enumerate(p)) for j in eachindex(p)])
function markov_step(P,p)
    P=matrix(P);step(P,probability(p,length(P)))
end
function markov_propagate(P,p,n)
    P=matrix(P);p=probability(p,length(P));n=_count(n,10000)
    n*length(P)^2<=20_000_000 || throw(ArgumentError("Propagation work limit exceeded"))
    for _ in 1:n;p=step(P,p);end
    p
end
function markov_path(P,start,seed,n)
    P=matrix(P);start=_count(start,length(P)-1)+1;seed,n=_count(seed,RNG_MOD-1),_count(n)
    edges=cdf.(P);states=[start-1]
    for _ in 1:n
        seed=next_seed(seed);start=sample_index(edges[start],seed/RNG_MOD);push!(states,start-1)
    end
    states,seed
end
function distances(P,start,reverse=false)
    d=fill(-1,length(P));d[start]=0;queue=[start];i=1
    while i<=length(queue)
        u=queue[i];i+=1
        for v in eachindex(P)
            if d[v]<0 && (reverse ? P[v][u] : P[u][v])>0
                d[v]=d[u]+1;push!(queue,v)
            end
        end
    end
    d
end
function classify(P)
    d=distances(P,1)
    (-1 in d || -1 in distances(P,1,true)) && return (false,nothing,nothing)
    period=0
    for i in eachindex(P),j in eachindex(P)
        P[i][j]>0&&(period=gcd(period,abs(d[i]+1-d[j])))
    end
    true,period,period==1
end
classify_markov(P)=classify(matrix(P))
off_diagonal(P,i)=checked_sum(x for (j,x) in enumerate(P[i]) if j!=i)
function stationary_distribution(P)
    P=matrix(P);n=length(P)
    classify(P)[1] || throw(ArgumentError("Stationary solver requires an irreducible chain"))
    A=[i==j ? -off_diagonal(P,i) : P[j][i] for i in 1:n,j in 1:n]
    A[n,:].=1;b=zeros(n);b[n]=1
    raw=solve_linear(A,b)
    any(x<=0||x>1+TOL for x in raw)&&throw(ArgumentError("Unresolved stationary solution"))
    p=normalize(raw)
    any(abs(x-y)>1e-10 for (x,y) in zip(step(P,p),p))&&throw(ArgumentError("Unresolved stationary residual"))
    p
end
function hitting_times(P,target)
    P=matrix(P);n=length(P);target=_count(target,n-1)+1
    bad=distances(P,target,true).<0
    changed=true
    while changed
        changed=false
        for i in 1:n
            if i!=target && !bad[i] && any(x>0&&bad[j] for (j,x) in enumerate(P[i]))
                bad[i]=true;changed=true
            end
        end
    end
    good=[i for i in 1:n if i!=target&&!bad[i]]
    out=Union{Nothing,Float64}[nothing for _ in 1:n];out[target]=0.0
    isempty(good)&&return out
    A=[i==j ? off_diagonal(P,i) : -P[i][j] for i in good,j in good]
    h=solve_linear(A,ones(length(good)))
    any(x<1-TOL for x in h)&&throw(ArgumentError("Unresolved hitting-time solution"))
    for (i,x) in zip(good,h);out[i]=max(1.0,x);end
    for i in good
        terms=[p==0||i==j ? 0.0 : finite(p*finite(out[i]-out[j])) for (j,p) in enumerate(P[i])]
        abs(checked_sum(terms)-1)<=1e-8*max(1.0,checked_sum(abs.(terms)))||
            throw(ArgumentError("Unresolved hitting-time residual"))
    end
    out
end
end
