module UniformConvergenceBackend
include("continuous_probability.jl")
using .ContinuousProbability: open_uniform,normal_law
export affine_uniform_law,uniform_mean_law,uniform_mean_tail,seeded_uniform_trace,uniform_mean_experiment
const DEN=Int64(1)<<33;const MOD=Int64(1)<<32;const SPLIT=134217729.0
function integer(x,lo,hi)
    x isa Integer&&!(x isa Bool)&&lo<=x<=hi||throw(ArgumentError("bounded integer"));Int64(x)
end
function realnum(x,lo,hi)
    x isa Real&&!(x isa Bool)&&isfinite(x)&&lo<=x<=hi||throw(ArgumentError("bounded real"))
    z=Float64(x);x!=0&&z==0&&throw(ArgumentError("conversion under-resolved"));z==0 ? 0.0 : z
end
function coordinate(x)
    x=realnum(x,-1e90,1e90);x!=0&&abs(x)<1e-90&&throw(ArgumentError("coordinate scale unresolved"));x
end
function two_sum(a,b)
    s=a+b;z=s-a;s,(a-(s-z))+(b-z)
end
function two_prod(a,b)
    p=a*b;ca=SPLIT*a;cb=SPLIT*b;ah=ca-(ca-a);al=a-ah;bh=cb-(cb-b);bl=b-bh
    p,((ah*bh-p)+ah*bl+al*bh)+al*bl
end
function expansion(xs)
    e=Float64[]
    for x in xs
        q=x;f=Float64[]
        for v in e
            q,r=two_sum(q,v);r!=0&&push!(f,r)
        end
        q!=0&&push!(f,q);e=f
    end
    foldl(+,e;init=0.0)
end
function weighted(a,b,p)
    q,qe=two_sum(1.0,-p);expansion([two_prod(a,q)...,two_prod(a,qe)...,two_prod(b,p)...])
end
function affine_uniform_law(a,b,x,p)
    a=coordinate(a);b=coordinate(b);x=coordinate(x);w=b-a;w>=1e-90||throw(ArgumentError("interval width unresolved"))
    p=realnum(p,0,1);p!=0&&p<1e-90&&throw(ArgumentError("probability scale unresolved"))
    inside=a<x<b;left=inside ? (x-a)/w : 0.0;right=inside ? (b-x)/w : 0.0
    cdf=x<=a ? 0.0 : x>=b ? 1.0 : left<=right ? left : 1-right
    survival=x<=a ? 1.0 : x>=b ? 0.0 : left<=right ? 1-left : right
    q=p==0 ? a : p==1 ? b : weighted(a,b,p);a<=q<=b||throw(ArgumentError("quantile outside interval"))
    (pdf=a<=x<b ? 1/w : 0.0,cdf=cdf,survival=survival,mean=weighted(a,b,0.5),variance=w*w/12,quantile=q,quantileInteriorResolved=p==0||p==1||a<q<b,cdfEndpointRounded=inside&&(cdf==0||cdf==1),survivalEndpointRounded=inside&&(survival==0||survival==1))
end
function frac(a,b)
    a=Int128(a);b=Int128(b);b>0||error("denominator");g=gcd(a,b);(div(a,g),div(b,g))
end
showfrac(r)=string.([r...])
num(r)=Float64(r[1])/Float64(r[2])
function sum_power(n,m,d,power)
    acc=Int128(0)
    for k in 0:n
        m>k*d&&(acc+=(isodd(k) ? -1 : 1)*Int128(binomial(n,k))*Int128(m-k*d)^power)
    end
    acc
end
function exact_mean(n,m,d)
    m==0&&return (cdf=(0,1),survival=(1,1),pdf=n==1 ? (1,1) : (0,1))
    m>=d&&return (cdf=(1,1),survival=(0,1),pdf=(0,1))
    den=Int128(factorial(n))*Int128(d)^n;c=sum_power(n,n*m,d,n)
    pdf=n==1 ? (1,1) : frac(Int128(n)*sum_power(n,n*m,d,n-1),Int128(factorial(n-1))*Int128(d)^(n-1))
    0<=c<=den&&pdf[1]>=0||error("exact distribution certificate")
    (cdf=frac(c,den),survival=frac(den-c,den),pdf=pdf)
end
function threshold(m,d)
    d=integer(d,1,64);integer(m,0,d),d
end
function normal_approx(n,m,d)
    z=(2*m-d)/d*sqrt(3*n);r=abs(z)<=38 ? normal_law(z) : nothing
    (z=z,cdf=r===nothing ? nothing : r.cdf,survival=r===nothing ? nothing : r.survival)
end
function uniform_mean_law(n,m,d)
    n=integer(n,1,10);m,d=threshold(m,d);r=exact_mean(n,m,d)
    (cdf=num(r.cdf),survival=num(r.survival),pdf=num(r.pdf),cdfExact=showfrac(r.cdf),survivalExact=showfrac(r.survival),pdfExact=showfrac(r.pdf),meanExact=["1","2"],varianceExact=showfrac(frac(1,12*n)),normal=normal_approx(n,m,d))
end
effective(n,mode)=mode=="fresh" ? n : mode=="copied" ? 1 : throw(ArgumentError("sample mode"))
function uniform_mean_tail(n,m,d,mode="fresh")
    n=integer(n,1,4096);m,d=threshold(m,d);m>0||throw(ArgumentError("positive tolerance required"))
    e=effective(n,mode);top=d*d;bottom=12*e*m*m;bound=top<bottom ? frac(top,bottom) : (1,1);exact=nothing
    if 2*m>=d;exact=(0,1)
    elseif e<=10;r=exact_mean(e,d-2*m,2*d).cdf;exact=frac(2*r[1],r[2]);end
    (varianceExact=showfrac(frac(1,12*e)),chebyshevBound=num(bound),chebyshevExact=showfrac(bound),tail=exact===nothing ? nothing : num(exact),tailExact=exact===nothing ? nothing : showfrac(exact))
end
function draw(seed)
    r=open_uniform(seed);u=2*r.seed+1;r.value*DEN==u||error("midpoint correspondence");u,r.seed
end
function seeded_uniform_trace(seed,n)
    seed=integer(seed,0,MOD-1);n=integer(n,0,4096);running=Int64(0);nums=Int64[];prefix=Int64[];means=Float64[]
    for k in 1:n
        u,seed=draw(seed);running+=u;push!(nums,u);push!(prefix,running);push!(means,running/(k*DEN))
    end
    (seed=seed,numerators=nums,denominator=DEN,prefixNumerators=prefix,prefixMeans=means)
end
function uniform_mean_experiment(seed,n,repetitions,m,d,mode="fresh")
    seed=integer(seed,0,MOD-1);n=integer(n,1,512);repetitions=integer(repetitions,1,4096);m,d=threshold(m,d);e=effective(n,mode);n*repetitions<=16384||throw(ArgumentError("draw budget"))
    denom=n*DEN;means=Int64[];std=Float64[];hits=0
    for _ in 1:repetitions
        s=Int64(0)
        if mode=="copied";u,seed=draw(seed);s=n*u
        else;for _ in 1:n;u,seed=draw(seed);s+=u;end;end
        hits+=s*d<=m*denom;push!(means,s);push!(std,(s-div(denom,2))/denom*sqrt(12*n))
    end
    cdf=hits/repetitions;mc=sqrt(cdf*(1-cdf)/repetitions);exact=e<=10 ? exact_mean(e,m,d).cdf : nothing
    (seed=seed,draws=e*repetitions,mode=mode,meanNumerators=means,denominator=denom,standardized=std,hits=hits,empiricalCdf=cdf,mcSE=mc,idealVariance=1/(12*e),idealCdf=exact===nothing ? nothing : num(exact),idealCdfExact=exact===nothing ? nothing : showfrac(exact),normal=mode=="fresh" ? normal_approx(n,m,d) : nothing)
end
end
