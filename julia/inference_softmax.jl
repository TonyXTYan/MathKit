module InferenceSoftmax
export gaussian_mean_likelihood,gaussian_mean_fit,poisson_mean_likelihood,poisson_mean_fit,
       stable_softmax,softmax_cross_entropy,dense_layer,linear_softmax_batch,linear_softmax_step
const Z95=1.959963984540054
function bound(x,lo,hi)
    x isa Real&&!(x isa Bool)&&isfinite(x)&&lo<=x<=hi||throw(ArgumentError("numeric bound"))
    Float64(x)
end
intbound(x,lo,hi)=x isa Integer&&!(x isa Bool)&&lo<=x<=hi ? Int(x) : throw(ArgumentError("integer bound"))
# Scaled error-free transforms within the bounded binary64 domain.
const SCALE=2.0^128
const UNSCALE=2.0^-256
function grow(e,x)
    out=Float64[];q=x
    for v in e
        t=q+v;b=t-q;low=(q-(t-b))+(v-b)
        low!=0&&push!(out,low);q=t
    end
    q!=0&&push!(out,q);out
end
function ksum(xs)
    e=Float64[]
    for x in xs;e=grow(e,x);end
    sum(e;init=0.)
end
function addprod(e,x,y)
    a=x*SCALE;b=y*SCALE
    (a==0||b==0)&&return e
    p=a*b;grow(grow(e,fma(a,b,-p)),p)
end
scaledtotal(e,divisor=1.)=(ksum(e)/divisor)*UNSCALE
function exactdot(x,y,bias=0.,divisor=1.)
    e=addprod(Float64[],bias,1.)
    for (a,b) in zip(x,y);e=addprod(e,a,b);end
    scaledtotal(e,divisor)
end
function observations(xs,poisson=false)
    xs isa AbstractVector&&1<=length(xs)<=4096||throw(ArgumentError("observation shape"))
    poisson ? [intbound(x,0,4096) for x in xs] : [bound(x,-1e6,1e6) for x in xs]
end
function gaussian(xs,mu,sigma)
    mu=bound(mu,-1e6,1e6);sigma=bound(sigma,1e-6,1e6);n=length(xs);r=xs.-mu
    (count=n,estimate=ksum(xs)/n,logLikelihood=-n*(log(sigma)+.5*log(2*pi))-.5*ksum((x/sigma)^2 for x in r),
     score=exactdot([xs;mu],[ones(n);-n],0.,sigma*sigma),fisherInformation=n/(sigma*sigma),standardError=sigma/sqrt(n))
end
gaussian_mean_likelihood(xs,mu,sigma)=gaussian(observations(xs),mu,sigma)
function gaussian_mean_fit(xs,sigma)
    x=observations(xs);mu=ksum(x)/length(x);r=gaussian(x,mu,sigma);w=Z95*r.standardError
    merge(r,(confidence95=[mu-w,mu+w],))
end
function poisson(xs,lam)
    lam=bound(lam,0,1e6);lam!=0&&lam<1e-6&&throw(ArgumentError("positive mean bound"))
    n=length(xs);total=ksum(xs);estimate=total/n
    lam==0&&return (count=n,total=total,estimate=estimate,logLikelihood=total==0 ? 0. : nothing,
      score=nothing,fisherInformation=nothing,standardError=nothing,status=total==0 ? "zero-boundary" : "impossible-at-zero")
    fac=zeros(Float64,maximum(xs)+1)
    for i in 1:maximum(xs);fac[i+1]=fac[i]+log(i);end
    (count=n,total=total,estimate=estimate,logLikelihood=ksum(k*log(lam)-lam-fac[k+1] for k in xs),
     score=exactdot([lam],[-n],total,lam),fisherInformation=n/lam,standardError=sqrt(lam/n),status="interior")
end
poisson_mean_likelihood(xs,lam)=poisson(observations(xs,true),lam)
function poisson_mean_fit(xs)
    x=observations(xs,true);poisson(x,ksum(x)/length(x))
end
function vector(v,minlen,maxlen,limit,len=nothing)
    v isa AbstractVector&&minlen<=length(v)<=maxlen&&(len===nothing||length(v)==len)||throw(ArgumentError("vector shape"))
    [bound(x,-limit,limit) for x in v]
end
function soft(logits,label=nothing)
    z=vector(logits,2,16,1e12);m=maximum(z);shift=z.-m;ex=exp.(shift);anchor=findfirst(==(m),z);tail=ksum(ex[i] for i in eachindex(ex) if i!=anchor);den=1+tail;logd=log1p(tail)
    p=ex./den;lp=shift.-logd;prediction=findfirst(==(m),z)-1
    r=(probabilities=p,logProbabilities=lp,prediction=prediction,maxLogit=m,logNormalizerOffset=logd)
    label===nothing&&return r
    label=intbound(label,0,length(z)-1)
    merge(r,(loss=-lp[label+1],gradient=[i-1==label ? -ksum(p[j] for j in eachindex(p) if j!=i) : p[i] for i in eachindex(p)]))
end
stable_softmax(z)=soft(z)
softmax_cross_entropy(z,label)=soft(z,intbound(label,0,15))
function parameters(weights,bias,minclasses=1)
    weights isa AbstractVector&&minclasses<=length(weights)<=16&&weights[1] isa AbstractVector||throw(ArgumentError("matrix shape"))
    d=length(weights[1]);w=[vector(r,1,64,1000,d) for r in weights];b=vector(bias,minclasses,16,1000,length(w))
    w,b,d
end
affine(w,b,x)=[exactdot(w[i],x,b[i]) for i in eachindex(w)]
function dense_layer(weights,bias,input,activation="linear")
    w,b,d=parameters(weights,bias);x=vector(input,1,64,1e6,d)
    activation in ("linear","relu")||throw(ArgumentError("unknown activation"))
    pre=affine(w,b,x);(input=x,preActivation=pre,activation=activation=="relu" ? max.(0,pre) : copy(pre))
end
function batch(w,b,d,features,labels)
    features isa AbstractVector&&1<=length(features)<=512&&labels isa AbstractVector&&length(labels)==length(features)||throw(ArgumentError("batch shape"))
    X=[vector(x,1,64,1000,d) for x in features];Y=[intbound(y,0,length(w)-1) for y in labels]
    n=length(X);K=length(w);G=[[Float64[] for _ in 1:d] for _ in w];B=[Float64[] for _ in 1:K];losses=Float64[];correct=0;norm=0.
    for (x,y) in zip(X,Y)
        r=soft(affine(w,b,x),y);push!(losses,r.loss);correct+=r.prediction==y;norm+=1+ksum(v*v for v in x)
        for k in 1:K
            B[k]=addprod(B[k],r.gradient[k],1.)
            for j in 1:d;G[k][j]=addprod(G[k][j],r.gradient[k],x[j]);end
        end
    end
    (meanLoss=ksum(losses)/n,accuracy=correct/n,weightGradient=[[scaledtotal(v,n) for v in r] for r in G],biasGradient=[scaledtotal(v,n) for v in B],
     safeRate=n/norm,predictionCount=correct,count=n)
end
function linear_softmax_batch(weights,bias,features,labels)
    w,b,d=parameters(weights,bias,2);batch(w,b,d,features,labels)
end
function linear_softmax_step(weights,bias,features,labels,learning_rate)
    w,b,d=parameters(weights,bias,2);r=batch(w,b,d,features,labels);eta=bound(learning_rate,nextfloat(0.),r.safeRate)
    W=[[bound(w[k][j]-eta*r.weightGradient[k][j],-1000,1000) for j in 1:d] for k in eachindex(w)]
    B=[bound(b[k]-eta*r.biasGradient[k],-1000,1000) for k in eachindex(b)]
    (weights=W,bias=B,before=r)
end
end
