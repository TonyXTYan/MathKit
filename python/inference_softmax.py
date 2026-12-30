"""Bounded single-parameter likelihood and stable inspectable classifier."""
import math
Z95=1.959963984540054
def _bound(x,lo,hi):
    if type(x) not in (int,float) or not lo<=x<=hi or not math.isfinite(x):raise ValueError('numeric bound')
    return float(x)
def _int(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi:raise ValueError('integer bound')
    return x
# Exact-transform expansions for bounded stored binary64 products.
_SCALE=2.**128
_UNSCALE=2.**-256
def _sum(xs):return math.fsum(xs)
def _grow(e,x):
    out=[];q=x
    for v in e:
        t=q+v;b=t-q;low=(q-(t-b))+(v-b)
        if low!=0:out.append(low)
        q=t
    if q!=0:out.append(q)
    return out
def _addprod(e,x,y):
    a=x*_SCALE;b=y*_SCALE
    if a==0 or b==0:return e
    prod=a*b
    def split(x):
        t=134217729*x;h=t-(t-x);return h,x-h
    ah,al=split(a);bh,bl=split(b)
    low=al*bl-(((prod-ah*bh)-al*bh)-ah*bl)
    return _grow(_grow(e,low),prod)
def _scaled_total(e,divisor=1.):return (_sum(e)/divisor)*_UNSCALE
def _dot(xs,ys,bias=0.,divisor=1.):
    e=_addprod([],bias,1.)
    for x,y in zip(xs,ys):e=_addprod(e,x,y)
    return _scaled_total(e,divisor)
def _observations(samples,poisson=False):
    if not isinstance(samples,(list,tuple)) or not 1<=len(samples)<=4096:raise ValueError('observation shape')
    return [_int(x,0,4096) if poisson else _bound(x,-1e6,1e6) for x in samples]
def _gaussian(xs,mu,sigma):
    mu=_bound(mu,-1e6,1e6);sigma=_bound(sigma,1e-6,1e6)
    n=len(xs);r=[x-mu for x in xs]
    return dict(count=n,estimate=_sum(xs)/n,logLikelihood=-n*(math.log(sigma)+.5*math.log(2*math.pi))-.5*_sum((x/sigma)**2 for x in r),
                score=_dot([*xs,mu],[*[1.]*n,-n],divisor=sigma*sigma),fisherInformation=n/(sigma*sigma),standardError=sigma/math.sqrt(n))
def gaussian_mean_likelihood(samples,mu,sigma):return _gaussian(_observations(samples),mu,sigma)
def gaussian_mean_fit(samples,sigma):
    x=_observations(samples);mu=_sum(x)/len(x);r=_gaussian(x,mu,sigma);w=Z95*r['standardError']
    return {**r,'confidence95':[mu-w,mu+w]}
def _poisson(xs,lam):
    lam=_bound(lam,0,1e6)
    if lam!=0 and lam<1e-6:raise ValueError('positive Poisson mean bound')
    n=len(xs);total=_sum(xs);estimate=total/n
    if lam==0:return dict(count=n,total=total,estimate=estimate,logLikelihood=0 if total==0 else None,
                          score=None,fisherInformation=None,standardError=None,status='zero-boundary' if total==0 else 'impossible-at-zero')
    fac=[0.]
    for i in range(1,max(xs)+1):fac.append(fac[-1]+math.log(i))
    return dict(count=n,total=total,estimate=estimate,logLikelihood=_sum(k*math.log(lam)-lam-fac[k] for k in xs),
      score=_dot([lam],[-n],total,lam),fisherInformation=n/lam,standardError=math.sqrt(lam/n),status='interior')
def poisson_mean_likelihood(samples,lam):return _poisson(_observations(samples,True),lam)
def poisson_mean_fit(samples):
    x=_observations(samples,True);return _poisson(x,_sum(x)/len(x))
def _vector(v,minlen,maxlen,limit,length=None):
    if not isinstance(v,(list,tuple)) or not minlen<=len(v)<=maxlen or (length is not None and len(v)!=length):raise ValueError('vector shape')
    return [_bound(x,-limit,limit) for x in v]
def _soft(logits,label=None):
    z=_vector(logits,2,16,1e12);m=max(z);shift=[x-m for x in z]
    ex=[math.exp(x) for x in shift];anchor=z.index(m);tail=_sum(v for i,v in enumerate(ex) if i!=anchor);den=1+tail;logd=math.log1p(tail)
    p=[x/den for x in ex];lp=[x-logd for x in shift]
    r=dict(probabilities=p,logProbabilities=lp,prediction=z.index(m),maxLogit=m,logNormalizerOffset=logd)
    if label is None:return r
    _int(label,0,len(z)-1)
    return {**r,'loss':-lp[label],'gradient':[-_sum(v for j,v in enumerate(p) if j!=label) if i==label else p[i] for i in range(len(p))]}
def stable_softmax(logits):return _soft(logits)
def softmax_cross_entropy(logits,label):return _soft(logits,_int(label,0,15))
def _parameters(weights,bias,classes_min=1):
    if not isinstance(weights,(list,tuple)) or not classes_min<=len(weights)<=16 or not isinstance(weights[0],(list,tuple)):raise ValueError('weight matrix shape')
    d=len(weights[0]);w=[_vector(r,1,64,1000,d) for r in weights];b=_vector(bias,classes_min,16,1000,len(w))
    return w,b,d
def _affine(w,b,x):return [_dot(r,x,bi) for r,bi in zip(w,b)]
def dense_layer(weights,bias,input,activation='linear'):
    w,b,d=_parameters(weights,bias);x=_vector(input,1,64,1e6,d)
    if activation not in ('linear','relu'):raise ValueError('unknown activation')
    pre=_affine(w,b,x);return dict(input=x,preActivation=pre,activation=[max(0,z) for z in pre] if activation=='relu' else pre[:])
def _batch(w,b,d,features,labels):
    if not isinstance(features,(list,tuple)) or not 1<=len(features)<=512 or not isinstance(labels,(list,tuple)) or len(labels)!=len(features):
        raise ValueError('batch shape')
    X=[_vector(x,1,64,1000,d) for x in features];Y=[_int(y,0,len(w)-1) for y in labels]
    n=len(X);K=len(w);G=[[[] for _ in range(d)] for _ in w];B=[[] for _ in w];losses=[];correct=0;norm=0.
    for x,y in zip(X,Y):
        r=_soft(_affine(w,b,x),y);losses.append(r['loss']);correct+=r['prediction']==y;norm+=1+_sum(v*v for v in x)
        for k in range(K):
            B[k]=_addprod(B[k],r['gradient'][k],1.)
            for j in range(d):G[k][j]=_addprod(G[k][j],r['gradient'][k],x[j])
    return dict(meanLoss=_sum(losses)/n,accuracy=correct/n,weightGradient=[[_scaled_total(v,n) for v in r] for r in G],biasGradient=[_scaled_total(v,n) for v in B],
      safeRate=n/norm,predictionCount=correct,count=n)
def linear_softmax_batch(weights,bias,features,labels):
    w,b,d=_parameters(weights,bias,2);return _batch(w,b,d,features,labels)
def linear_softmax_step(weights,bias,features,labels,learning_rate):
    w,b,d=_parameters(weights,bias,2);r=_batch(w,b,d,features,labels);eta=_bound(learning_rate,math.ulp(0.),r['safeRate'])
    W=[[_bound(v-eta*r['weightGradient'][k][j],-1000,1000) for j,v in enumerate(row)] for k,row in enumerate(w)]
    B=[_bound(v-eta*r['biasGradient'][k],-1000,1000) for k,v in enumerate(b)]
    return dict(weights=W,bias=B,before=r)
