"""Bounded numerical GP kernel and residual-checked Cholesky reference."""
import math,sys
EPS=sys.float_info.epsilon
MAX=sys.float_info.max
def _real(x,lo,hi):
    if type(x) not in (int,float) or not lo<=x<=hi or not math.isfinite(x):raise ValueError("real domain")
    return float(x)
def _points(a,kind,d=None):
    if not isinstance(a,(list,tuple)) or not 1<=len(a)<=32:raise ValueError("point count")
    q=[];lim=1 if kind=="linear" else 1e6
    for r in a:
        if not isinstance(r,(list,tuple)) or not 1<=len(r)<=4:raise ValueError("coordinate shape")
        row=[_real(v,-lim,lim) for v in r]
        if kind=='linear' and any(x and abs(x)<2.**-200 for x in row):raise ValueError('feature magnitude under resolution')
        q.append(row)
    d=d if d is not None else len(q[0])
    if any(len(r)!=d for r in q):raise ValueError("coordinate dimension")
    return q
def _model(kind,length,var):
    if kind not in ("rbf","matern12","matern32","linear"):raise ValueError("kernel kind")
    length=_real(length,1e-6,1e6)
    if kind=="linear" and length!=1:raise ValueError("linear kernel length must be 1")
    return kind,length,_real(var,1e-100,1e100)
def _prod(a,b):
    p=a*b
    if not math.isfinite(p):raise ValueError("arithmetic range")
    if not a or not b:return (0.,0.)
    def split(x):
        c=134217729*x;h=c-(c-x);return h,x-h
    ah,al=split(a);bh,bl=split(b)
    return p,al*bl-(((p-ah*bh)-al*bh)-ah*bl)
def _dot(a,b,offset=0.,sign=1.):
    terms=[offset]
    for x,y in zip(a,b):terms.extend(_prod(x,sign*y))
    return math.fsum(terms)
def _k(a,b,m):
    kind,length,_=m
    if kind=="linear":return _dot(a,b)
    d=math.hypot(*((x-y)/length for x,y in zip(a,b)))
    if kind=="rbf":return math.exp(-.5*d*d)
    if kind=="matern12":return math.exp(-d)
    r=math.sqrt(3)*d
    return math.exp(math.log1p(r)-r)
def _matrix(a,b,m):return [[_k(x,y,m) for y in b] for x in a]
def _scale(A,v):return [[x*v for x in r] for r in A]
def covariance_kernel(first,second,kind,length,variance=1):
    m=_model(kind,length,variance);a=_points(first,kind);b=_points(second,kind,len(a[0]))
    return _scale(_matrix(a,b,m),m[2])
def _failure(reason):return dict(resolved=False,reason=reason)
def _chol(A):
    n=len(A);L=[[0.]*n for _ in A];scale=max(A[i][i] for i in range(n));guard=64*n*EPS;minp=math.inf
    if not scale>0:return _failure("nonpositive or unresolved pivot")
    for i in range(n):
        for j in range(i+1):
            s=_dot(L[i][:j],L[j][:j],A[i][j],-1)
            if i==j:
                if not s>guard*scale:return _failure("nonpositive or unresolved pivot")
                minp=min(minp,s);L[i][j]=math.sqrt(s)
            else:L[i][j]=s/L[j][j]
    defect=max(abs(_dot(L[i],L[j],A[i][j],-1))/scale for i in range(n) for j in range(n))
    if defect>guard:return _failure("factor residual unresolved")
    return dict(resolved=True,L=L,minPivotRelative=minp/scale,reconstructionResidual=defect)
def _forward(L,b):
    x=[]
    for i,v in enumerate(b):x.append(_dot(L[i][:i],x,v,-1)/L[i][i])
    return x
def _backward(L,b):
    x=[0.]*len(b)
    for i in range(len(b)-1,-1,-1):x[i]=_dot(x[i+1:],[r[i] for r in L[i+1:]],b[i],-1)/L[i][i]
    return x
def _norm(x):return max(map(abs,x))
def _residual(A,x,b):
    den=max(math.fsum(map(abs,r)) for r in A)*_norm(x)+_norm(b);num=max(abs(_dot(r,x,v,-1)) for r,v in zip(A,b))
    return num/den if den else 0.
def _scaled(a,n,s):
    if not isinstance(a,(list,tuple)) or len(a)!=n:raise ValueError("vector shape")
    q=[]
    for x in a:
        x=_real(x,-MAX,MAX);v=_real(x/s,-1e6,1e6)
        if x and abs(v)<2.**-200:raise ValueError("scaled vector magnitude under resolution")
        q.append(v)
    return q
def _prepare(train,y,test,kind,length,var,noise):
    m=_model(kind,length,var);var=m[2];a=_points(train,kind);b=_points(test,kind,len(a[0]));n=len(a);t=len(b);s=math.sqrt(var);obs=_scaled(y,n,s)
    noise=_real(noise,0,MAX);eta=_real(noise/var,2.**-40,2.**20)
    A=_matrix(a,a,m);C=_matrix(a,b,m);B=_matrix(b,b,m)
    for i in range(n):A[i][i]+=eta
    f=_chol(A)
    if not f["resolved"]:return f
    L=f["L"];z=_forward(L,obs);alpha=_backward(L,z);v=[_forward(L,[r[j] for r in C]) for j in range(t)];guard=64*n*EPS
    back=_residual(A,alpha,obs)
    for j in range(t):back=max(back,_residual(A,_backward(L,v[j]),[r[j] for r in C]))
    if back>guard:return _failure("solve residual unresolved")
    post=[[0.]*t for _ in b];sens=0.
    for i in range(t):
        for j in range(i+1):
            d=_dot(v[i],v[j],B[i][j],-1)
            if i==j:
                source=B[i][i];loss=_dot(v[i],v[i])
                if source==loss==0:continue
                if not d>0:return _failure("posterior variance unresolved")
                q=guard*(source+loss)/d
                if q>1e-3:return _failure("posterior variance cancellation unresolved")
                sens=max(sens,q)
            post[i][j]=post[j][i]=d
    mean=[_dot(r,z)*s for r in v];latent=_scale(post,var)
    ll=-.5*(_dot(z,z)+2*math.fsum(math.log(r[i]) for i,r in enumerate(L))+n*(math.log(var)+math.log(2*math.pi)))
    public=dict(resolved=True,mean=mean,latentCovariance=latent,latentVariance=[r[i] for i,r in enumerate(latent)],observationVariance=[math.fsum([r[i],noise]) for i,r in enumerate(latent)],logMarginalLikelihood=ll,minPivotRelative=f["minPivotRelative"],reconstructionResidual=f["reconstructionResidual"],solveResidual=back,varianceSensitivity=sens,noiseRatio=eta)
    return dict(resolved=True,post=post,publicResult=public)
def gaussian_process_condition(train,observations,test,kind,length,variance,noise_variance):
    r=_prepare(train,observations,test,kind,length,variance,noise_variance)
    return r["publicResult"] if r["resolved"] else r
def _draw(B,mean,var,normals):
    z=_scaled(normals,len(B),1.);f=_chol(B)
    if not f["resolved"]:return f
    s=math.sqrt(var);return dict(resolved=True,draw=[math.fsum([mean[i],_dot(r,z)*s]) for i,r in enumerate(f["L"])],minPivotRelative=f["minPivotRelative"],reconstructionResidual=f["reconstructionResidual"])
def gaussian_prior_draw(at,kind,length,variance,normals):
    m=_model(kind,length,variance);a=_points(at,kind)
    return _draw(_matrix(a,a,m),[0.]*len(a),m[2],normals)
def gaussian_posterior_draw(train,y,test,kind,length,variance,noise_variance,normals):
    if not isinstance(test,(list,tuple)):raise ValueError('test point shape')
    _scaled(normals,len(test),1.)
    r=_prepare(train,y,test,kind,length,variance,noise_variance)
    if not r["resolved"]:return r
    return _draw(r["post"],r["publicResult"]["mean"],float(variance),normals)
