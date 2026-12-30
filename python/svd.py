"""Bounded one-sided Jacobi SVD, PCA and least squares reference."""
from math import isfinite,hypot,sqrt
LIMIT=1e100
MIN_SCALE=1e-100
ORTH=1e-14
MAX_SWEEPS=64

def _finite(x):
    if not isfinite(x):raise ValueError("Non-finite numerical arithmetic")
    return x
def _value(x):
    if type(x) not in (int,float) or not -LIMIT<=x<=LIMIT or not isfinite(x):raise ValueError("Expected finite bounded numbers")
    return float(x)
def _vector(x,n):
    if not isinstance(x,(list,tuple)) or len(x)!=n:raise ValueError("Expected matching vector")
    return [_value(v) for v in x]
def _matrix(a):
    if not isinstance(a,(list,tuple)) or not 1<=len(a)<=128 or not isinstance(a[0],(list,tuple)):
        raise ValueError("Expected 1–128 rows")
    n=len(a[0])
    if not 1<=n<=8 or n>len(a):raise ValueError("Expected tall/square matrix with 1–8 columns")
    return [_vector(r,n) for r in a]
def _tol(t):
    t=_value(t)
    if not 1e-12<=t<=1e-2:raise ValueError("Rank tolerance in [1e-12,1e-2]")
    return t
def _count(k,n):
    if type(k) is not int or not 0<=k<=n:raise ValueError("Invalid component count")
def _sum(values):
    s=c=0.
    for v in values:
        t=s+v;c+=((s-t)+v) if abs(s)>=abs(v) else ((v-t)+s);s=t
    return _finite(s+c)
def _grow(e,x):
    q=x;out=[]
    for v in e:
        t=_finite(q+v);b=t-q;low=(q-(t-b))+(v-b)
        if low:out.append(low)
        q=t
    if q:out.append(q)
    return out
def _expansion(values):
    e=[]
    for v in values:e=_grow(e,v)
    return e
def _add_product(e,a,b):
    if not a or not b:return e
    p=_finite(a*b)
    if abs(p)<2.**-968:raise ValueError("Under-resolved cancellation-sensitive product")
    if abs(a)>2.**995:a*=2.**-28;b*=2.**28
    if abs(b)>2.**995:b*=2.**-28;a*=2.**28
    if abs(a)<2.**-968:a*=2.**54;b*=2.**-54
    if abs(b)<2.**-968:b*=2.**54;a*=2.**-54
    def split(x):
        t=134217729*x;h=t-(t-x);return h,x-h
    ah,al=split(a);bh,bl=split(b)
    err=al*bl-(((p-ah*bh)-al*bh)-ah*bl)
    return _grow(_grow(e,_finite(err)),p)
def _precise_dot(a,b):
    e=[]
    for u,v in zip(a,b):e=_add_product(e,u,v)
    return e
def _expanded_dot(a,b):
    e=[]
    for u,v in zip(a,b):
        for q in v:e=_add_product(e,u,q)
    return _sum(e)
def _covariance_entry(u,v,su,sv,m):
    e=[]
    for q in _precise_dot(u,v):e=_add_product(e,m,q)
    for a in su:
        for b in sv:e=_add_product(e,-a,b)
    return _sum(e)/(m*(m-1))
def _anchor(col):
    lo=min(col);hi=max(col)
    return col[0] if (lo>0 and lo>=hi/2) or (hi<0 and -hi>=-lo/2) else 0.

def _dot(a,b):return _sum(_finite(u*v) for u,v in zip(a,b))
def _norm(a):return hypot(*a)
def _columns(a):return [list(c) for c in zip(*a)]
def _maxabs(a):return max(abs(v) for row in a for v in row)
def _rotate(a,b,c,s):
    for i in range(len(a)):
        u,v=a[i],b[i];a[i],b[i]=c*u-s*v,s*u+c*v
def _orth(cols):
    return max((abs(_dot(a,b)-(i==j)) for i,a in enumerate(cols) for j,b in enumerate(cols[:i+1])),default=0.)
def _decompose(a,rt):
    m,n=len(a),len(a[0]);scale=_maxabs(a)
    if 0<scale<MIN_SCALE:raise ValueError("Nonzero matrix scale below 1e-100")
    b=_columns([[v/scale if scale else 0. for v in r] for r in a])
    v=[[float(i==j) for j in range(n)] for i in range(n)]
    frob=_norm([x for r in b for x in r]);tiny=ORTH*frob
    for sweeps in range(MAX_SWEEPS):
        changed=False
        for i in range(n):
            for j in range(i+1,n):
                alpha,beta,gamma=_dot(b[i],b[i]),_dot(b[j],b[j]),_dot(b[i],b[j])
                if sqrt(alpha)<=tiny or sqrt(beta)<=tiny or abs(gamma)<=ORTH*sqrt(alpha)*sqrt(beta):continue
                tau=(beta-alpha)/(2*gamma);t=(-1 if tau<0 else 1)/(abs(tau)+hypot(1,tau));c=1/hypot(1,t);s=c*t
                _rotate(b[i],b[j],c,s);_rotate(v[i],v[j],c,s);changed=True
        if not changed:break
    else:raise ValueError("Jacobi SVD sweep limit exceeded")
    ordered=sorted(enumerate(map(_norm,b)),key=lambda q:(-q[1],q[0]))
    singular=[_finite(s*scale) for _,s in ordered]
    rank=sum(s>rt*ordered[0][1] for _,s in ordered)
    left=[];right=[]
    for i,s in ordered:
        k=max(range(n),key=lambda j:abs(v[i][j]));sign=-1 if v[i][k]<0 else 1
        right.append([t*sign for t in v[i]])
        if len(left)<rank:left.append([x*sign/s for x in b[i]])
    errors=[a[i][j]-_sum(u[i]*singular[k]*right[k][j] for k,u in enumerate(left))
            for i in range(m) for j in range(n)]
    residual=_norm(errors);full=_norm([v for r in a for v in r])
    return dict(singularValues=singular,rank=rank,rankThreshold=rt*singular[0],conditionEstimate=singular[0]/singular[rank-1] if rank else None,left=[[c[i] for c in left] for i in range(m)],right=_columns(right),
                sweeps=sweeps,residualNorm=_finite(residual),relativeResidual=residual/full if full else 0.,
                orthogonalityError=max(_orth(left),_orth(right)))
def small_svd(a,rank_tolerance=1e-12):return _decompose(_matrix(a),_tol(rank_tolerance))
def _reconstruct(s,m,n,k):
    return [[_sum(s["left"][i][p]*s["singularValues"][p]*s["right"][j][p] for p in range(k)) for j in range(n)] for i in range(m)]
def truncated_svd(a,k,rank_tolerance=1e-12):
    x=_matrix(a);m,n=len(x),len(x[0]);_count(k,n);s=_decompose(x,_tol(rank_tolerance));used=min(k,s["rank"])
    approx=_reconstruct(s,m,n,used);residual=_norm([v-approx[i][j] for i,r in enumerate(x) for j,v in enumerate(r)])
    full=_norm([v for r in x for v in r])
    return dict(matrix=approx,rank=s["rank"],componentsUsed=used,singularValues=s["singularValues"],
                residualNorm=residual,relativeResidual=residual/full if full else 0.,
                tailEnergy=_sum(v*v for v in s["singularValues"][used:]))
def principal_components(samples,k,rank_tolerance=1e-12):
    x=_matrix(samples);m,n=len(x),len(x[0]);_count(k,n)
    if m<2:raise ValueError("PCA requires at least two samples")
    ref=[_anchor(c) for c in _columns(x)];offsets=[[v-ref[j] for j,v in enumerate(r)] for r in x];oc=_columns(offsets)
    totals=[_expansion(c) for c in oc];delta=[_sum(e)/m for e in totals];mean=[_sum([a,b]) for a,b in zip(ref,delta)]
    centred=[[v-delta[j] for j,v in enumerate(r)] for r in offsets]
    s=_decompose(centred,_tol(rank_tolerance));used=min(k,s["rank"])
    covariance=[[_covariance_entry(u,v,totals[i],totals[j],m) for j,v in enumerate(oc)] for i,u in enumerate(oc)]
    variance=[_finite(v*v/(m-1)) for v in s["singularValues"]];total=_sum(variance)
    scores=[[_sum(_precise_dot(r,c)) for c in _columns(s["right"])[:used]] for r in centred]
    projected=[[_sum(_precise_dot(r,c[:used])) for c in s["right"]] for r in scores]
    reconstructed=[r[:] for r in x] if used==n else [[_sum(_expansion([ref[j],delta[j],v])) for j,v in enumerate(r)] for r in projected]
    residual=_norm([v-projected[i][j] for i,r in enumerate(centred) for j,v in enumerate(r)])
    return dict(mean=mean,covariance=covariance,explainedVariance=variance,explainedVarianceRatio=[v/total if total else 0. for v in variance],
                components=s["right"],rank=s["rank"],componentsUsed=used,scores=scores,reconstructed=reconstructed,
                residualNorm=residual,zeroVariance=_maxabs(centred)==0,orthogonalityError=s["orthogonalityError"])
def least_squares_fit(a,b,rank_tolerance=1e-12):
    x=_matrix(a);m=len(x);y=_vector(b,m);s=_decompose(x,_tol(rank_tolerance))
    weights=[_finite(_sum(_precise_dot([r[k] for r in s["left"]],y))/s["singularValues"][k]) for k in range(s["rank"])]
    coefficients=[_sum(_precise_dot(weights,r[:s["rank"]])) for r in s["right"]]
    fits=[_precise_dot(r,coefficients) for r in x];fitted=[_sum(e) for e in fits]
    residual_e=[_grow([-v for v in e],b) for e,b in zip(fits,y)];residual=[_sum(e) for e in residual_e]
    return dict(coefficients=coefficients,fitted=fitted,residual=residual,residualNorm=_norm(residual),
                normalResidual=[_expanded_dot(c,residual_e) for c in _columns(x)],rank=s["rank"],singularValues=s["singularValues"])
def least_squares_step(a,b,beta,learning_rate):
    x=_matrix(a);m,n=len(x),len(x[0]);y=_vector(b,m);w=_vector(beta,n)
    if 0<_maxabs(x)<MIN_SCALE:raise ValueError("Nonzero matrix scale below 1e-100")
    if type(learning_rate) not in (int,float) or not 0<=learning_rate<=float("1.7976931348623157e308") or not isfinite(learning_rate):
        raise ValueError("Expected nonnegative finite learning rate")
    residual_e=[_grow(_precise_dot(r,w),-v) for r,v in zip(x,y)];residual=[_sum(e) for e in residual_e]
    gradient=[_expanded_dot(c,residual_e)/m for c in _columns(x)]
    next_w=[_sum(_add_product([v],-learning_rate,g)) for v,g in zip(w,gradient)]
    next_r=[_sum(_grow(_precise_dot(r,next_w),-v)) for r,v in zip(x,y)]
    curvature=_sum(v*v for r in x for v in r)/m;safe=_finite(1/curvature) if curvature else None
    return dict(gradient=gradient,next=next_w,loss=_dot(residual,residual)/(2*m),nextLoss=_dot(next_r,next_r)/(2*m),
                safeMaxRate=safe,safeStep=safe is None or learning_rate<=safe)
