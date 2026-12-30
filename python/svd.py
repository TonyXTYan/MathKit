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
        y=v-c;t=s+y;c=(t-s)-y;s=t
    return _finite(s)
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
    errors=[(a[i][j]/scale if scale else 0.)-_sum(u[i]*ordered[k][1]*right[k][j] for k,u in enumerate(left))
            for i in range(m) for j in range(n)]
    residual=_norm(errors)
    return dict(singularValues=singular,rank=rank,rankThreshold=rt*singular[0],conditionEstimate=singular[0]/singular[rank-1] if rank else None,left=[[c[i] for c in left] for i in range(m)],right=_columns(right),
                sweeps=sweeps,residualNorm=_finite(residual*scale),relativeResidual=residual/frob if frob else 0.,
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
    ref=x[0];delta=[_sum(r[j]-u for r in x)/m for j,u in enumerate(ref)]
    mean=[a+b for a,b in zip(ref,delta)]
    centred=[[(v-ref[j])-delta[j] for j,v in enumerate(r)] for r in x]
    s=_decompose(centred,_tol(rank_tolerance));used=min(k,s["rank"])
    columns=_columns(centred);covariance=[[_dot(u,v)/(m-1) for v in columns] for u in columns]
    variance=[_finite(v*v/(m-1)) for v in s["singularValues"]];total=_sum(variance)
    scores=[[_sum(v*s["right"][i][j] for i,v in enumerate(r)) for j in range(used)] for r in centred]
    projected=[[_sum(v*s["right"][j][i] for i,v in enumerate(r)) for j in range(n)] for r in scores]
    reconstructed=[[_finite(v+mean[j]) for j,v in enumerate(r)] for r in projected]
    residual=_norm([v-projected[i][j] for i,r in enumerate(centred) for j,v in enumerate(r)])
    return dict(mean=mean,covariance=covariance,explainedVariance=variance,explainedVarianceRatio=[v/total if total else 0. for v in variance],
                components=s["right"],rank=s["rank"],componentsUsed=used,scores=scores,reconstructed=reconstructed,
                residualNorm=residual,zeroVariance=_maxabs(centred)==0,orthogonalityError=s["orthogonalityError"])
def least_squares_fit(a,b,rank_tolerance=1e-12):
    x=_matrix(a);m=len(x);y=_vector(b,m);s=_decompose(x,_tol(rank_tolerance))
    weights=[_finite(_dot([r[k] for r in s["left"]],y)/s["singularValues"][k]) for k in range(s["rank"])]
    coefficients=[_sum(_finite(w*r[k]) for k,w in enumerate(weights)) for r in s["right"]]
    fitted=[_dot(r,coefficients) for r in x];residual=[_finite(u-v) for u,v in zip(y,fitted)]
    return dict(coefficients=coefficients,fitted=fitted,residual=residual,residualNorm=_norm(residual),
                normalResidual=[_dot(c,residual) for c in _columns(x)],rank=s["rank"],singularValues=s["singularValues"])
def least_squares_step(a,b,beta,learning_rate):
    x=_matrix(a);m,n=len(x),len(x[0]);y=_vector(b,m);w=_vector(beta,n)
    if 0<_maxabs(x)<MIN_SCALE:raise ValueError("Nonzero matrix scale below 1e-100")
    if type(learning_rate) not in (int,float) or not 0<=learning_rate<=float("1.7976931348623157e308") or not isfinite(learning_rate):
        raise ValueError("Expected nonnegative finite learning rate")
    residual=[_finite(_dot(r,w)-v) for r,v in zip(x,y)];gradient=[_dot(c,residual)/m for c in _columns(x)]
    next_w=[_finite(v-learning_rate*g) for v,g in zip(w,gradient)];next_r=[_finite(_dot(r,next_w)-v) for r,v in zip(x,y)]
    curvature=_sum(v*v for r in x for v in r)/m;safe=_finite(1/curvature) if curvature else None
    return dict(gradient=gradient,next=next_w,loss=_dot(residual,residual)/(2*m),nextLoss=_dot(next_r,next_r)/(2*m),
                safeMaxRate=safe,safeStep=safe is None or learning_rate<=safe)
