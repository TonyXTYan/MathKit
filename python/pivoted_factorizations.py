"""Bounded scaled binary64 LU and column-pivoted Householder QR."""
import math,sys
EPS=sys.float_info.epsilon;MIN=sys.float_info.min
def _checked(x):
    if not math.isfinite(x) or (x!=0 and abs(x)<MIN):raise ValueError('unresolved arithmetic')
    return x+0.
def _prod(a,b):
    v=_checked(a*b)
    if a!=0 and b!=0 and v==0:raise ValueError('underflow product')
    return v
def _div(a,b):
    if b==0:raise ValueError('zero denominator')
    v=_checked(a/b)
    if a!=0 and v==0:raise ValueError('underflow division')
    return v
def _input(x):return type(x) in (int,float) and abs(x)<=1e100 and math.isfinite(x) and (x==0 or abs(x)>=1e-200)
def _array(x):return isinstance(x,(tuple,list))
def _norm(a):
    n=0.
    for x in a:n=math.hypot(n,x)
    return _checked(n)
def _dot(a,b):
    s=c=0.
    for x,y in zip(a,b):
        v=_prod(x,y);t=_checked(s+v);c=_checked(c+((s-t)+v if abs(s)>=abs(v) else (v-t)+s));s=t
    return _checked(s+c)
def _dot_mass(a,b):
    s=0.
    for x,y in zip(a,b):s=_checked(s+abs(_prod(x,y)))
    return s
def _near_cancel(value,mass,n):return mass>0 and abs(value)<=8*max(1,n)*EPS*mass
def _mat(m,n,f):return [[f(i,j)+0. for j in range(n)] for i in range(m)]
def _col(A,j,start=0):return [r[j] for r in A[start:]]
def _flat(A):return [x for r in A for x in r]
def _scale(a):
    if not all(_input(x) for x in a):raise ValueError('bad finite bounded input')
    a=list(map(float,a))
    scale=max(map(abs,a),default=0.) or 1.
    scaled=[_div(x,scale) for x in a]
    if any(x!=0 and abs(x)<1e-100 for x in scaled):raise ValueError('unresolved input dynamic range')
    return scaled,scale
def _prepare(A,tol):
    if not _array(A) or not 1<=len(A)<=128 or not _array(A[0]) or not 1<=len(A[0])<=128 or not all(_array(r) and len(r)==len(A[0]) for r in A):raise ValueError('bad matrix shape')
    m,n=len(A),len(A[0]);v,scale=_scale(_flat(A));rankTol=max(m,n)*EPS if tol is None else tol
    if type(rankTol) not in (int,float) or not EPS<=rankTol<=0.5:raise ValueError('bad rank tolerance')
    ns=_norm(v);return _mat(m,n,lambda i,j:v[i*n+j]),m,n,scale,rankTol,ns,_prod(rankTol,ns)
def _rank(diag,threshold):
    rank=0;ambiguous=False;stopped=False
    for val in diag:
        d=abs(val)
        if threshold>0 and threshold/2<=d<=2*threshold:ambiguous=True
        if d>threshold:
            if stopped:ambiguous=True
            else:rank+=1
        else:stopped=True
    return rank,ambiguous
def _factor_residual(S,L,U,perm,column):
    m,n=len(S),len(S[0]);den=_norm(_flat(S))
    r=_mat(m,n,lambda i,j:_checked((S[i][perm[j]] if column else S[perm[i]][j])-_dot(L[i],_col(U,j))))
    return 0. if den==0 else _div(_norm(_flat(r)),den)
def pivoted_lu(A,tol=None):
    S,m,n,scale,rankTol,normScaled,threshold=_prepare(A,tol)
    if m!=n:raise ValueError('LU requires square matrix')
    U=[r[:] for r in S];L=_mat(n,n,lambda i,j:float(i==j));permutation=list(range(n));pivots=[];parity=1;maxInitial=max(map(abs,_flat(S)));maxGrowth=maxInitial
    for k in range(n):
        p=max(range(k,n),key=lambda i:abs(U[i][k]));pivots.append(p)
        if p!=k:
            U[p],U[k]=U[k],U[p];permutation[p],permutation[k]=permutation[k],permutation[p];parity=-parity
            for j in range(k):L[p][j],L[k][j]=L[k][j],L[p][j]
        if U[k][k]==0:continue
        for i in range(k+1,n):
            f=_div(U[i][k],U[k][k]);L[i][k]=f;U[i][k]=0.
            for j in range(k+1,n):
                U[i][j]=_checked(U[i][j]-_prod(f,U[k][j]));maxGrowth=max(maxGrowth,abs(U[i][j]))
    diagonal=[U[i][i] for i in range(n)];_,ambiguous=_rank(diagonal,threshold)
    return dict(L=L,U=U,permutation=permutation,pivots=pivots,parity=parity,scale=scale,rankTol=rankTol,normScaled=normScaled,threshold=threshold,diagonal=diagonal,ambiguous=ambiguous,fullRank=all(abs(d)>threshold for d in diagonal) and not ambiguous,growthFactor=0. if maxInitial==0 else _div(maxGrowth,maxInitial),solveBackwardTolerance=64*n*EPS,factorResidual=_factor_residual(S,L,U,permutation,False))
def pivoted_qr(A,tol=None):
    S,m,n,scale,rankTol,normScaled,threshold=_prepare(A,tol);kmax=min(m,n);W=[r[:] for r in S];permutation=list(range(n));pivots=[];reflectors=[]
    for k in range(kmax):
        p=k;best=_norm(_col(W,k,k))
        for j in range(k+1,n):
            v=_norm(_col(W,j,k))
            if v>best:best,p=v,j
        pivots.append(p)
        if p!=k:
            for i in range(m):W[i][p],W[i][k]=W[i][k],W[i][p]
            permutation[p],permutation[k]=permutation[k],permutation[p]
        if best==0:reflectors.append([]);continue
        x=_col(W,k,k);sign=1 if x[0]>=0 else -1;v=[_div(z,best) for z in x];v[0]=_checked(v[0]+sign);vn=_norm(v);u=[_div(z,vn) for z in v];reflectors.append(u)
        for j in range(k+1,n):
            t=_prod(2,_dot(u,_col(W,j,k)))
            for i in range(k,m):W[i][j]=_checked(W[i][j]-_prod(t,u[i-k]))
        W[k][k]=_checked(-sign*best)
        for i in range(k+1,m):W[i][k]=0.
    Q=_mat(m,kmax,lambda i,j:float(i==j))
    for k in reversed(range(kmax)):
        u=reflectors[k]
        if not u:continue
        for j in range(kmax):
            t=_prod(2,_dot(u,_col(Q,j,k)))
            for i in range(k,m):Q[i][j]=_checked(Q[i][j]-_prod(t,u[i-k]))
    R=W[:kmax];diagonal=[R[i][i] for i in range(kmax)];rank,ambiguous=_rank(diagonal,threshold)
    gram=_mat(kmax,kmax,lambda i,j:_checked(_dot(_col(Q,i),_col(Q,j))-float(i==j)))
    return dict(Q=Q,R=R,permutation=permutation,pivots=pivots,reflectors=reflectors,scale=scale,rankTol=rankTol,normScaled=normScaled,threshold=threshold,diagonal=diagonal,rank=rank,ambiguous=ambiguous,factorResidual=_factor_residual(S,Q,R,permutation,True),orthogonalityResidual=_norm(_flat(gram)))
def _rhs(b,m):
    if not _array(b) or len(b)!=m:raise ValueError('bad right-hand side')
    return _scale(b)
def _back(U,b,n):
    x=[0.]*n;risk=False
    for i in reversed(range(n)):
        row,tail=U[i][i+1:n],x[i+1:n];v=_checked(b[i]-_dot(row,tail));risk=risk or _near_cancel(v,_checked(abs(b[i])+_dot_mass(row,tail)),n);x[i]=_div(v,U[i][i])
    return x,risk
def _diagnostics(A,bscaled,bscale,ascale,normScaled,xscaled,Q,cancellationRisk):
    ratio=_div(bscale,ascale);coefficients=[_prod(z,ratio) for z in xscaled];actual=[_div(z,ratio) for z in coefficients];S=[[_div(float(v),ascale) for v in r] for r in A]
    pred=[_dot(row,actual) for row in S];r=[_checked(v-p) for v,p in zip(bscaled,pred)];rn=_norm(r);bn=_norm(bscaled);xn=_norm(actual);den=_checked(_prod(normScaled,xn)+bn)
    normalizedResidual=(0. if rn==0 else None) if den==0 else _div(rn,den)
    return dict(coefficients=coefficients,cancellationRisk=cancellationRisk,projection=[_prod(v,bscale) for v in pred],residual=[_prod(v,bscale) for v in r],residualNormScaled=rn,relativeResidual=(0. if rn==0 else None) if bn==0 else _div(rn,bn),normalizedResidual=normalizedResidual,backwardError=normalizedResidual if Q is None else None,orthogonalityResidual=(0. if bn==0 else _div(_norm([_dot(_col(Q,i),r) for i in range(len(Q[0]))]),bn)) if Q is not None else None)
def solve_pivoted_lu(A,b,tol=None):
    f=pivoted_lu(A,tol)
    if not f['fullRank']:raise ValueError('LU rank unresolved')
    scaled,scale=_rhs(b,len(A));v=[0.]*len(A);risk=False
    for i in range(len(v)):
        row,head,b0=f['L'][i][:i],v[:i],scaled[f['permutation'][i]];v[i]=_checked(b0-_dot(row,head));risk=risk or _near_cancel(v[i],_checked(abs(b0)+_dot_mass(row,head)),len(v))
    x,backrisk=_back(f['U'],v,len(v));d=_diagnostics(A,scaled,scale,f['scale'],f['normScaled'],x,None,risk or backrisk)
    if d['backwardError'] is None or d['backwardError']>f['solveBackwardTolerance']:raise ValueError('LU solve unresolved backward error')
    return dict(**d,factor=f)
def least_squares_qr(A,b,tol=None):
    f=pivoted_qr(A,tol);m,n=len(A),len(A[0])
    if m<n or f['rank']!=n or f['ambiguous']:raise ValueError('QR requires unambiguous full column rank; use SVD for minimum norm')
    scaled,scale=_rhs(b,m);y=[_dot(_col(f['Q'],j),scaled) for j in range(n)];mass=[_dot_mass(_col(f['Q'],j),scaled) for j in range(n)];risk=any(_near_cancel(v,w,m) for v,w in zip(y,mass))
    if risk and _norm(y)<=8*m*EPS*_norm(scaled):raise ValueError('unresolved projected RHS cancellation')
    v,backrisk=_back(f['R'],y,n);x=[0.]*n
    for j in range(n):x[f['permutation'][j]]=v[j]
    return dict(**_diagnostics(A,scaled,scale,f['scale'],f['normScaled'],x,f['Q'],risk or backrisk),factor=f)
basis_projection=least_squares_qr
