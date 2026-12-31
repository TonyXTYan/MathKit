"""Chebyshev–Lobatto differentiation and Dirichlet BVP with existing pivoted LU."""
import math,sys
from .pivoted_factorizations import solve_pivoted_lu
EPS=sys.float_info.epsilon
def _integer(x,a,b):
    if type(x) is not int or not a<=x<=b:raise ValueError("integer domain")
    return x
def _real(x,a,b):
    if type(x) not in (int,float) or not a<=x<=b or not math.isfinite(x):raise ValueError("real domain")
    return float(x)
def _amplitude(x):
    x=_real(x,-1e100,1e100)
    if x and abs(x)<1e-100:raise ValueError("nonzero amplitude under resolution")
    return x
def _parameter(k):
    k=_real(k,0,64)
    if k and k<2.**-200:raise ValueError("kappa under resolution")
    return k
def _values(a,n):
    if not isinstance(a,(list,tuple)) or len(a)!=n:raise ValueError("value shape")
    return [_amplitude(x) for x in a]
def _two(a,b):
    t=a+b;v=t-a
    return t,(a-(t-v))+(b-v)
def _prod(a,b):
    p=a*b
    if not math.isfinite(p):raise ValueError("arithmetic range")
    if not a or not b:return 0.,0.
    def split(x):
        c=134217729*x;h=c-(c-x);return h,x-h
    ah,al=split(a);bh,bl=split(b)
    return p,al*bl-(((p-ah*bh)-al*bh)-ah*bl)
def _dot(a,b,offset=0.,sign=1.):
    t=[offset]
    for x,y in zip(a,b):t.extend(_prod(x,sign*y))
    return math.fsum(t)
def _norm(a):return max(map(abs,a))
def _matrix_norm(A):return max(math.fsum(map(abs,r)) for r in A)
def _node(i,N):
    if i==0:return -1.
    if i==N:return 1.
    if 2*i==N:return 0.
    if 3*i==N:return -.5
    if 3*i==2*N:return .5
    return -math.sin(math.pi*(N-2*i)/(2*N)) if i<N/2 else math.sin(math.pi*(2*i-N)/(2*N))
def _difference(i,j,N):return 2*math.sin(math.pi*min(i+j,2*N-i-j)/(2*N))*math.sin(math.pi*(i-j)/(2*N))
def _weight(i,N):return (1 if i%2==0 else -1)*(.5 if i==0 or i==N else 1)
def _grid(N):
    N=_integer(N,2,64);nodes=[_node(i,N) for i in range(N+1)]
    D=[[0. if i==j else _weight(j,N)/(_weight(i,N)*_difference(i,j,N)) for j in range(N+1)] for i in range(N+1)]
    for i in range(N+1):D[i][i]=-math.fsum(D[i])
    D2=[[0. if i==j else 2*D[i][j]*(D[i][i]-1/_difference(i,j,N)) for j in range(N+1)] for i in range(N+1)]
    for i in range(N+1):D2[i][i]=-math.fsum(D2[i])
    return dict(nodes=nodes,D=D,D2=D2)
def chebyshev_lobatto(N):return _grid(N)
def _derivative(A,v):
    result=[]
    for i,r in enumerate(A):
        t=[]
        for j,x in enumerate(v):
            if i!=j:
                for q in _two(x,-v[i]):t.extend(_prod(r[j],q))
        result.append(math.fsum(t))
    return result
def chebyshev_differentiate(samples,order=1):
    if not isinstance(samples,(list,tuple)):raise ValueError("value shape")
    N=_integer(len(samples)-1,2,64);g=_grid(N);v=_values(samples,N+1);order=_integer(order,1,2)
    return dict(nodes=g["nodes"],derivative=_derivative(g["D"] if order==1 else g["D2"],v))
def _failure(reason):return dict(resolved=False,reason=reason)
def _scaled_solve(f,b):
    n=len(b);y=[];L=f["L"];U=f["U"]
    for i in range(n):y.append(_dot(L[i][:i],y,b[f["permutation"][i]],-1))
    x=[0.]*n
    for i in range(n-1,-1,-1):x[i]=_dot(U[i][i+1:],x[i+1:],y[i],-1)/U[i][i]
    return x
def _condition(A,f):
    n=len(A);cols=[_scaled_solve(f,[float(i==j) for i in range(n)]) for j in range(n)]
    return _matrix_norm([[x/f["scale"] for x in r] for r in A])*_matrix_norm(list(zip(*cols)))
def _affine(nodes,left,right):
    delta=_two(right,-left);mid=_two(left,right);mass=_norm(delta);lift=[];err=0.
    for x in nodes:
        terms=[a for v in mid for a in _prod(.5,v)]+[a for v in delta for a in _prod(.5*x,v)]
        g=left if x==-1 else right if x==1 else math.fsum(terms);lift.append(g)
        if mass:err=max(err,abs(math.fsum([g,*(-v for v in terms)]))/mass)
    return lift,err
def _k_product(k,x):return [a for b in _prod(k,k) for a in _prod(b,x)]
def chebyshev_dirichlet_bvp(forcing,left,right,kappa=0):
    if not isinstance(forcing,(list,tuple)):raise ValueError("value shape")
    N=_integer(len(forcing)-1,2,64);f=_values(forcing,N+1);left=_amplitude(left);right=_amplitude(right);kappa=_parameter(kappa);g=_grid(N);D2=g["D2"];n=N-1;ksq=_prod(kappa,kappa);scale=max(_norm(f),abs(left),abs(right)) or 1.
    lift,lv=_affine(g["nodes"],left,right)
    if lv>1e-6:return _failure("boundary lift reconstruction unresolved")
    A=[[math.fsum([-D2[i+1][j+1],*(ksq if i==j else ())]) for j in range(n)] for i in range(n)]
    rhs=[math.fsum([f[i+1],*(-x for x in _k_product(kappa,lift[i+1]))])/scale for i in range(n)]
    try:solved=solve_pivoted_lu(A,rhs)
    except ValueError as e:return _failure("pivoted LU: "+str(e))
    cond=_condition(A,solved["factor"]);indicator=64*n*EPS*cond
    if not indicator<=1e-3:return _failure("conditioning unresolved")
    correction=[0.,*(x*scale for x in solved["coefficients"]),0.];u=[math.fsum([a,b]) for a,b in zip(lift,correction)];u[0]=left;u[-1]=right;cn=_norm(correction);vis=max(abs(math.fsum([v,-g,-c]))/cn for v,g,c in zip(u,lift,correction)) if cn else 0.
    if vis>1e-6:return _failure("solution reconstruction unresolved")
    second=_derivative(D2,u);res=[math.fsum([f[i],second[i],*(-x for x in _k_product(kappa,u[i]))]) for i in range(1,N)];R=_norm(res);backscale=_matrix_norm(D2)*_norm(u)+kappa*kappa*_norm(u)+_norm(f[1:-1]);cs=max(_norm(f[1:-1]),(1+kappa*kappa)*_norm(u));back=R/backscale if backscale else 0.;eq=R/cs if cs else 0.
    if not(back<=64*(N+1)*EPS and eq<=1e-7):return _failure("collocation residual unresolved")
    layer=None if kappa==0 else sum(1+x<=1/kappa for x in g["nodes"][1:-1]);warning=kappa>1 and layer<4
    return dict(resolved=True,nodes=g["nodes"],values=u,boundaryLayerNodes=layer,boundaryLayerWarning=warning,affineLift=lift,correction=correction,residual=res,residualInfinity=R,backwardResidual=back,equationResidual=eq,conditionEstimate=cond,conditionIndicator=indicator,boundaryLiftVisibility=lv,correctionVisibility=vis,parentBackwardError=solved["backwardError"],parentFactorResidual=solved["factor"]["factorResidual"],parentGrowthFactor=solved["factor"]["growthFactor"])
def dirichlet_green(x,s,kappa=0):
    x=_real(x,-1,1);s=_real(s,-1,1);kappa=_parameter(kappa);a=min(x,s)+1;b=1-max(x,s)
    if a==0 or b==0:return 0.
    if kappa==0:return .5*a*b
    return .5*math.exp(-kappa*abs(x-s))*(-math.expm1(-2*kappa*a))*(-math.expm1(-2*kappa*b))/(kappa*(-math.expm1(-4*kappa)))
def _sinh_ratio(a,k):
    if a==0:return 0.
    if a==2:return 1.
    return math.exp(k*(a-2))*(-math.expm1(-2*k*a))/(-math.expm1(-4*k))
def _sinhc(x):
    a=abs(x)
    if a<1e-4:
        q=a*a;return 1+q/6+q*q/120
    return math.sinh(a)/a
def dirichlet_homogeneous_lift(x,left,right,kappa=0):
    x=_real(x,-1,1);left=_amplitude(left);right=_amplitude(right);kappa=_parameter(kappa)
    if x==-1:return left
    if x==1:return right
    er=1. if kappa==0 else math.cosh(kappa*x)/math.cosh(kappa);odd_factor=1. if kappa==0 else _sinhc(kappa*x)/_sinhc(kappa)
    even=[z for v in _two(left,right) for z in _prod(.5*er,v)];odd=[z for v in _two(right,-left) for w in _prod(v,x) for z in _prod(.5*odd_factor,w)]
    e=math.fsum(even);o=math.fsum(odd);v=math.fsum([*even,*odd])
    mass=abs(e)+abs(o)
    if kappa:
        a=_prod(left,_sinh_ratio(1-x,kappa));b=_prod(right,_sinh_ratio(1+x,kappa));m=abs(math.fsum(a))+abs(math.fsum(b))
        if m<mass:v=math.fsum([*a,*b]);mass=m
        if mass>0 and abs(v)<=64000*(1+kappa)*EPS*mass:raise ValueError("homogeneous lift cancellation unresolved")
    return v
def green_derivative_jump(source,kappa=0):
    source=_real(source,-1,1);kappa=_parameter(kappa)
    if source in (-1,1):raise ValueError("source must be interior")
    a=source+1;b=1-source
    if kappa==0:return dict(leftDerivative=b/2,rightDerivative=-a/2,jump=-1.)
    d=-math.expm1(-4*kappa);l=.5*(1+math.exp(-2*kappa*a))*(-math.expm1(-2*kappa*b))/d;r=-.5*(-math.expm1(-2*kappa*a))*(1+math.exp(-2*kappa*b))/d
    return dict(leftDerivative=l,rightDerivative=r,jump=r-l)
