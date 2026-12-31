"""Bounded second-kind trapezoid Nyström and causal lower-triangular inversion."""
import math
from .pivoted_factorizations import solve_pivoted_lu
EPS=2.0**-52
def real(x,a,b):
    if type(x) not in (int,float) or not a<=x<=b or not math.isfinite(x):raise ValueError('numeric domain')
    return float(x)
def amp(x,lim):
    x=real(x,-lim,lim)
    if x!=0 and abs(x)<1e-100:raise ValueError('nonzero amplitude under resolution')
    return x
def prod(a,b):
    p=a*b
    if not math.isfinite(p):raise ValueError('arithmetic range')
    if a==0 or b==0:return [0.,0.]
    def split(x):
        c=134217729*x;h=c-(c-x);return h,x-h
    ah,al=split(a);bh,bl=split(b)
    return [p,al*bl-(((p-ah*bh)-al*bh)-ah*bl)]
def summ(a):return math.fsum(a)
def norm(a):return max(map(abs,a),default=0.)
def row_norm(A):return max(summ(map(abs,r)) for r in A)
def read(kernel,forcing,T,lam,causal):
    T=real(T,.0625,16);lam=amp(lam,64)
    if not isinstance(forcing,(list,tuple)) or not isinstance(kernel,(list,tuple)) or len(forcing)!=len(kernel):raise ValueError('matrix/source shape')
    N=len(forcing)-1
    if not 2<=N<=(256 if causal else 64):raise ValueError('grid size')
    f=[amp(v,1e100) for v in forcing];K=[]
    for i,r in enumerate(kernel):
        if not isinstance(r,(list,tuple)) or len(r)!=(i+1 if causal else N+1):raise ValueError('kernel row shape')
        K.append([amp(v,64) for v in r])
    den=2*N;h=T/N;base=prod(lam,T)
    numerators=[[[0.] if causal and i==0 else [z for w in base for t in prod(w,v) for z in prod(t,1 if j==0 or j==(i if causal else N) else 2)] for j,v in enumerate(r)] for i,r in enumerate(K)]
    B=[[summ(t)/den for t in r] for r in numerators];A=[[summ([den if i==j else 0.]+[-v for v in t])/den for j,t in enumerate(r)] for i,r in enumerate(numerators)]
    return dict(N=N,T=T,lam=lam,f=f,K=K,den=den,h=h,numerators=numerators,B=B,A=A,nodes=[T if i==N else i*T/N for i in range(N+1)],causal=causal)
def terms(g,i,u,end):return [v for j in range(end) for a in g['numerators'][i][j] for v in prod(a,u[j])]
def failure(reason):return dict(resolved=False,reason=reason)
def factor_solve(f,b):
    n=len(b);y=[]
    for i in range(n):y.append(summ([b[f['permutation'][i]]]+[p for j,v in enumerate(f['L'][i][:i]) for p in prod(-v,y[j])]))
    x=[0.]*n
    for i in range(n-1,-1,-1):x[i]=summ([y[i]]+[p for j in range(i+1,n) for p in prod(-f['U'][i][j],x[j])])/f['U'][i][i]
    return x
def condition(A,f):
    n=len(A);cols=[factor_solve(f,[float(i==j) for i in range(n)]) for j in range(n)]
    return row_norm([[v/f['scale'] for v in r] for r in A])*row_norm(list(zip(*cols)))
def diagnostics(g,u,metric,kind,parent):
    if not all(math.isfinite(x) and abs(x)<=1e110 for x in u):return failure('solution range unresolved')
    ind=64*len(u)*EPS*metric
    if not ind<=1e-3:return failure('conditioning unresolved')
    corr=[];res=[]
    for i in range(len(u)):
        t=terms(g,i,u,len(g['numerators'][i]));corr.append(summ(t)/g['den']);res.append(summ(prod(g['den'],u[i])+prod(-g['den'],g['f'][i])+[-v for v in t])/g['den'])
    ri=norm(res);q=row_norm(g['B']);a_norm=row_norm(g['A']);scale=a_norm*norm(u)+norm(g['f']);back=0. if scale==0 else ri/scale;cs=max(norm(u),norm(g['f']),norm(corr));rel=0. if cs==0 else ri/cs
    if not(back<=64*len(u)*EPS and rel<=1e-7):return failure('discrete quadrature residual unresolved')
    cn=norm(corr);vis=0. if cn==0 else norm([summ([v,-f,-c]) for v,f,c in zip(u,g['f'],corr)])/cn
    contraction=q<1-64*len(u)*EPS;error=ri*metric/a_norm;unresolved=0 if error==0 else sum(abs(v)<=1e6*error for v in u)
    return dict(resolved=True,nodes=g['nodes'],step=g['h'],values=u,correction=corr,residual=res,residualInfinity=ri,backwardResidual=back,relativeResidual=rel,correctionVisibility=vis,correctionVisible=vis<=1e-6,contractionQ=q,contractiveErrorIndicator=ri/(1-q) if contraction else None,conditionMetric=metric,conditionMetricKind=kind,conditionIndicator=ind,absoluteErrorIndicator=error,pointwiseUnresolvedCount=unresolved,parentBackwardError=parent,matrix=g['A'],weightedKernel=g['B'])
def fredholm_trapezoid(kernel,forcing,T=1,lam=1):
    g=read(kernel,forcing,T,lam,False);s=norm(g['f']) or 1.
    if all(v==0 for r in g['numerators'] for t in r for v in t):return diagnostics(g,g['f'],1.,'exact-identity',None)
    try:z=solve_pivoted_lu(g['A'],[v/s for v in g['f']])
    except ValueError:return failure('pivoted LU unresolved')
    u=[v*s for v in z['coefficients']];return diagnostics(g,u,condition(g['A'],z['factor']),'estimated-infinity-condition',z['backwardError'])
def volterra_trapezoid(kernel,forcing,T=1,lam=1):
    g=read(kernel,forcing,T,lam,True);u=[];bounds=[];max_bound=0.
    for i in range(g['N']+1):
        piv=g['A'][i][i];mass=1+abs(g['B'][i][i])
        if not abs(piv)>64*EPS*mass:return failure('triangular diagonal unresolved')
        no_row=all(v==0 for t in g['numerators'][i] for v in t);rhs=g['f'][i] if no_row else summ(prod(g['den'],g['f'][i])+terms(g,i,u,i))/g['den'];val=g['f'][i] if no_row else rhs/piv
        if not math.isfinite(val) or abs(val)>1e110:return failure('solution range unresolved')
        u.append(val);row_bound=summ([1.]+[p for j,v in enumerate(g['B'][i][:i]) for p in prod(abs(v),bounds[j])])/abs(piv)
        if not math.isfinite(row_bound) or row_bound>1e13:return failure('inverse bound unresolved')
        bounds.append(row_bound);max_bound=max(max_bound,row_bound)
    return diagnostics(g,u,row_norm(g['A'])*max_bound,'triangular-infinity-condition-indicator',None)
