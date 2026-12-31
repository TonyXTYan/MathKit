"""Real sparse iterative depth, explicit #115 topology reuse."""
from math import isfinite,hypot,log2,floor
try:
    from .csr_spectral import canonical_csr
except ImportError:
    from csr_spectral import canonical_csr
MIN=1e-100;MAX=1e100;NORMAL=2.**-1022;PRODUCT_MIN=2.**-900;EPS=2.**-52
def real(x):
    if type(x) not in (int,float) or not -MAX<=x<=MAX or not isfinite(x):raise ValueError('Bounded real required')
    v=float(x)
    if x!=0 and (v==0 or abs(v)<MIN):raise ValueError('Bounded real required')
    return v if v else 0.
def count(x,l,h):
    if type(x) is not int or not l<=x<=h:raise ValueError('Bounded integer required')
    return x
def vector(x,n):
    if not isinstance(x,(list,tuple)) or len(x)!=n:raise ValueError('Invalid vector shape')
    return [real(v) for v in x]
def canonical_real_csr(a):
    if not isinstance(a,dict) or not isinstance(a.get('values'),(list,tuple)) or len(a['values'])>4096:raise ValueError('Expected bounded real CSR')
    values=[real(v) for v in a['values']]
    if any(v==0 for v in values):raise ValueError('Explicit zero CSR entry')
    pattern=canonical_csr(dict(rows=a.get('rows'),cols=a.get('cols'),rowPtr=a.get('rowPtr'),columns=a.get('columns'),values=[1]*len(values)))
    return dict(pattern,values=values)
def total(xs):
    s=c=0.
    for x in xs:
        t=s+x;c+=(s-t)+x if abs(s)>=abs(x) else (x-t)+s;s=t
    return s+c
def pair(a,b):
    if a==0 or b==0:return 0.,0.
    p=a*b
    if not isfinite(p) or abs(p)<PRODUCT_MIN:raise ValueError('Unresolved product expansion')
    def split(x):
        z=134217729*x;h=z-(z-x);return h,x-h
    ah,al=split(a);bh,bl=split(b)
    return p,al*bl-(((p-ah*bh)-al*bh)-ah*bl)
def acc(base,pairs):
    partials=[]
    def add(v):
        j=0
        for y in partials:
            if abs(v)<abs(y):v,y=y,v
            h=v+y;l=y-(h-v)
            if l!=0:partials[j]=l;j+=1
            v=h
        del partials[j:];partials.append(v)
    add(base)
    for a,b in pairs:
        p,e=pair(a,b);add(p);add(e)
    x=total(partials)
    if not isfinite(x):raise ValueError('Unresolved accumulation')
    return x if x else 0.
def norm(x):return hypot(*x)
def maxabs(x):return max(map(abs,x),default=0.)
def dot(x,y):return acc(0.,zip(x,y))
def row(m,i,x,base=0.,sign=1.,off=False):
    return acc(base,((sign*m['values'][k],x[m['columns'][k]]) for k in range(m['rowPtr'][i],m['rowPtr'][i+1]) if not off or m['columns'][k]!=i))
def matvec(m,x):return [row(m,i,x) for i in range(m['rows'])]
def residual(m,b,x):return [row(m,i,x,v,-1.) for i,v in enumerate(b)]
def csr_matvec_real(a,x):
    m=canonical_real_csr(a);return matvec(m,vector(x,m['cols']))
def scale(x):
    a=maxabs(x);return 1. if a==0 else 2.**floor(log2(a))
def checked(x,cap=1e100):
    if not isfinite(x) or abs(x)>cap or (x!=0 and abs(x)<NORMAL):raise ValueError('Unresolved iterate')
    return x
def divided(a,b):
    if b==0:raise ValueError('Singular division')
    x=a/b
    if a!=0 and x==0:raise ValueError('Underflow')
    return checked(x)
def prepare(a,rhs,tolerance,max_iterations,diagonal):
    m=canonical_real_csr(a)
    if m['rows']!=m['cols']:raise ValueError('Expected square CSR')
    b=vector(rhs,m['cols']);count(max_iterations,0,256)
    if type(tolerance) not in (int,float) or not 1e-12<=tolerance<=1 or not isfinite(tolerance):raise ValueError('Tolerance must be in [1e-12,1]')
    a_scale,b_scale=scale(m['values']),scale(b);a=dict(m,values=[v/a_scale for v in m['values']]);bn=[v/b_scale for v in b]
    diag=[0.]*m['rows'];anorm=0.
    for i in range(m['rows']):
        s=0.
        for k in range(m['rowPtr'][i],m['rowPtr'][i+1]):
            s+=abs(m['values'][k])
            if m['columns'][k]==i:diag[i]=a['values'][k]
        anorm=max(anorm,s)
    if diagonal and any(abs(d)<1e-12 for d in diag):raise ValueError('Unresolved diagonal preconditioner/stationary pivot')
    return dict(m=m,b=b,a=a,bn=bn,bs=b_scale,factor=b_scale/a_scale,diag=diag,anorm=anorm,bnorm=norm(b),bnormN=norm(bn),bmax=maxabs(b),tolerance=tolerance,maxIterations=max_iterations)
class State:
    def __init__(self,p):
        self.p=p;self.x=[0.]*p['m']['cols'];self.z=self.x.copy();self.r=p['b'].copy();self.matvecs=0
        first=0. if p['bnorm']==0 else 1.
        self.trace=[dict(residual=p['bnorm'],relativeResidual=first,backwardError=first,estimatedRelativeResidual=first,cycle=0,inner=0)]
    def commit(self,candidate,estimated,cycle,inner):
        p=self.p;nx=[]
        for v in candidate:
            checked(v);w=v*p['factor']
            if v!=0 and w==0:raise ValueError('Underflow physical iterate')
            nx.append(checked(w,1e200))
        self.matvecs+=1;nr=residual(p['m'],p['b'],nx);rn=norm(nr);relative=rn/p['bnorm'];den=p['anorm']*maxabs(nx)+p['bmax'];backward=0. if den==0 else maxabs(nr)/den
        if not isfinite(relative) or not isfinite(backward):raise ValueError('Unresolved residual')
        self.x=nx;self.z=candidate.copy();self.r=nr
        self.trace.append(dict(residual=rn,relativeResidual=relative,backwardError=backward,estimatedRelativeResidual=estimated,cycle=cycle,inner=inner))
        return relative<=p['tolerance']*(1-64*EPS)
    def done(self,status,iterations,restarts,arnoldi=None):
        return dict(status=status,iterations=iterations,restarts=restarts,solution=self.x,residualVector=self.r,matvecs=self.matvecs,trace=self.trace,arnoldi=arnoldi)
def normalized_residual(s,p):
    r=[]
    for v in s.r:
        y=v/p['bs']
        if v!=0 and y==0:raise ValueError('Underflow residual scaling')
        r.append(checked(y))
    return r
def triangular(R,g,j):
    y=[0.]*(j+1)
    for i in range(j,-1,-1):
        row_scale=max(abs(R[k][i]) for k in range(i,j+1))
        if not abs(R[i][i])>64*EPS*row_scale:return None
        y[i]=divided(acc(g[i],((-R[k][i],y[k]) for k in range(i+1,j+1))),R[i][i])
    return y
def csr_gmres(a,rhs,restart=20,max_iterations=128,tolerance=1e-8,preconditioner='none'):
    if preconditioner not in ('none','diagonal'):raise ValueError('Unknown preconditioner')
    p=prepare(a,rhs,tolerance,max_iterations,preconditioner=='diagonal');n=p['m']['rows'];count(restart,1,32);restart=min(restart,n)
    s=State(p);iterations=restarts=0;arnoldi=None
    if p['bnorm']==0 or tolerance==1:return s.done('converged',0,0)
    try:
        while iterations<max_iterations:
            r=normalized_residual(s,p);beta=norm(r)
            if not beta>0:return s.done('breakdown',iterations,restarts,arnoldi)
            base=s.z.copy();V=[[x/beta for x in r]];Z=[];H=[];R=[];cs=[];sn=[];g=[beta];cycle=restarts+1
            arnoldi=dict(basis=V,preconditionedBasis=Z,hessenberg=H)
            for j in range(restart):
                if iterations>=max_iterations:break
                iterations+=1;z=[divided(v,p['diag'][i]) if preconditioner=='diagonal' else v for i,v in enumerate(V[j])]
                s.matvecs+=1;w=matvec(p['a'],z);w0=norm(w);h=[0.]*(j+2)
                for _ in range(2):
                    for i in range(j+1):
                        d=dot(V[i],w);h[i]=acc(h[i],[(1.,d)]);w=[acc(v,[(-d,q)]) for v,q in zip(w,V[i])]
                h[j+1]=norm(w);Z.append(z);H.append(h.copy());happy=h[j+1]<=64*EPS*n*w0
                if not happy:V.append([v/h[j+1] for v in w])
                col=h.copy()
                for i in range(j):
                    u,v=col[i],col[i+1];col[i]=acc(0.,[(cs[i],u),(sn[i],v)]);col[i+1]=acc(0.,[(-sn[i],u),(cs[i],v)])
                rho=hypot(col[j],col[j+1])
                if not rho>64*EPS*w0:return s.done('breakdown',iterations,restarts,arnoldi)
                c,ss=col[j]/rho,col[j+1]/rho;cs.append(c);sn.append(ss);col[j]=rho;col[j+1]=0.;R.append(col)
                old=g[j];g[j]=acc(0.,[(c,old)]);g.append(acc(0.,[(-ss,old)]))
                y=triangular(R,g,j)
                if y is None:return s.done('breakdown',iterations,restarts,arnoldi)
                candidate=[acc(v,((q,Z[i][k]) for i,q in enumerate(y))) for k,v in enumerate(base)]
                if s.commit(candidate,abs(g[j+1])/p['bnormN'],cycle,j+1):return s.done('converged',iterations,restarts,arnoldi)
                if happy:return s.done('breakdown',iterations,restarts,arnoldi)
            if iterations<max_iterations:restarts+=1
        return s.done('iterationLimit',iterations,restarts,arnoldi)
    except (ValueError,OverflowError):return s.done('numericalBreakdown',iterations,restarts,arnoldi)
def csr_stationary(a,rhs,method='jacobi',max_iterations=128,tolerance=1e-8):
    if method not in ('jacobi','gauss-seidel'):raise ValueError('Unknown stationary method')
    p=prepare(a,rhs,tolerance,max_iterations,True);s=State(p);iterations=0
    if p['bnorm']==0 or tolerance==1:return s.done('converged',0,0)
    try:
        while iterations<max_iterations:
            iterations+=1;nx=s.z.copy()
            for i in range(len(nx)):nx[i]=divided(row(p['a'],i,s.z if method=='jacobi' else nx,p['bn'][i],-1.,True),p['diag'][i])
            if s.commit(nx,None,1,iterations):return s.done('converged',iterations,0)
        return s.done('iterationLimit',iterations,0)
    except (ValueError,OverflowError):return s.done('numericalBreakdown',iterations,0)
