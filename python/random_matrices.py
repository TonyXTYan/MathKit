"""Finite Gaussian matrix ensembles and bounded Jacobi spectral diagnostics."""
import math

def _shape(kind,n,m):
    if type(n) is not int or type(m) is not int or not 1<=n<=16 or not 1<=m<=32 or kind not in ('goe','gue','wishart') or (kind!='wishart' and m!=n): raise ValueError('bad ensemble shape')
    return n*(n+1)//2 if kind=='goe' else n*n if kind=='gue' else n*m

def ensemble_normals(kind,n,m,seed):
    count=_shape(kind,n,m)
    if type(seed) is not int or not 0<=seed<2**32: raise ValueError('bad seed')
    def uniform():
        nonlocal seed
        seed=(1664525*seed+1013904223)%2**32
        return (seed+.5)/2**32
    a=[]
    while len(a)<count:
        r=math.sqrt(-2*math.log(uniform())); p=2*math.pi*uniform()
        a.extend([r*math.cos(p),r*math.sin(p)])
    return a[:count]

def ensemble_matrix(kind,n,m,z):
    count=_shape(kind,n,m)
    if not isinstance(z,(list,tuple)) or len(z)!=count or any(type(x) not in (int,float) or abs(x)>1e6 or (x!=0 and abs(x)<1e-70) or not math.isfinite(x) for x in z): raise ValueError('bad normal variates')
    re=[[0.]*n for _ in range(n)]; im=[[0.]*n for _ in range(n)]; p=0
    if kind=='wishart':
        for i in range(n):
            for j in range(i,n): re[i][j]=re[j][i]=sum(z[i*m+k]*z[j*m+k]/m for k in range(m))
    else:
        for i in range(n):
            for j in range(i,n):
                scale=(math.sqrt(2/n) if i==j else 1/math.sqrt(n)) if kind=='goe' else (1/math.sqrt(n) if i==j else 1/math.sqrt(2*n))
                re[i][j]=re[j][i]=z[p]*scale; p+=1
                if kind=='gue' and i!=j: im[i][j]=z[p]*scale; im[j][i]=-im[i][j]; p+=1
    return re,im

def _jacobi(A, vectors=False):
    n=len(A); scale=max(abs(x) for row in A for x in row)
    q=[[float(i==j) for j in range(n)] for i in range(n)]
    if scale==0: return dict(values=[0.]*n,vectors=q,sweeps=0) if vectors else [0.]*n
    a=[[x/scale for x in row] for row in A]
    for sweep in range(81):
        off=max((abs(a[i][j]) for i in range(n) for j in range(i+1,n)),default=0.)
        if off<=2e-15:
            order=sorted(range(n), key=lambda i:a[i][i]); values=[a[i][i]*scale for i in order]
            return dict(values=values,vectors=[[r[i] for i in order] for r in q],sweeps=sweep) if vectors else values
        if sweep==80: break
        for i in range(n):
            for j in range(i+1,n):
                b=a[i][j]
                if abs(b)<=2e-15: continue
                d=a[j][j]-a[i][i]; t=2*b/(d+(-1 if d<0 else 1)*math.hypot(d,2*b)); c=1/math.sqrt(1+t*t); s=t*c
                if vectors:
                    for k in range(n):
                        u,v=q[k][i],q[k][j];q[k][i]=c*u-s*v;q[k][j]=s*u+c*v
                a[i][i]-=t*b; a[j][j]+=t*b; a[i][j]=a[j][i]=0.
                for k in range(n):
                    if k!=i and k!=j:
                        u,v=a[k][i],a[k][j]; a[k][i]=a[i][k]=c*u-s*v; a[k][j]=a[j][k]=s*u+c*v
    raise ValueError('Jacobi failed to converge')

def spectral_histogram(values,edges):
    def valid(a): return isinstance(a,(list,tuple)) and all(type(x) in (int,float) and abs(x)<=1.7976931348623157e308 and math.isfinite(x) for x in a)
    if not valid(values) or len(values)>16 or not valid(edges) or not 2<=len(edges)<=129: raise ValueError('bad histogram')
    # The public histogram domain is binary64, including Python integer inputs.
    values=list(map(float,values)); edges=list(map(float,edges))
    if any(x>=y for x,y in zip(edges,edges[1:])): raise ValueError('bad histogram')
    counts=[0]*(len(edges)-1); below=above=0
    for x in values:
        if x<edges[0]: below+=1
        elif x>edges[-1]: above+=1
        else:
            i=0
            while i<len(counts)-1 and x>=edges[i+1]: i+=1
            counts[i]+=1
    return dict(counts=counts,below=below,above=above)

def ensemble_spectrum(kind,n,m,z,edges):
    re,im=ensemble_matrix(kind,n,m,z)
    if kind=='gue':
        block=[[-im[i][j-n] if i<n<=j else im[i-n][j] if j<n<=i else re[i%n][j%n] for j in range(2*n)] for i in range(2*n)]
        v=_jacobi(block); scale=max(abs(x) for row in block for x in row)
        if any(abs(v[i]-v[i+1])>1e-11*scale for i in range(0,2*n,2)): raise ValueError('GUE pair mismatch')
        values=[(v[i]+v[i+1])/2 for i in range(0,2*n,2)]
    else: values=_jacobi(re)
    return dict(values=values,spacings=[y-x for x,y in zip(values,values[1:])],
                moment1=sum(re[i][i]/n for i in range(n)),
                moment2=sum((re[i][j]**2+im[i][j]**2)/n for i in range(n) for j in range(n)),
                **spectral_histogram(values,edges))

# Public bounded spectral references; same cyclic kernel as the ensemble API.
_EPS=2.220446049250313e-16
def _spectral_matrix(A,limit=32):
    if not isinstance(A,(list,tuple)) or not 1<=len(A)<=limit or any(not isinstance(r,(list,tuple)) or len(r)!=len(A) or any(type(x) not in (int,float) or abs(x)>1e100 or not math.isfinite(x) or (x!=0 and abs(x)<1e-200) for x in r) for r in A): raise ValueError('bad spectral matrix')
    A=[list(map(float,r)) for r in A];scale=max(abs(x) for r in A for x in r) or 1.
    if any(x!=0 and abs(x/scale)<1e-100 for r in A for x in r): raise ValueError('unresolved scale')
    return A,scale

def real_eigen2(A):
    A,scale=_spectral_matrix(A,2)
    if len(A)!=2:raise ValueError('expected 2x2')
    (a,b),(c,d)=A;x,y,z,w=(v/scale for v in (a,b,c,d));center=a/2+d/2;h=(a/2-d/2)/scale;m=center/scale
    exact=all(v.is_integer() and abs(v)<=2**24 for v in (a,b,c,d))
    delta=((a-d)**2+4*b*c)/4/scale/scale if exact else h*h+y*z
    def unresolved():return dict(kind='unresolved',values=None,discriminantScaled=delta)
    if b==0 or c==0:
        roots=[[u,0.] for u in sorted((a,d))];kind='real' if a!=d else 'scalar' if b==c==0 else 'defective'
    elif not exact and abs(delta)<=64*_EPS*(h*h+abs(y*z)):return unresolved()
    elif delta==0:roots=[[center,0.]]*2;kind='defective'
    elif delta<0:roots=[[center,-math.sqrt(-delta)*scale],[center,math.sqrt(-delta)*scale]];kind='complex'
    else:
        r=math.sqrt(delta);large=m+(-r if m<0 else r);det=(a*d-b*c)/scale/scale if exact else x*w-y*z
        if not exact and abs(det)<=64*_EPS*(abs(x*w)+abs(y*z)):return unresolved()
        small=det/large;roots=[[u,0.] for u in sorted((large*scale,small*scale))];kind='real'
        if roots[0][0]==roots[1][0]:return unresolved()
    if any(not math.isfinite(v) for r in roots for v in r):return unresolved()
    return dict(kind=kind,values=roots,discriminantScaled=delta)

def _dot(a,b):
    s=c=0.
    for u,v in zip(a,b):
        p=u*v;t=s+p;c+=(s-t)+p if abs(s)>=abs(p) else (p-t)+s;s=t
    return s+c

def symmetric_eigen(A):
    A,scale=_spectral_matrix(A);n=len(A)
    if any(A[i][j]!=A[j][i] for i in range(n) for j in range(n)):raise ValueError('expected exact stored symmetry')
    S=[[v/scale for v in r] for r in A];e=_jacobi(S,True);Q=e['vectors'];ls=e['values'];cols=list(zip(*Q))
    residuals=[math.hypot(*(_dot(r,v)-ls[j]*v[i] for i,r in enumerate(S))) for j,v in enumerate(cols)]
    orth=math.hypot(*(_dot(u,v)-float(i==j) for i,u in enumerate(cols) for j,v in enumerate(cols)))
    if math.hypot(*residuals)>64*n*_EPS or orth>64*n*_EPS:raise ValueError('unresolved eigenpairs')
    return dict(values=[v*scale for v in ls],vectors=Q,scale=scale,sweeps=e['sweeps'],residualsScaled=residuals,orthogonalityResidual=orth)

def _boundary(v,scale):
    if type(v) not in (int,float) or abs(v)>1e100 or not math.isfinite(v) or (v!=0 and abs(v)<1e-200):raise ValueError('bad spectral boundary')
    v=float(v);z=v/scale
    if not math.isfinite(z) or (v!=0 and abs(z)<1e-100):raise ValueError('bad spectral boundary')
    return z

def spectral_projector(A,lo,hi):
    e=symmetric_eigen(A);n=len(A);q=e['vectors'];l=_boundary(lo,e['scale']);h=_boundary(hi,e['scale']);ls=[v/e['scale'] for v in e['values']];margin=64*n*_EPS
    if not l<h or any(min(abs(v-l),abs(v-h))<=margin for v in ls):raise ValueError('unresolved spectral interval')
    ids=[i for i,v in enumerate(ls) if l<v<h];other=[i for i,v in enumerate(ls) if not l<v<h]
    gap=min(abs(ls[i]-ls[j]) for i in ids for j in other) if ids and other else None
    sensitivity=0. if gap is None else (math.hypot(*e['residualsScaled'])+8*n*_EPS)/gap
    if not math.isfinite(sensitivity) or sensitivity>1e-6:raise ValueError('unresolved spectral subspace')
    P=[[float(i==j) if len(ids)==n else _dot([r[k] for k in ids],[s[k] for k in ids]) for j,s in enumerate(q)] for i,r in enumerate(q)]
    return dict(projector=P,rank=len(ids),indices=ids,marginScaled=margin,gapScaled=gap,sensitivity=sensitivity)

def symmetric_resolvent(A,shift):
    A,_=_spectral_matrix(A);e=symmetric_eigen(A);n=len(A);q=e['vectors'];scale=e['scale'];z=_boundary(shift,scale);d=[v/scale-z for v in e['values']];distance=min(map(abs,d))
    if distance<=64*n*_EPS:raise ValueError('unresolved spectral shift')
    R=[[_dot([v/t for v,t in zip(r,d)],s)/scale for s in q] for r in q]
    if any(not math.isfinite(v) for r in R for v in r):raise ValueError('unresolved resolvent')
    B=[[v/scale-(z if i==j else 0.) for j,v in enumerate(r)] for i,r in enumerate(A)];C=[[v*scale for v in r] for r in R];cols=list(zip(*C))
    residual=math.hypot(*(_dot(r,c)-float(i==j) for i,r in enumerate(B) for j,c in enumerate(cols)))
    if not math.isfinite(residual) or residual>1e-8:raise ValueError('unresolved resolvent residual')
    return dict(matrix=R,distanceScaled=distance,residual=residual)
