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

def _jacobi(A):
    n=len(A); scale=max(abs(x) for row in A for x in row)
    if scale==0: return [0.]*n
    a=[[x/scale for x in row] for row in A]
    for sweep in range(81):
        off=max((abs(a[i][j]) for i in range(n) for j in range(i+1,n)),default=0.)
        if off<=2e-15: return sorted(a[i][i]*scale for i in range(n))
        if sweep==80: break
        for i in range(n):
            for j in range(i+1,n):
                b=a[i][j]
                if abs(b)<=2e-15: continue
                d=a[j][j]-a[i][i]; t=2*b/(d+(-1 if d<0 else 1)*math.hypot(d,2*b)); c=1/math.sqrt(1+t*t); s=t*c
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
