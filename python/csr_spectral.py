"""Canonical bounded integer CSR, symmetric spectral/Krylov reference."""
import math
CAP=1000000
def _int(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi:raise ValueError('Integer outside CSR reference domain')
    return x
def _vector(x,n,lo,hi):
    if not isinstance(x,(list,tuple)) or len(x)!=n:raise ValueError('Invalid vector shape')
    return [_int(v,lo,hi) for v in x]
def canonical_csr(a):
    if not isinstance(a,dict):raise ValueError('Expected CSR object')
    rows,cols=_int(a.get('rows'),1,256),_int(a.get('cols'),1,256)
    if not isinstance(a.get('values'),(list,tuple)):raise ValueError('Expected values')
    nnz=_int(len(a['values']),0,4096);values=_vector(a['values'],nnz,-CAP,CAP)
    columns=_vector(a.get('columns'),nnz,0,cols-1);rowPtr=_vector(a.get('rowPtr'),rows+1,0,nnz)
    if rowPtr[0]!=0 or rowPtr[-1]!=nnz:raise ValueError('Invalid CSR endpoints')
    for i in range(rows):
        if rowPtr[i]>rowPtr[i+1]:raise ValueError('CSR pointers must be monotone')
        prev=-1
        for j in range(rowPtr[i],rowPtr[i+1]):
            if columns[j]<=prev or values[j]==0:raise ValueError('CSR requires unique sorted columns and nonzero values')
            prev=columns[j]
    return dict(rows=rows,cols=cols,rowPtr=rowPtr,columns=columns,values=values)
def _transpose(m):
    n,k=m['rows'],m['cols'];ptr=[0]*(k+1);cols=[0]*len(m['values']);v=cols[:]
    for c in m['columns']:ptr[c+1]+=1
    for i in range(k):ptr[i+1]+=ptr[i]
    nxt=ptr[:]
    for i in range(n):
        for j in range(m['rowPtr'][i],m['rowPtr'][i+1]):
            c=m['columns'][j];p=nxt[c];nxt[c]+=1;cols[p]=i;v[p]=m['values'][j]
    return dict(rows=k,cols=n,rowPtr=ptr,columns=cols,values=v)
def csr_transpose_exact(a):return _transpose(canonical_csr(a))
def _matvec(m,x):
    return [sum(m['values'][k]*x[m['columns'][k]] for k in range(m['rowPtr'][i],m['rowPtr'][i+1])) for i in range(m['rows'])]
def csr_matvec_exact(a,x):
    m=canonical_csr(a);return _matvec(m,_vector(x,m['cols'],-CAP,CAP))
def _spectral(a):
    m=canonical_csr(a);n=m['rows']
    if n!=m['cols'] or n>32 or any(abs(v)>1000 for v in m['values']):raise ValueError('Spectral domain: square n<=32, |Aij|<=1000')
    if m!=_transpose(m):raise ValueError('Expected exactly symmetric CSR')
    lower,upper=math.inf,-math.inf
    for i in range(n):
        diag=radius=0
        for j in range(m['rowPtr'][i],m['rowPtr'][i+1]):
            if m['columns'][j]==i:diag=m['values'][j]
            else:radius+=abs(m['values'][j])
        lower=min(lower,diag-radius);upper=max(upper,diag+radius)
    return m,lower,upper
def _rat(a,b):
    g=math.gcd(a,b);return [a//g,b//g]
def _dot_exact(a,b):return sum(x*y for x,y in zip(a,b))
def csr_rayleigh_certificate(a,x):
    m,lower,upper=_spectral(a);v=_vector(x,m['cols'],-1000,1000);av=_matvec(m,v);xx=_dot_exact(v,v)
    if xx==0:raise ValueError('Zero vector')
    xv,yy=_dot_exact(v,av),_dot_exact(av,av);r=yy*xx-xv*xv
    if r<0:raise RuntimeError('Internal Cauchy certificate failure')
    return dict(rayleigh=_rat(xv,xx),residualSquared=_rat(r,xx*xx),normSquared=xx,exactEigenpair=r==0,lower=lower,upper=upper,image=av)
def _sum(a):
    s=c=0.
    for v in a:
        t=s+v;c+=((s-t)+v) if abs(s)>=abs(v) else ((v-t)+s);s=t
    return s+c
def _dot(a,b):return _sum(x*y for x,y in zip(a,b))
def _norm(a):return math.hypot(*a)
def _float_matvec(m,x):
    return [_sum(m['values'][k]*x[m['columns'][k]] for k in range(m['rowPtr'][i],m['rowPtr'][i+1])) for i in range(m['rows'])]
def _true_residual(m,b,x):
    out=[]
    for i in range(m['rows']):
        terms=[b[i]]
        for k in range(m['rowPtr'][i],m['rowPtr'][i+1]):
            a=-m['values'][k];v=x[m['columns'][k]]
            if abs(v)>2**500:return math.nan
            product=a*v;t=134217729*v;hi=t-(t-v);lo=v-hi
            terms.extend([product,(a*hi-product)+a*lo])
        out.append(math.fsum(terms))
    return _norm(out)
def _inspect(m,v):
    image=_float_matvec(m,v);vn=_norm(v);rayleigh=_dot(v,image)/_dot(v,v)
    residual=_norm([u-rayleigh*x for u,x in zip(image,v)])/vn
    if not math.isfinite(rayleigh) or not math.isfinite(residual):raise ValueError('Nonfinite iteration')
    return image,rayleigh,residual
def csr_power_sequence(a,initial,iterations):
    m,lower,upper=_spectral(a);v0=_vector(initial,m['cols'],-1000,1000);_int(iterations,0,128);vn=_norm(v0)
    if vn==0:raise ValueError('Zero initial direction')
    v=[x/vn for x in v0];image0=_matvec(m,v0)
    xx=_dot_exact(v0,v0);xy=_dot_exact(v0,image0);yy=_dot_exact(image0,image0)
    trace=[dict(rayleigh=xy/xx,residual=math.sqrt((yy*xx-xy*xy)/(xx*xx)))]
    w0=_norm(image0)
    if w0==0 or iterations==0:return dict(status='zero-image' if w0==0 else 'iterations',iterations=0,vector=v,trace=trace,lower=lower,upper=upper)
    v=[x/w0 for x in image0]
    for k in range(1,iterations+1):
        image,rayleigh,residual=_inspect(m,v);w=_norm(image);trace.append(dict(rayleigh=rayleigh,residual=residual))
        if w<=64*math.ulp(1.)*max(abs(lower),abs(upper)) or k==iterations:return dict(status='unresolved-image' if w<=64*math.ulp(1.)*max(abs(lower),abs(upper)) else 'iterations',iterations=k,vector=v,trace=trace,lower=lower,upper=upper)
        v=[x/w for x in image]
    raise RuntimeError('Internal power failure')
def csr_conjugate_gradient(a,rhs,iterations,tolerance):
    m,lower,upper=_spectral(a);b=_vector(rhs,m['cols'],-CAP,CAP);_int(iterations,0,128)
    if lower<=0:raise ValueError('CG requires positive Gershgorin lower bound')
    if type(tolerance) not in (int,float) or not 1e-12<=tolerance<=1:raise ValueError('Invalid relative tolerance')
    x=[0.]*len(b);r=b[:];p=r[:];rr=_dot(r,r);bnorm=_norm(b);trace=[dict(residual=bnorm,errorBound=bnorm/lower)]
    def done(status):return dict(status=status,iterations=len(trace)-1,solution=x,trace=trace,lower=lower,upper=upper)
    if bnorm==0 or tolerance==1:return done('converged')
    for _ in range(iterations):
        ap=_float_matvec(m,p);den=_dot(p,ap)
        if not(den>0 and rr>0 and math.isfinite(den) and math.isfinite(rr)):return done('breakdown')
        alpha=rr/den;next_x=[v+alpha*d for v,d in zip(x,p)];rn=[v-alpha*d for v,d in zip(r,ap)]
        if not all(map(math.isfinite,next_x+rn)):return done('breakdown')
        true_r=_true_residual(m,b,next_x)
        if not math.isfinite(true_r):return done('breakdown')
        x=next_x;trace.append(dict(residual=true_r,errorBound=true_r/lower))
        if true_r<=tolerance*bnorm*(1-16*math.ulp(1.)):return done('converged')
        rrn=_dot(rn,rn)
        if not(rrn>0 and math.isfinite(rrn)):return done('breakdown')
        beta=rrn/rr;p=[v+beta*u for v,u in zip(rn,p)];r=rn;rr=rrn
        if not all(map(math.isfinite,p)):return done('breakdown')
    return done('iterations')
