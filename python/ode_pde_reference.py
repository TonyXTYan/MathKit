"""Bounded exact-solution references and finite differences, not a replacement integrator."""
import math
def _bounded(x,lo,hi):
    if type(x) not in (int,float) or not lo<=x<=hi:raise ValueError('Value outside reference domain')
    return float(x)
def _sum_terms(*a):
    total=correction=0.
    for x in a:
        nxt=total+x
        correction+=((total-nxt)+x) if abs(total)>=abs(x) else ((x-nxt)+total)
        total=nxt
    return total+correction
def _scaled_terms(weights,values):
    maximum=max(map(abs,values))
    k=2**52 if 0<maximum<2.**-970 else 1.
    return _sum_terms(*(v*k*w for w,v in zip(weights,values)))/k
# Bounded six-factor expansions, common scale 2^192.
def _grow(e,x):
    q=x;out=[]
    for v in e:
        t=q+v;b=t-q;lo=(q-(t-b))+(v-b)
        if lo!=0:out.append(lo)
        q=t
    if q!=0:out.append(q)
    return out
def _product_parts(a,b):
    def split(x):
        t=134217729*x;h=t-(t-x);return h,x-h
    p=a*b;ah,al=split(a);bh,bl=split(b)
    return al*bl-(((p-ah*bh)-al*bh)-ah*bl),p
def _expanded(terms):
    e=[]
    for factors in terms:
        if any(x==0 for x in factors):continue
        a=sorted((x*2.**32 for x in factors),key=abs,reverse=True);part=[a[0]]
        for b in a[1:]:
            nxt=[]
            for x in part:
                lo,hi=_product_parts(x,b);nxt=_grow(_grow(nxt,lo),hi)
            part=nxt
        pad=2.**(32*(6-len(a)))
        for x in part:e=_grow(e,x*pad)
    return math.fsum(e)*2.**-192
def _precise_weighted(weights,values,terms):
    r=_scaled_terms(weights,values);m=max(map(abs,values))
    return r if m>=2.**-970 and abs(r)>=.125*m else _expanded(terms)
def _near_damping(x,v,omega,gamma,t,q):
    z2=(q*t)**2*(-1 if omega>=gamma else 1);cd=sd=0.;a=b=1.
    for k in range(1,9):
        a*=z2/((2*k-1)*(2*k));b*=z2/((2*k)*(2*k+1));cd+=a;sd+=b
    pos=_expanded(((x,),(v,t),(gamma,x,t),(cd,x),(sd,v,t),(sd,gamma,x,t)))
    vel=_expanded(((v,),(-1,gamma,v,t),(-1,omega,omega,x,t),(cd,v),(-1,sd,gamma,v,t),(-1,sd,omega,omega,x,t)))
    e=math.exp(-gamma*t);return [e*pos,e*vel]
def _overdamped(x,v,omega,gamma,t,q):
    if x==0 and v==0:return [0.,0.]
    slow=-omega*omega/(gamma+q);fast=-gamma-q
    scale=2.**(-max(-1022,math.floor(math.log2(max(abs(x),abs(v))))));X=x*scale;V=v*scale
    a=_expanded(((V,),(-1,fast,X)));b=_expanded(((V,),(-1,slow,X)))
    residual=_expanded(((V,V),(2,gamma,X,V),(omega,omega,X,X)))
    if abs(a)<abs(b) and b!=0:a=residual/b
    elif a!=0:b=residual/a
    def decay(amplitude,z):
        e=math.exp(z/2);return (amplitude*e)*e
    A=(a/(2*q))/scale;B=(-b/(2*q))/scale
    return [_expanded(((decay(A,slow*t),),(decay(B,fast*t),))),
            _expanded(((decay(slow*A,slow*t),),(decay(fast*B,fast*t),)))]
def _dim(n,lo,hi):
    if type(n) is not int or not lo<=n<=hi:raise ValueError('Invalid grid dimension')
def _state(a,n=None):
    if not isinstance(a,(list,tuple)) or (n is not None and len(a)!=n) or not 3<=len(a)<=16384:raise ValueError('Invalid grid')
    return [_bounded(v,-1e100,1e100) for v in a]
def logistic_reference(x,r,t):
    x,r,t=_bounded(x,0,1),_bounded(r,-16,16),_bounded(t,0,32)
    if x in (0,1) or r==0 or t==0:return x
    z=math.log(x)-math.log1p(-x)+r*t
    if z>=0:return 1/(1+math.exp(-z))
    e=math.exp(z);return e/(1+e)
def _sinc(z):
    return 1-z*z/6+z**4/120 if abs(z)<1e-4 else math.sin(z)/z
def damped_oscillator_reference(x,v,omega,gamma,t):
    x,v=_bounded(x,-1e50,1e50),_bounded(v,-1e50,1e50)
    omega,gamma,t=_bounded(omega,2**-20,16),_bounded(gamma,0,16),_bounded(t,0,32)
    if t==0:return [x,v]
    q=math.sqrt(abs(omega-gamma)*(omega+gamma))
    z0=q*t
    if z0<.05:return _near_damping(x,v,omega,gamma,t,q)
    if omega<gamma:return _overdamped(x,v,omega,gamma,t,q)
    z=q*t;e=math.exp(-gamma*t);C,S=e*math.cos(z),e*t*_sinc(z)
    return [_expanded(((x,C),(x,gamma,S),(v,S))),_expanded(((v,C),(-1,v,gamma,S),(-1,omega,omega,x,S)))]
def upwind_transport(values,c):
    p=_state(values);n=len(p);_dim(n,3,4096);c=_bounded(c,-1,1);a=abs(c)
    out=[]
    for i,u in enumerate(p):
        donor=p[(i+(-1 if c>=0 else 1))%n]
        out.append(u if u==donor or a==0 else donor if a==1 else _precise_weighted((1-a,a),(u,donor),((u,),(-1,a,u),(a,donor))))
    return out
def _wave_state(values,boundary,n=None):
    p=_state(values,n);_dim(len(p),3,4096)
    if boundary not in ('periodic','fixed') or boundary=='fixed' and (p[0]!=0 or p[-1]!=0):raise ValueError('Invalid wave boundary')
    return p
def _weight(c):
    c=_bounded(c,0,1);s=c*c
    if c>0 and s<2.**-1021:raise ValueError('Under-resolved squared Courant number')
    return s,(1-c)*(1+c)
def wave_start(values,vdt,c,boundary='fixed'):
    p=_wave_state(values,boundary);n=len(p);v=_wave_state(vdt,boundary,n);s,m=_weight(c)
    return [0. if boundary=='fixed' and i in (0,n-1) else _precise_weighted((m,1,.5*s,.5*s),(u,v[i],p[(i-1)%n],p[(i+1)%n]),((u,),(v[i],),(-1,c,c,u),(.5,c,c,p[(i-1)%n]),(.5,c,c,p[(i+1)%n]))) for i,u in enumerate(p)]
def wave_step(previous,current,c,boundary='fixed'):
    p=_wave_state(current,boundary);n=len(p);old=_wave_state(previous,boundary,n);s,m=_weight(c)
    return [0. if boundary=='fixed' and i in (0,n-1) else _precise_weighted((2*m,-1,s,s),(u,old[i],p[(i-1)%n],p[(i+1)%n]),((2,u),(-1,old[i]),(-2,c,c,u),(c,c,p[(i-1)%n]),(c,c,p[(i+1)%n]))) for i,u in enumerate(p)]
def laplace_jacobi(values,rows,cols):
    _dim(rows,3,128);_dim(cols,3,128);p=_state(values,rows*cols);out=p[:];residual=0.
    for i in range(1,rows-1):
        for j in range(1,cols-1):
            k=i*cols+j;v=_sum_terms(p[k-1],p[k+1],p[k-cols],p[k+cols])/4
            out[k]=v;residual=max(residual,abs(v-p[k]))
    return out,residual
