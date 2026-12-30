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
def _exprel(z):
    return 1+z/2+z*z/6+z**3/24+z**4/120 if abs(z)<1e-4 else math.expm1(z)/z
def damped_oscillator_reference(x,v,omega,gamma,t):
    x,v=_bounded(x,-1e50,1e50),_bounded(v,-1e50,1e50)
    omega,gamma,t=_bounded(omega,2**-20,16),_bounded(gamma,0,16),_bounded(t,0,32)
    if t==0:return [x,v]
    q=math.sqrt(abs(omega-gamma)*(omega+gamma))
    z0=q*t
    if z0<1e-4:
        z2=z0*z0;sign=-1 if omega>=gamma else 1
        cd=sign*z2/2+z2*z2/24;sd=sign*z2/6+z2*z2/120
        e=math.exp(-gamma*t);S=e*t*(1+sd);D=e*((1-gamma*t)+cd-gamma*t*sd)
        return [x*(e*(1+cd)+gamma*S)+v*S,v*D-omega*omega*x*S]
    if omega>=gamma:
        z=q*t;e=math.exp(-gamma*t)
        C,S=e*math.cos(z),e*t*_sinc(z)
    else:
        slow=-omega*omega/(gamma+q);fast=-gamma-q;e=math.exp(slow*t);z=-2*q*t
        if q*t>=.05:
            A,B=(v-fast*x)/(2*q),(slow*x-v)/(2*q)
            u,w=A*e,B*math.exp(fast*t)
            return [u+w,slow*u+fast*w]
        C,S=.5*e*(1+math.exp(z)),e*t*_exprel(z)
    return [x*(C+gamma*S)+v*S,v*(C-gamma*S)-omega*omega*x*S]
def upwind_transport(values,c):
    p=_state(values);n=len(p);_dim(n,3,4096);c=_bounded(c,-1,1);a=abs(c)
    out=[]
    for i,u in enumerate(p):
        donor=p[(i+(-1 if c>=0 else 1))%n]
        out.append(u if u==donor or a==0 else donor if a==1 else _scaled_terms((1-a,a),(u,donor)))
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
    return [0. if boundary=='fixed' and i in (0,n-1) else _scaled_terms((m,1,.5*s,.5*s),(u,v[i],p[(i-1)%n],p[(i+1)%n])) for i,u in enumerate(p)]
def wave_step(previous,current,c,boundary='fixed'):
    p=_wave_state(current,boundary);n=len(p);old=_wave_state(previous,boundary,n);s,m=_weight(c)
    return [0. if boundary=='fixed' and i in (0,n-1) else _scaled_terms((2*m,-1,s,s),(u,old[i],p[(i-1)%n],p[(i+1)%n])) for i,u in enumerate(p)]
def laplace_jacobi(values,rows,cols):
    _dim(rows,3,128);_dim(cols,3,128);p=_state(values,rows*cols);out=p[:];residual=0.
    for i in range(1,rows-1):
        for j in range(1,cols-1):
            k=i*cols+j;v=_sum_terms(p[k-1],p[k+1],p[k-cols],p[k+cols])/4
            out[k]=v;residual=max(residual,abs(v-p[k]))
    return out,residual
