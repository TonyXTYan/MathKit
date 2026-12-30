"""Bounded unilateral analytic transforms and causal response."""
import math
def _bound(x,lo,hi):
    if type(x) not in (int,float) or not lo<=x<=hi or not math.isfinite(x):raise ValueError('outside numerical domain')
    return x
def _rate(a):return _bound(a,-50,50)
def _vrate(a):return _bound(a,-20,20)
def _time(t):return _bound(t,-10,10)
def _ptime(t):return _bound(t,0,10)
def _mul(x,y):return (x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def _scalar(x,k):return (x[0]*k,x[1]*k)
def _reciprocal(x,y):
    r=math.hypot(x,y)
    if r<1e-12:raise ValueError('pole separation below 1e-12')
    d=r*r;return (x/d,-y/d)
def _shift(a,sigma,omega):
    _rate(a);_bound(sigma,-1000,1000);_bound(omega,-1000,1000)
    if not sigma>a:raise ValueError('outside unilateral ROC')
    return sigma-a
def laplace_exponential_polynomial(a,k,sigma,omega):
    d=_shift(a,sigma,omega)
    if type(k) is not int or not 0<=k<=8:raise ValueError('degree in [0,8]')
    z=_reciprocal(d,omega);w=z
    for j in range(1,k+1):w=_scalar(_mul(w,z),j)
    return w
def laplace_oscillation(kind,a,freq,sigma,omega):
    d=_shift(a,sigma,omega);_rate(freq)
    if kind not in ('cos','sin'):raise ValueError('unknown oscillator')
    if freq==0:return (0.,0.) if kind=='sin' else _reciprocal(d,omega)
    product=_mul(_reciprocal(d,omega-freq),_reciprocal(d,omega+freq))
    return _mul((d,omega),product) if kind=='cos' else _scalar(product,freq)
def causal_green(a,t,tau=0):
    _rate(a);_time(t);_time(tau);dt=t-tau
    if dt>10:raise ValueError('causal lag exceeds 10')
    return 0. if dt<0 else math.exp(a*dt)
def _exprel_negative(z):
    if abs(z)<=1e-4:return 1+z*(1/2+z*(1/6+z*(1/24+z/120)))
    return math.expm1(z)/z
def exponential_convolution(a,b,t):
    _rate(a);_rate(b);_time(t)
    if t<=0:return 0.
    return (t*_exprel_negative(-abs(a-b)*t))*math.exp(max(a,b)*t)
def first_order_response(a,b,y0,t):
    _rate(a);_rate(b);_bound(y0,-1e6,1e6);_ptime(t)
    return y0*math.exp(a*t)+exponential_convolution(a,b,t)
def volterra_exponential_response(a,b,lam,t):
    _vrate(a);_vrate(b);_vrate(lam);_ptime(t)
    c=a+lam;C=exponential_convolution(c,b,t)
    return math.exp(c*t)+(b-a)*C if b>c else math.exp(b*t)+lam*C
def volterra_exponential_grid(a,b,lam,T,steps):
    _vrate(a);_vrate(b);_vrate(lam);_bound(T,1e-10,10)
    if type(steps) is not int or not 1<=steps<=4096:raise ValueError('grid step bound')
    h=T/steps;r=math.exp(a*h);q=r*(1+lam*h)
    times=[];values=[];auxiliary=[];z=0.
    for i in range(steps+1):
        t=i*h;f=math.exp(b*t);y=f+lam*z
        times.append(t);values.append(y);auxiliary.append(z)
        if i<steps:z=q*z+(r*h)*f
    return dict(times=times,values=values,auxiliary=auxiliary,step=h,homogeneousMultiplier=q,contractive=abs(q)<1)

def laplace_transform_info(kind,a,parameter):
    _rate(a)
    if kind=='poly':
        if type(parameter) is not int or not 0<=parameter<=8:raise ValueError('degree bound')
        poles=[dict(point=(a,0),order=parameter+1)]
    elif kind in ('cos','sin'):
        _rate(parameter)
        if parameter==0 and kind=='sin':
            return dict(roc='all-complex',boundary=None,poles=[],evaluatorRequiresRealGreaterThan=a)
        v=abs(parameter)
        poles=[dict(point=(a,0),order=1)] if v==0 else [dict(point=(a,-v),order=1),dict(point=(a,v),order=1)]
    else:raise ValueError('unknown transform family')
    return dict(roc='strict-right',boundary=a,poles=poles,evaluatorRequiresRealGreaterThan=a)
