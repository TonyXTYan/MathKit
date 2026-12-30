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
_SCALE=2.**100
_SCALE2=_SCALE*_SCALE
def _grow(e,q):
    out=[]
    for v in e:
        s=q+v;b=s-q;lo=(q-(s-b))+(v-b)
        if lo:out.append(lo)
        q=s
    if q:out.append(q)
    return out
def _expansion(values):
    e=[]
    for v in values:e=_grow(e,v)
    return e
def _total(e):return sum(e)
def _add_product(e,a,b):
    p=a*b
    def split(x):
        t=134217729*x;h=t-(t-x);return h,x-h
    ah,al=split(a);bh,bl=split(b);lo=al*bl-(((p-ah*bh)-al*bh)-ah*bl)
    return _grow(_grow(e,lo),p)
def _scaled_product_add(c,a,b):return _total(_add_product([c*_SCALE],a*_SCALE,b))
def _scaled_difference_product(a,b,y0):return _total(_add_product(_add_product([_SCALE],a*_SCALE,y0),-b*_SCALE,y0))
def _exact_sum(xs):return _total(_expansion(xs))
def _squared_components(parts,w,v):
    d2=[]
    for a in parts:
        for b in parts:d2=_add_product(d2,a*_SCALE,b*_SCALE)
    ws=w*_SCALE;vs=v*_SCALE
    plus=_total(_add_product(_add_product(d2,ws,ws),vs,vs))
    sin_real=_total(_add_product(_add_product(d2,vs,vs),-ws,ws))
    cos_imag=_total(_add_product(_add_product([-x for x in d2],vs,vs),-ws,ws))
    cross=[]
    for a in parts:cross=_add_product(cross,2*a*_SCALE,ws)
    return plus,sin_real,cos_imag,_total(cross)
def _unscale_product(term,factor,den):
    return (term*(factor/den))/_SCALE2 if abs(term)<1e-200 else (term/_SCALE2/den)*factor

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
    l,r=math.hypot(d,omega-freq),math.hypot(d,omega+freq)
    if l<1e-12 or r<1e-12:raise ValueError('pole separation below 1e-12')
    den=(l*l)*(r*r);plus,sin_real,cos_imag,cross=_squared_components(_expansion([sigma,-a]),omega,freq)
    return (_unscale_product(plus,d,den),_unscale_product(cos_imag,omega,den)) if kind=='cos' else (_unscale_product(sin_real,freq,den),_unscale_product(cross,-freq,den))
def causal_green(a,t,tau=0):
    _rate(a);_time(t);_time(tau);dt=t-tau
    if _exact_sum([t,-tau,-10])>0:raise ValueError('causal lag exceeds 10')
    return 0. if dt<0 else math.exp(a*dt)
def _exprel_minus_one(z):
    if abs(z)<=.5:
        term=z/2;total=term
        for j in range(2,17):term*=z/(j+1);total+=term
        return total
    return math.expm1(z)/z-1
def _exprel_negative(z):
    if abs(z)<=1e-4:return 1+z*(1/2+z*(1/6+z*(1/24+z/120)))
    return math.expm1(z)/z
def exponential_convolution(a,b,t):
    _rate(a);_rate(b);_time(t)
    if t<=0:return 0.
    return (t*_exprel_negative(-abs(a-b)*t))*math.exp(max(a,b)*t)
def first_order_response(a,b,y0,t):
    _rate(a);_rate(b);_bound(y0,-1e6,1e6);_ptime(t)
    d=_exact_sum([a,-b]);z=-d*t;ea=math.exp(a*t)
    if abs(z)<=.5:return _exact_sum([(y0+t)*_SCALE,(t*_SCALE)*_exprel_minus_one(z)])*(ea/_SCALE)
    if d>0:return (_scaled_difference_product(a,b,y0)*(ea/_SCALE)-math.exp(b*t))/d
    return y0*ea+exponential_convolution(a,b,t)
def volterra_exponential_response(a,b,lam,t):
    _vrate(a);_vrate(b);_vrate(lam);_ptime(t)
    c=a+lam;z=_exact_sum([a,lam,-b])*t
    if abs(z)<=.5:return _exact_sum([_scaled_product_add(1,lam,t),(lam*_SCALE)*t*_exprel_minus_one(z)])*(math.exp(b*t)/_SCALE)
    C=exponential_convolution(c,b,t)
    return math.exp(c*t)+(b-a)*C if b>c else math.exp(b*t)+lam*C
def volterra_exponential_grid(a,b,lam,T,steps):
    _vrate(a);_vrate(b);_vrate(lam);_bound(T,1e-10,10)
    if type(steps) is not int or not 1<=steps<=4096:raise ValueError('grid step bound')
    h=T/steps;r=math.exp(a*h);q=r*(_scaled_product_add(steps,lam,T)/_SCALE/steps)
    force=math.expm1(_exact_sum([b,-a])*h)
    times=[];values=[];auxiliary=[];z=0.;y=1.
    for i in range(steps+1):
        t=i*h;f=math.exp(b*t);direct=f+lam*z
        if lam==0:y=f
        elif a!=b and abs(direct)>=.25*(abs(f)+abs(lam*z)):y=direct
        times.append(t);values.append(y);auxiliary.append(z)
        if i<steps:y=q*y+(r*f)*force;z=q*z+(r*h)*f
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
