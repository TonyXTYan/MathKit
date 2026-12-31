"""Bounded second-kind integer cylindrical Bessel on positive real argument."""
import math,sys
from fractions import Fraction
from .bessel_j import bessel_j_jet
GAMMA=0.57721566490153286060651209
EPS=sys.float_info.epsilon

def _int(x,a,b):
    if type(x) is not int or not a<=x<=b:raise ValueError("bounded integer")
    return x
def _arg(x):
    if type(x) not in (int,float) or not 2**-30<=x<=8 or not math.isfinite(x):raise ValueError("positive bounded real")
    return float(x)
def _frac(r):return [str(r.numerator),str(r.denominator)]
def _harmonic(n):return sum((Fraction(1,j) for j in range(1,n+1)),Fraction(0))
def bessel_y_coefficients(n,terms):
    n=_int(n,-16,16);terms=_int(terms,1,12);k=abs(n)
    return dict(order=n,orderSign=(-1)**k if n<0 else 1,
        singular=[dict(power=2*j-k,ratio=_frac(Fraction(math.factorial(k-j-1),math.factorial(j)))) for j in range(k)],
        harmonicWeights=[_frac(_harmonic(j)+_harmonic(k+j)) for j in range(terms)])
def bessel_y_jet(n,x):
    n=_int(n,-16,16);x=_arg(x);k=abs(n);s=(-1)**k if n<0 else 1;pi=math.pi;a=[[],[],[]]
    def contribution(t,p):
        for v,w in zip(a,(t,p*t/x,p*(p-1)*t/(x*x))):v.append(w)
    t=1.
    if k:
        for j in range(k):t*=2/x
        for j in range(1,k):t*=j
        for j in range(k):
            contribution(-t/pi,2*j-k)
            if j<k-1:t*=x*x/(4*(j+1)*(k-j-1))
    t=1.
    for j in range(1,k+1):t*=x/(2*j)
    h0=0.;h1=sum(1/j for j in range(1,k+1))
    for j in range(97):
        contribution(-(h0+h1-2*GAMMA)*t/pi,k+2*j)
        t*=-(x*x)/(4*(j+1)*(k+j+1));h0+=1/(j+1);h1+=1/(k+j+1)
    J=bessel_j_jet(k,x);log=math.log(x/2);c=2/pi
    a[0].append(c*log*J['value'])
    a[1].extend((c*J['value']/x,c*log*J['derivative']))
    a[2].extend((2*c*J['derivative']/x,-c*J['value']/(x*x),c*log*J['secondDerivative']))
    y=[s*math.fsum(v) for v in a];ji=J['absoluteRoundoffIndicators']
    ind=[128*EPS*math.fsum(map(abs,v))+w for v,w in zip(a,(abs(c*log)*ji[0],c*ji[0]/x+abs(c*log)*ji[1],2*c*ji[1]/x+c*ji[0]/(x*x)+abs(c*log)*ji[2]))]
    if not all(map(math.isfinite,y+ind)):raise ArithmeticError("unresolved Bessel Y")
    jv,jd,jdd=(s*J[p] for p in ('value','derivative','secondDerivative'))
    wr=x*(jv*y[1]-jd*y[0]);expected=2/pi
    ode=[x*x*y[2],x*y[1],(x*x-k*k)*y[0]];scale=math.fsum(map(abs,ode))
    rr=[abs(v)>100*w for v,w in zip(y,ind)]
    return dict(value=y[0],derivative=y[1],secondDerivative=y[2],singularTerms=k,regularTerms=97,absoluteRoundoffIndicators=ind,relativeResolved=rr,
      relativeIndicators=[w/abs(v) if r else None for v,w,r in zip(y,ind,rr)],jValue=jv,jDerivative=jd,jSecondDerivative=jdd,scaledWronskian=wr,
      expectedScaledWronskian=expected,wronskianResidual=wr-expected,normalizedOdeResidual=math.fsum(ode)/scale if scale else None)
