"""Exact polynomial distribution pairings and bounded sum/difference Haar."""
from math import gcd,comb
def _integer(v,lo,hi):
    if type(v) is not int or not lo<=v<=hi:raise ValueError('Integer outside reference domain')
    return v
def _rational(a,b):
    g=gcd(a,b);return [a//g,b//g]
def _polynomial(c):
    if not isinstance(c,(list,tuple)) or not 1<=len(c)<=7:raise ValueError('Expected degree 0..6')
    return [_integer(v,-1000,1000) for v in c]
def _point(a,d):
    _integer(d,1,1024);return _integer(a,-4*d,4*d)
def _derive(p,order):
    _integer(order,0,6)
    for _ in range(order):p=[i*v for i,v in enumerate(p) if i]
    return p
def _common(d):return 420*d**6
def _eval_num(p,a,d):return sum(420*v*a**j*d**(6-j) for j,v in enumerate(p))
def polynomial_delta_pair(coefficients,a,den,order=0):
    p=_derive(_polynomial(coefficients),order);x=_point(a,den)
    return _rational((-1)**order*_eval_num(p,x,den),_common(den))
def polynomial_box_pair(coefficients,a,width,den,order=0):
    p=_derive(_polynomial(coefficients),order);x=_point(a,den);h=_integer(width,1,den)
    D=_common(den);sign=(-1)**order;delta=sign*_eval_num(p,x,den)
    total=sign*sum(v*comb(j,k)*x**(j-k)*h**k*den**(6-j)*(420//(k+1)) for j,v in enumerate(p) for k in range(0,j+1,2))
    second=sum(abs(v)*j*(j-1)*5**(j-2) for j,v in enumerate(p) if j>=2)
    error=abs(total-delta);bn=h*h*second;bd=6*den*den
    if error*bd>bn*D:raise RuntimeError('Internal mollification bound failure')
    return dict(pair=_rational(total,D),delta=_rational(delta,D),error=_rational(error,D),bound=_rational(bn,bd))
def polynomial_weak_jump(coefficients,lo,a,hi,den,left,right):
    p=_polynomial(coefficients);L,x,R=(_point(k,den) for k in (lo,a,hi))
    if not L<x<R:raise ValueError('Expected ordered interval/jump')
    l,r=_integer(left,-1000,1000),_integer(right,-1000,1000);D=_common(den)
    jump=(r-l)*_eval_num(p,x,den);boundary=l*_eval_num(p,L,den)-r*_eval_num(p,R,den)
    return dict(negativeIntegral=_rational(jump+boundary,D),jump=_rational(jump,D),boundary=_rational(boundary,D))
def _length(a):
    if not isinstance(a,(list,tuple)) or not 1<=len(a)<=1024 or len(a)&(len(a)-1):raise ValueError('Expected power-of-two length 1..1024')
    return len(a)
def _coefficients(a):
    n=_length(a);p=list(a);_integer(p[0],-n*1000000,n*1000000);k=1
    while k<n:
        limit=n//k*1000000
        for j in range(k,2*k):_integer(p[j],-limit,limit)
        k*=2
    return p
def finite_haar_analyze(values):
    _length(values);p=[_integer(v,-1000000,1000000) for v in values];levels=[]
    while len(p)>1:
        levels.append([p[i]-p[i+1] for i in range(0,len(p),2)])
        p=[p[i]+p[i+1] for i in range(0,len(p),2)]
    return p+[v for level in reversed(levels) for v in level]
def finite_haar_synthesize(a):
    c=_coefficients(a);n=len(c);p=[c[0]];k=1
    while k<n:
        p=[v for i in range(k) for v in (p[i]+k*c[k+i],p[i]-k*c[k+i])];k*=2
    return dict(scale=n,valuesScaled=p)
def finite_haar_energy(a):
    c=_coefficients(a);n=len(c);energy=c[0]**2;k=1
    while k<n:
        energy+=sum(k*c[j]**2 for j in range(k,2*k));k*=2
    return energy
def finite_haar_threshold(a,threshold):
    c=_coefficients(a);n=len(c);t=_integer(threshold,0,32000000);k=1;removed=removedEnergy=0
    while k<n:
        for j in range(k,2*k):
            square=c[j]**2
            if square<t*t*(n//k):
                if c[j]!=0:removed+=1;removedEnergy+=k*square
                c[j]=0
        k*=2
    return dict(coefficients=c,removed=removed,removedEnergy=removedEnergy)
