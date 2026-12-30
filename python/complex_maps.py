"""Checked complex maps and exact bounded polygon geometry."""
from math import isfinite,hypot,sqrt,log,atan2,pi,exp,cos,sin
LIMIT=1e100
GEO=10**6

def _point(z):
    if not isinstance(z,(list,tuple)) or len(z)!=2 or any(type(x) not in (int,float) or not -LIMIT<=x<=LIMIT or not isfinite(x) for x in z):
        raise ValueError("Expected bounded finite complex coordinates")
    return tuple(map(float,z))
def _c(x,y):
    if not isfinite(x) or not isfinite(y):raise ValueError("Non-finite complex arithmetic")
    return x,y
def _add(a,b):return _c(a[0]+b[0],a[1]+b[1])
def _sub(a,b):return _c(a[0]-b[0],a[1]-b[1])
def _mul(a,b):return _c(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def _scale(a,s):return _c(a[0]*s,a[1]*s)
MIN_NORMAL=2.**-1022
def _resolved(x,r):
    if x!=0 and abs(r)<MIN_NORMAL:raise ValueError("Unresolved subnormal complex division")
    return r
def _div_product(x,y):
    r=x*y
    return _resolved(x,r) if x!=0 and y!=0 else r
def _div(a,b):
    s=max(map(abs,b))
    if s==0:raise ValueError("Complex division by zero")
    if b[1]==0:return _c(a[0]/b[0],a[1]/b[0])
    if b[0]==0:return _c(a[1]/b[1],-a[0]/b[1])
    u,v=_resolved(b[0],b[0]/s),_resolved(b[1],b[1]/s);n=u*u+v*v;ar,ai=a[0]/s,a[1]/s
    if isfinite(ar) and isfinite(ai):
        _resolved(a[0],ar);_resolved(a[1],ai)
        return _c(_div_product(ar,u/n)+_div_product(ai,v/n),_div_product(ai,u/n)-_div_product(ar,v/n))
    t=max(map(abs,a))
    if t==0:return 0.,0.
    x,y=_resolved(a[0],a[0]/t),_resolved(a[1],a[1]/t);ratio=t/s
    re,im=(_div_product(x,u)+_div_product(y,v))/n,(_div_product(y,u)-_div_product(x,v))/n
    return _c(re*ratio if isfinite(ratio) else _div_product(re,t)/s,im*ratio if isfinite(ratio) else _div_product(im,t)/s)

def complex_add(a,b):return _add(_point(a),_point(b))
def complex_multiply(a,b):return _mul(_point(a),_point(b))
def complex_divide(a,b):return _div(_point(a),_point(b))
def complex_branch(z):
    x,y=_point(z)
    return "zero" if x==y==0 else "cut" if x<0 and y==0 else "regular"
def complex_log(z):
    x,y=_point(z);m=max(abs(x),abs(y))
    if m==0:raise ValueError("Logarithm undefined at zero")
    return log(m)+log(hypot(x/m,y/m)),pi if x<0 and y==0 else atan2(y,x)
def complex_sqrt(z):
    x,y=_point(z);m=max(abs(x),abs(y))
    if m==0:return 0.,0.
    r=hypot(x/m,y/m)
    if x>=0:
        t=sqrt(m)*sqrt((r+x/m)/2);return _c(t,y/(2*t))
    t=sqrt(m)*sqrt((r-x/m)/2)
    return _c(abs(y)/(2*t),-t if y<0 else t)
def complex_exp(z):
    x,y=_point(z)
    if abs(x)>700 or abs(y)>1e6:raise ValueError("Expected |Re z| <= 700 and |Im z| <= 1e6")
    r=exp(x);return _c(r*cos(y),r*sin(y))
def _poly(coefficients,z):
    if not isinstance(coefficients,(list,tuple)) or not 1<=len(coefficients)<=33:raise ValueError("Expected 1–33 coefficients")
    a=list(map(_point,coefficients));v=a[-1];d=(0.,0.)
    for q in reversed(a[:-1]):d=_add(_mul(d,z),v);v=_add(_mul(v,z),q)
    return dict(value=v,derivative=d)
def complex_polynomial(coefficients,z):return _poly(coefficients,_point(z))
def complex_rational(numerator,denominator,z):
    z=_point(z);p=_poly(numerator,z);q=_poly(denominator,z)
    v=_div(p["value"],q["value"])
    return dict(value=v,derivative=_div(_sub(p["derivative"],_mul(v,q["derivative"])),q["value"]))
def mobius_map(a,b,c,d,z):
    a,b,c,d,z=map(_point,(a,b,c,d,z));det=_sub(_mul(a,d),_mul(b,c))
    if det==(0,0):raise ValueError("Degenerate Möbius map")
    den=_add(_mul(c,z),d)
    return dict(value=_div(_add(_mul(a,z),b),den),derivative=_div(_div(det,den),den))

def _integer_point(p):
    if not isinstance(p,(list,tuple)) or len(p)!=2 or any(type(x) is not int or abs(x)>GEO for x in p):
        raise ValueError("Expected integer geometry coordinates in [-1e6,1e6]")
    return tuple(p)
def _polygon(v):
    if not isinstance(v,(list,tuple)) or not 2<=len(v)<=256:raise ValueError("Expected 2–256 vertices")
    return list(map(_integer_point,v))
def _edges(v):return zip(v,v[1:]+v[:1])
def _cross(a,b,p):return (b[0]-a[0])*(p[1]-a[1])-(b[1]-a[1])*(p[0]-a[0])
def _on(a,b,p):return _cross(a,b,p)==0 and all(min(a[j],b[j])<=p[j]<=max(a[j],b[j]) for j in (0,1))
def _distance(a,b,p):
    dx,dy=b[0]-a[0],b[1]-a[1];px,py=p[0]-a[0],p[1]-a[1]
    l=dx*dx+dy*dy;q=px*dx+py*dy
    if l==0 or q<=0:return hypot(px,py)
    if q>=l:return hypot(p[0]-b[0],p[1]-b[1])
    return abs(_cross(a,b,p))/sqrt(l)
def _winding(v,p):
    n=0;distance=float("inf")
    for a,b in _edges(v):
        s=_cross(a,b,p)
        if _on(a,b,p):raise ValueError("Pole lies on contour")
        if a[1]<=p[1]<b[1] and s>0:n+=1
        elif b[1]<=p[1]<a[1] and s<0:n-=1
        distance=min(distance,_distance(a,b,p))
    return n,distance
def winding_number(vertices,pole):return _winding(_polygon(vertices),_integer_point(pole))[0]
def contour_hits_cut(vertices):
    for a,b in _edges(_polygon(vertices)):
        if (a[1]==0 and a[0]<=0) or (b[1]==0 and b[0]<=0):return True
        if (a[1]<0<b[1]) or (b[1]<0<a[1]):
            n=a[0]*b[1]-b[0]*a[1];d=b[1]-a[1]
            if n==0 or (n<0)!=(d<0):return True
    return False
# Error-free FastTwoSum expansion of finite binary64 values.
def _insert_partial(parts,x):
    out=[]
    for y in parts:
        if abs(x)<abs(y):x,y=y,x
        hi=x+y;lo=y-(hi-x)
        if lo!=0:out.append(lo)
        x=hi
    if x!=0:out.append(x)
    return out
class _Sum:
    def __init__(self):self.s=[[],[]]
    def add(self,z):
        for j in (0,1):self.s[j]=_insert_partial(self.s[j],z[j])
    def parts(self):
        from itertools import zip_longest
        return list(zip_longest(*self.s,fillvalue=0.))
    def value(self):return _c(*(sum(p) for p in self.s))
def _coalesce(ts,info):
    groups={}
    for (p,r,m),(w,d) in zip(ts,info):
        key=(p,m)
        if key not in groups:groups[key]=(_Sum(),w,d)
        groups[key][0].add(r)
    return [(p,r,m,w,d) for (p,m),(acc,w,d) in groups.items() for r in acc.parts()]
def _laurent(z,terms):
    acc=_Sum()
    for pole,residue,order in terms:
        u=_sub(z,pole);d=u
        for _ in range(1,order):d=_mul(d,u)
        acc.add(_div(residue,d))
    return acc.value()
def _integrate(v,terms,n):
    acc=_Sum()
    for a,b in _edges(v):
        d=_sub(b,a);step=_scale(d,1/n)
        for j in range(n):acc.add(_mul(_laurent(_add(a,_scale(d,(j+.5)/n)),terms),step))
    return acc.value()
def laurent_contour_integral(vertices,terms,subdivisions=64):
    v=_polygon(vertices)
    if not isinstance(terms,(list,tuple)) or not 1<=len(terms)<=16:raise ValueError("Expected 1–16 Laurent terms")
    if type(subdivisions) is not int or not 1<=subdivisions<=2048 or len(v)*3*subdivisions>32768:raise ValueError("Subdivision budget exceeded")
    ts=[]
    for t in terms:
        if not isinstance(t,(tuple,list)) or len(t)!=3:raise ValueError("Expected (pole,residue,order)")
        p,r,m=t
        if type(m) is not int or not 1<=m<=4:raise ValueError("Expected pole order 1–4")
        ts.append((_integer_point(p),_point(r),m))
    info=[_winding(v,p) for p,_,_ in ts]
    grouped=_coalesce(ts,info);acc=_Sum()
    for _,r,m,w,_ in grouped:
        if m==1:
            for j in range(abs(w)):acc.add(_scale(r,1 if w>0 else -1))
    r=acc.value();prediction=_c(-2*pi*r[1],2*pi*r[0])
    equivalent=[(p,r,m) for p,r,m,_,_ in grouped]
    coarse=_integrate(v,equivalent,subdivisions);fine=_integrate(v,equivalent,subdivisions*2)
    derivative_bound=sum(hypot(*r)*m*(m+1)/d**(m+2) for _,r,m,_,d in grouped)
    length_cube=sum(hypot(b[0]-a[0],b[1]-a[1])**3 for a,b in _edges(v))
    truncation_bound=length_cube*derivative_bound/(24*(2*subdivisions)**2)
    return dict(integral=fine,prediction=prediction,windings=[n for n,_ in info],
                minDistance=min(d for _,d in info),truncationBound=truncation_bound,errorEstimate=hypot(*_sub(fine,coarse))/3,evaluations=len(v)*3*subdivisions)
