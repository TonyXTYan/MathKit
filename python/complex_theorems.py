"""Exact bounded Cauchy/argument references, closed polygon continuation."""
from math import atan2,hypot,sqrt,cos,sin,log,pi,factorial
from .complex_maps import winding_number,complex_sqrt
def count(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi:raise ValueError("bounded integer")
    return x
def array(a,lo,hi):
    if not isinstance(a,(list,tuple)) or not lo<=len(a)<=hi:raise ValueError("array shape")
    return list(a)
def point(p,limit=10**6):return tuple(count(x,-limit,limit) for x in array(p,2,2))
def polygon(v):return [point(p) for p in array(v,2,256)]
def clean(x):return 0. if x==0 else x
def factored_argument_principle(vertices,zeros,poles):
    v=polygon(vertices);z=array(zeros,0,32);p=array(poles,0,32)
    if len(z)+len(p)>32:raise ValueError("factor count")
    groups={}
    for inputs,field in [(z,0),(p,1)]:
        for raw in inputs:
            q,m=array(raw,2,2);q=point(q);m=count(m,1,16)
            groups.setdefault(q,[0,0])[field]+=m
    zw=pw=0;factors=[]
    for q,(zm,pm) in sorted(groups.items()):
        net=zm-pm;w=None;rem=False
        if net:
            w=winding_number(v,q)
            if net>0:zw+=net*w
            else:pw-=net*w
        else:
            try:winding_number(v,q)
            except ValueError as e:
                if str(e)!="Pole lies on contour":raise
                rem=True
        factors.append(dict(point=q,zeroMultiplicity=zm,poleMultiplicity=pm,canceledMultiplicity=min(zm,pm),netMultiplicity=net,winding=w,removableOnContour=rem))
    return dict(factors=factors,zerosWindingTotal=zw,polesWindingTotal=pw,argumentWinding=zw-pw)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def scale(a,s):return a[0]*s,a[1]*s
def show(a):return tuple(map(str,a))
def polynomial_cauchy(vertices,coefficients,center,order):
    v=polygon(vertices);a=point(center,32);coeff=[point(p) for p in array(coefficients,1,9)];k=count(order,0,8);w=winding_number(v,a)
    shifted=[coeff[-1]]
    for c in reversed(coeff[:-1]):
        old=shifted;shifted=[add(mul(a,old[0]),c)]+[add(mul(a,old[j]),old[j-1]) for j in range(1,len(old))]+[old[-1]]
    coefficient=shifted[k] if k<len(shifted) else (0,0);derivative=scale(coefficient,factorial(k));norm=scale(coefficient,w)
    return dict(winding=w,order=k,taylorCoefficients=[show(c) for c in shifted],coefficient=show(coefficient),derivative=show(derivative),integralOverTwoPiI=show(norm),integral=(clean(-2*pi*norm[1]),clean(2*pi*norm[0])))
def angle(a,b):return atan2(a[0]*b[1]-a[1]*b[0],a[0]*b[0]+a[1]*b[1])
def sum2(a,b):
    s=a+b;z=s-a
    return s,(a-(s-z))+(b-z)
def value_at(p,phase):
    r=hypot(*p);root=sqrt(r)
    return dict(log=(log(r),phase),sqrt=(clean(root*cos(phase/2)),clean(root*sin(phase/2))))
def polygon_monodromy(vertices,start_sheet=0):
    v=polygon(vertices);sheet=count(start_sheet,-32,32);w=winding_number(v,(0,0))
    a=v[0];initial=atan2(a[1],a[0])+2*pi*sheet;sg=1 if sheet%2==0 else -1;principal=complex_sqrt(a)
    phase=initial;correction=0.;deltas=[];phases=[phase];values=[dict(log=(log(hypot(*a)),phase),sqrt=tuple(clean(sg*x) for x in principal))]
    for i,p in enumerate(v):
        b=v[(i+1)%len(v)];delta=angle(p,b);phase,e=sum2(phase,delta);correction+=e;deltas.append(delta);phases.append(phase+correction);values.append(value_at(b,phase+correction))
    terminal=initial+2*pi*w;res=phase+correction-terminal
    if abs(res)>1e-9:raise ArithmeticError("numeric angle trace inconsistent with exact winding")
    sign=1 if w%2==0 else -1;end_sign=sg*sign;phases[-1]=terminal;values[-1]=dict(log=(values[0]["log"][0],terminal),sqrt=tuple(clean(end_sign*x) for x in principal))
    return dict(winding=w,startSheet=sheet,endSheet=sheet+w,sqrtSignChange=sign,logImaginaryChange=clean(2*pi*w),deltas=deltas,phases=phases,values=values,closureResidual=clean(res))
