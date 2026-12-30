"""Exact bounded sparse polynomial jets and oriented field integrals."""
from math import gcd
DEN=216000
MOMENT_DEN=60

def _integer(x,limit):
    if type(x) is not int or abs(x)>limit:raise ValueError("Expected bounded integer")
    return x
def _vector(x,n=None):
    if not isinstance(x,(tuple,list)):raise ValueError("Expected vector")
    n=len(x) if n is None else n
    if n not in (2,3) or len(x)!=n:raise ValueError("Expected 2D or 3D vector")
    return [_integer(v,100) for v in x]
def _poly(terms,n):
    if not isinstance(terms,(tuple,list)) or len(terms)>64:raise ValueError("Expected at most 64 terms")
    out=[]
    for t in terms:
        if not isinstance(t,(tuple,list)) or len(t)!=n+1:raise ValueError("Expected coefficient and powers")
        c=_integer(t[0],1000);e=t[1:]
        if any(type(v) is not int or not 0<=v<=4 for v in e) or sum(e)>4:raise ValueError("Expected total degree <=4")
        out.append((c,list(e)))
    return out
def _field(f,n):
    if not isinstance(f,(list,tuple)) or len(f)!=n:raise ValueError("Expected square vector field")
    return [_poly(p,n) for p in f]
def _sign(o):
    if type(o) is not int or o not in (-1,1):raise ValueError("Orientation must be ±1")
    return o
def _eval(p,x):
    total=0
    for c,e in p:
        for v,k in zip(x,e):c*=v**k
        total+=c
    return total
def _partial(p,j):
    result=[]
    for c,e in p:
        if e[j]>0:
            d=e.copy();d[j]-=1;result.append((c*e[j],d))
    return result
def _gradient(p,x):return [_eval(_partial(p,j),x) for j in range(len(x))]
def multivariable_polynomial_jet(terms,point):
    x=_vector(point);p=_poly(terms,len(x));g=_gradient(p,x)
    return dict(value=str(_eval(p,x)),gradient=list(map(str,g)),hessian=[list(map(str,_gradient(_partial(p,i),x))) for i in range(len(x))])
def polynomial_directional(terms,point,direction):
    x=_vector(point);d=_vector(direction,len(x));p=_poly(terms,len(x))
    derivative=sum(a*b for a,b in zip(_gradient(p,x),d))
    return dict(derivative=str(derivative),tangent=str(_eval(p,x)+derivative))
def _det(j):
    if len(j)==2:return j[0][0]*j[1][1]-j[0][1]*j[1][0]
    return j[0][0]*(j[1][1]*j[2][2]-j[1][2]*j[2][1])-j[0][1]*(j[1][0]*j[2][2]-j[1][2]*j[2][0])+j[0][2]*(j[1][0]*j[2][1]-j[1][1]*j[2][0])
def field_jet(components,point):
    x=_vector(point);n=len(x);f=_field(components,n);j=[_gradient(p,x) for p in f]
    curl=[j[1][0]-j[0][1]] if n==2 else [j[2][1]-j[1][2],j[0][2]-j[2][0],j[1][0]-j[0][1]]
    return dict(value=[str(_eval(p,x)) for p in f],jacobian=[list(map(str,r)) for r in j],
                divergence=str(sum(j[i][i] for i in range(n))),curl=list(map(str,curl)),determinant=str(_det(j)))
def _rational(n):
    g=gcd(n,DEN);d=DEN//g
    return str(n//g) if d==1 else f"{n//g}/{d}"
def _bounds(lower,upper,n=None):
    lo=_vector(lower,n);hi=_vector(upper,len(lo))
    if any(a>=b for a,b in zip(lo,hi)):raise ValueError("Expected strictly increasing bounds")
    return lo,hi
def _integral(p,lo,hi,axes):
    total=0
    for c,e in p:
        c*=MOMENT_DEN**(3-len(axes))
        for i,k in enumerate(e):
            c*=((hi[i]**(k+1)-lo[i]**(k+1))*(MOMENT_DEN//(k+1))) if i in axes else lo[i]**k
        total+=c
    return total
def polynomial_box_integral(terms,lower,upper):
    lo,hi=_bounds(lower,upper);return _rational(_integral(_poly(terms,len(lo)),lo,hi,range(len(lo))))
def _face(p,lo,hi,axis,at,axes):
    x=lo.copy();x[axis]=at
    return _integral(p,x,hi,axes)
def _rectangle(f,lo,hi,i,j,o,with_flux):
    edge=[_face(f[i],lo,hi,j,lo[j],[i]),_face(f[j],lo,hi,i,hi[i],[j]),-_face(f[i],lo,hi,j,hi[j],[i]),-_face(f[j],lo,hi,i,lo[i],[j])]
    edge=[v*o for v in edge];curl=(_integral(_partial(f[j],i),lo,hi,[i,j])-_integral(_partial(f[i],j),lo,hi,[i,j]))*o
    r=dict(circulation=_rational(sum(edge)),curlIntegral=_rational(curl),circulationEdges=list(map(_rational,edge)))
    if with_flux:
        flux=[-_face(f[j],lo,hi,j,lo[j],[i]),_face(f[i],lo,hi,i,hi[i],[j]),_face(f[j],lo,hi,j,hi[j],[i]),-_face(f[i],lo,hi,i,lo[i],[j])]
        flux=[v*o for v in flux];div=(_integral(_partial(f[i],i),lo,hi,[i,j])+_integral(_partial(f[j],j),lo,hi,[i,j]))*o
        r.update(flux=_rational(sum(flux)),divergenceIntegral=_rational(div),fluxEdges=list(map(_rational,flux)))
    return r
def rectangle_theorems(components,lower,upper,orientation=1):
    lo,hi=_bounds(lower,upper,2);return _rectangle(_field(components,2),lo,hi,0,1,_sign(orientation),True)
def box_theorem(components,lower,upper,orientation=1):
    lo,hi=_bounds(lower,upper,3);f=_field(components,3);o=_sign(orientation);flux=[]
    for i in range(3):
        axes=[j for j in range(3) if i!=j]
        flux.extend([-o*_face(f[i],lo,hi,i,lo[i],axes),o*_face(f[i],lo,hi,i,hi[i],axes)])
    div=o*sum(_integral(_partial(f[i],i),lo,hi,range(3)) for i in range(3))
    return dict(flux=_rational(sum(flux)),divergenceIntegral=_rational(div),faceFlux=list(map(_rational,flux)))
def stokes_rectangle(components,axis,fixed,lower,upper,orientation=1):
    if type(axis) is not int or not 0<=axis<=2:raise ValueError("Expected normal axis 0–2")
    a,b=_bounds(lower,upper,2);z=_integer(fixed,100);lo=[z]*3;hi=[z]*3;i=(axis+1)%3;j=(axis+2)%3
    lo[i],lo[j]=a;hi[i],hi[j]=b
    return _rectangle(_field(components,3),lo,hi,i,j,_sign(orientation),False)
