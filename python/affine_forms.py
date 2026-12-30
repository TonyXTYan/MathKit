"""Exact bounded affine geometry and affine polynomial forms."""
from fractions import Fraction

def checked(a, n):
    if not isinstance(a, (tuple, list)) or len(a) != n or any(type(x) is not int or abs(x) > 16 for x in a):
        raise ValueError("bounded integer vector")
    return list(a)

def det(j): return j[0]*j[3]-j[1]*j[2]
def adj(j): return [j[3],-j[1],-j[2],j[0]]
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def mv(j,v): return [dot(j[:2],v),dot(j[2:],v)]
def tr(j): return [j[0],j[2],j[1],j[3]]
def mm(j,k): return [dot(r,c) for r in (j[:2],j[2:]) for c in (k[::2],k[1::2])]
def add(a,b): return [x+y for x,y in zip(a,b)]
def sub(a,b): return [x-y for x,y in zip(a,b)]
def mul(a,k): return [x*k for x in a]
def chart(x):
    j=checked(x,4)
    if not det(j): raise ValueError("singular chart")
    return j

def rat(n,d=1): return str(Fraction(n,d))

def affine_chart_geometry(matrix,offset,point,vector,covector):
    j=chart(matrix); b,t,v,c=(checked(a,2) for a in (offset,point,vector,covector)); d=det(j)
    x=add(mv(j,t),b); V=mv(j,v); C=mv(tr(j),c); G=mm(tr(j),j)
    return dict(determinant=d,orientation=1 if d>0 else -1,image=x,inverse=[rat(x,d) for x in adj(j)],inverseOffset=[rat(x,d) for x in mul(mv(adj(j),b),-1)],pushforward=V,pullback=C,metric=G,ambientPairing=dot(c,V),chartPairing=dot(C,v),ambientNormSquared=dot(V,V),chartNormSquared=dot(v,mv(G,v)),metricDeterminant=det(G))

def affine_chart_transition(matrixA,offsetA,matrixB,offsetB):
    A=chart(matrixA); a=checked(offsetA,2); B=chart(matrixB); b=checked(offsetB,2); d=det(B); L=adj(B)
    return dict(linear=[rat(x,d) for x in mm(L,A)],offset=[rat(x,d) for x in mv(L,sub(a,b))],determinant=rat(det(A),d))

def polynomial(a,b): return [a[0]*b[0],a[0]*b[1]+a[1]*b[0],a[0]*b[2]+a[2]*b[0],a[1]*b[1],a[1]*b[2]+a[2]*b[1],a[2]*b[2]]
def wedge(a,b): return sub(polynomial(a[:3],b[3:]),polynomial(a[3:],b[:3]))
def derivative(a): return a[4]-a[2]
def pull(j,b,a):
    U=[a[0]+a[1]*b[0]+a[2]*b[1],a[1]*j[0]+a[2]*j[2],a[1]*j[1]+a[2]*j[3]]
    V=[a[3]+a[4]*b[0]+a[5]*b[1],a[4]*j[0]+a[5]*j[2],a[4]*j[1]+a[5]*j[3]]
    return add(mul(U,j[0]),mul(V,j[2]))+add(mul(U,j[1]),mul(V,j[3]))
def substitute(j,b,w):
    X=[b[0],j[0],j[1]];Y=[b[1],j[2],j[3]]
    terms=[[1,0,0,0,0,0],X+[0,0,0],Y+[0,0,0],polynomial(X,X),polynomial(X,Y),polynomial(Y,Y)]
    return [sum(t[i]*k for t,k in zip(terms,w)) for i in range(6)]
def boundary(j,b,a):
    vs=[add(mv(j,v),b) for v in ([0,0],[1,0],[1,1],[0,1])]
    result=0
    for i,x in enumerate(vs):
        y=vs[(i+1)%4];delta=sub(y,x);X=add(x,y)
        result+=delta[0]*(2*a[0]+a[1]*X[0]+a[2]*X[1])+delta[1]*(2*a[3]+a[4]*X[0]+a[5]*X[1])
    return result

def affine_exterior_forms(matrix,offset,first,second):
    j=chart(matrix); b=checked(offset,2); a=checked(first,6); c=checked(second,6); d=det(j)
    A=pull(j,b,a);C=pull(j,b,c);w=wedge(a,c)
    return dict(wedge=w,firstPullback=A,secondPullback=C,pullbackWedge=mul(substitute(j,b,w),d),wedgeAfter=wedge(A,C),derivative=derivative(a),derivativeAfter=derivative(A),pullbackDerivative=d*derivative(a),boundaryIntegral=rat(boundary(j,b,a),2),areaIntegral=rat(d*derivative(a)))
