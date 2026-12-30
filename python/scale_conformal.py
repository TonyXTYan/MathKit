"""Bounded exact real projective and transfer-matrix certificates."""
def integer(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi:raise ValueError("bounded integer")
    return x
def listing(x,n):
    if not isinstance(x,(list,tuple)) or len(x)!=n:raise ValueError("shape")
    return list(x)
def ising_decimation_certificate(n,d,steps):
    d=integer(d,1,8);n=integer(n,-d,d);steps=integer(steps,0,3)
    u,v,b=n,d,1;rows=[]
    for i in range(steps+1):
        rows.append([b,u,v,v+u,v-u,2*v,2*u,v,b*n**(b-1),d**(b-1)])
        if i==steps:break
        diag,off=v+u,v-u;nu,nv=u*u,v*v
        if diag*diag+off*off!=2*(nv+nu) or 2*diag*off!=2*(nv-nu):raise ArithmeticError("transfer square certificate")
        u,v,b=nu,nv,2*b
    return dict(rows=rows,fixedPoints=[[0,1,0,1],[1,1,2,1]])
def matrix(m):
    a=[integer(x,-4,4) for x in listing(m,4)];det=a[0]*a[3]-a[1]*a[2]
    if not det:raise ValueError("singular projective matrix")
    return a,det
def point(p):
    a=[integer(x,-4,4) for x in listing(p,2)]
    if a==[0,0]:raise ValueError("zero homogeneous point")
    return a
def wedge(p,q):return p[0]*q[1]-p[1]*q[0]
def image(a,p):return [a[0]*p[0]+a[1]*p[1],a[2]*p[0]+a[3]*p[1]]
def wedges(p):return [wedge(p[i],p[j]) for i in range(len(p)) for j in range(i+1,len(p))]
def equal_ratio(a,b):return a[0]*b[1]==b[0]*a[1]
def projective_cross_ratio_certificate(m,points):
    a,det=matrix(m);p=[point(q) for q in listing(points,4)];w=wedges(p)
    if any(x==0 for x in w):raise ValueError("distinct projective points required")
    transformed=[image(a,q) for q in p];z=wedges(transformed)
    if any(x!=det*y for x,y in zip(z,w)):raise ArithmeticError("wedge certificate")
    ratio=[w[1]*w[4],w[2]*w[3]];tr=[z[1]*z[4],z[2]*z[3]]
    if not equal_ratio(ratio,tr):raise ArithmeticError("cross ratio certificate")
    return dict(determinant=det,transformed=transformed,wedgeProducts=w,transformedWedges=z,ratio=ratio,transformedRatio=tr)
def two_point_weight_certificate(m,p,q):
    a,det=matrix(m);x,y=point(p),point(q);w=wedge(x,y);u,v=image(a,x),image(a,y);z=wedge(u,v)
    if not all([w,x[1],y[1],u[1],v[1]]):raise ValueError("distinct finite input and output chart points required")
    if z!=det*w:raise ArithmeticError("wedge certificate")
    corr=[(x[1]*y[1])**2,w*w];tc=[(u[1]*v[1])**2,z*z];dx=[det*x[1]**2,u[1]**2];dy=[det*y[1]**2,v[1]**2]
    weighted=[tc[0]*dx[0]*dy[0],tc[1]*dx[1]*dy[1]]
    if not equal_ratio(corr,weighted):raise ArithmeticError("weight covariance certificate")
    return dict(determinant=det,transformed=[u,v],correlator=corr,transformedCorrelator=tc,derivatives=[dx,dy],weighted=weighted)
