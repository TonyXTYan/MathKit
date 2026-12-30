"""Bounded exact tolerance witnesses and shifted Legendre projection."""
QMAX=10**6
NMAX=10**12
D=2520
BASIS=((1,0,0,0,0),(-1,2,0,0,0),(1,-6,6,0,0),(-1,12,-30,20,0),(1,-20,90,-140,70))
def integer(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi:raise ValueError('integer outside supported bounds')
    return x
def tolerance(p,q):return integer(p,1,QMAX),integer(q,1,QMAX)
def kind_check(kind):
    if kind not in ('reciprocal','half-geometric'):raise ValueError('unknown sequence')
def _accepted(kind,p,q,n):return p*(n+1)>q if kind=='reciprocal' else n>=20 or p*2**n>q
def sequence_witness(kind,p,q):
    kind_check(kind);p,q=tolerance(p,q)
    if kind=='reciprocal':return q//p
    n=0
    while not _accepted(kind,p,q,n):n+=1
    return n
def check_sequence_witness(kind,p,q,n):
    kind_check(kind);p,q=tolerance(p,q)
    return _accepted(kind,p,q,integer(n,0,NMAX))
def quadratic_delta(a,b,c,p,q):
    a,b,c=(integer(x,-1000,1000) for x in (a,b,c));p,q=tolerance(p,q)
    L=abs(a)*(2*abs(c)+1)+abs(b);den=q*(L+1)
    return (1,1) if p>=den else (p,den)
def pointwise_power_witness(a,b,p,q):
    b=integer(b,1,QMAX);a=integer(a,0,b);p,q=tolerance(p,q)
    if a==b:return (1,0)
    num,den=b*q,(b-a)*p
    return (0,(num+den-1)//den)
def nonuniform_power_witness(n):
    n=integer(n,1,QMAX)
    return ((2*n-1,2*n),(1,2))
def _coefficients(v):
    if not isinstance(v,(list,tuple)) or not 1<=len(v)<=5:raise ValueError('one to five integer coefficients')
    return tuple(integer(x,-1000,1000) for x in v)+(0,)*(5-len(v))
def _dot(a,b):return sum(a[i]*b[j]*(D//(i+j+1)) for i in range(5) for j in range(5))
def polynomial_inner_product_scaled(a,b):return _dot(_coefficients(a),_coefficients(b))
def finite_legendre_projection(a,count):
    a=_coefficients(a);count=integer(count,0,5)
    c=[(2*k+1)*_dot(a,BASIS[k]) for k in range(count)]
    p=[sum(c[k]*BASIS[k][i] for k in range(count)) for i in range(5)]
    r=[D*x-y for x,y in zip(a,p)]
    return dict(scale=D,basisCoefficientsScaled=c,projectedScaled=p,residualScaled=r,
      normSquaredScaled=D*D*_dot(a,a),projectionNormSquaredScaled=_dot(p,p),
      residualNormSquaredScaled=_dot(r,r),residualInnerProductsScaled=[_dot(r,b) for b in BASIS[:count]])

def check_quadratic_delta(a,b,c,p,q,num,den):
    a,b,c=(integer(x,-1000,1000) for x in (a,b,c));p,q=tolerance(p,q)
    num,den=integer(num,1,10**13),integer(den,1,10**13)
    L=abs(a)*(2*abs(c)+1)+abs(b)
    return num<=den and q*L*num<=p*den

def check_pointwise_power_witness(a,b,p,q,n):
    b=integer(b,1,QMAX);a=integer(a,0,b);p,q=tolerance(p,q);n=integer(n,0,NMAX)
    return a==b or q*b<p*(b+n*(b-a))
