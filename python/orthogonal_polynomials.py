"""Physicists' Hermite and ordinary Laguerre (ascending integer n! L_n coefficients)."""
import math

def _validate(family, n):
    if family not in ('hermite', 'laguerre') or type(n) is not int or not 0 <= n <= 12:
        raise ValueError('Expected hermite or laguerre and integer order 0..12')

def _factors(family,k):
    return (0,2,2*k) if family=='hermite' else (2*k+1,-1,k*k)

def orthogonal_coefficients(family,n):
    _validate(family,n)
    prev,p=[],[1]
    for k in range(n):
        a,b,c=_factors(family,k)
        def get(q,j):
            return q[j] if 0<=j<len(q) else 0
        prev,p=p,[a*get(p,j)+b*get(p,j-1)-c*get(prev,j) for j in range(k+2)]
        if any(abs(v)>2**53-1 for v in p):
            raise ValueError('Coefficient not exactly representable')
    return p

def orthogonal_jet(family,n,x):
    _validate(family,n)
    if type(x) not in (int,float) or not (-8<=x<=8 if family=='hermite' else 0<=x<=32):
        raise ValueError('Expected finite x in allowed domain')
    x=float(x)
    prev,p=(0.,0.,0.),(1.,0.,0.)
    for k in range(n):
        a,b,c=_factors(family,k)
        z=a+b*x
        prev,p=p,(z*p[0]-c*prev[0],z*p[1]+b*p[0]-c*prev[1],z*p[2]+2*b*p[1]-c*prev[2])
    scale=1 if family=='hermite' else math.factorial(n)
    return [v/scale for v in p]

def orthogonal_norm_squared(family,n):
    _validate(family,n)
    return 2**n*math.factorial(n)*math.sqrt(math.pi) if family=='hermite' else 1.

def orthogonal_mode(family,n,x):
    return orthogonal_jet(family,n,x)[0]*math.exp(-x*x/2 if family=='hermite' else -x/2)/math.sqrt(orthogonal_norm_squared(family,n))
