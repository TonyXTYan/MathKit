"""Exact bounded rational continued fractions and planar lattice basis certificates."""
def _int(x,cap): return type(x) is int and abs(x)<=cap

def continued_fraction(a,b):
    if not _int(a,10**6) or not _int(b,10**6) or b<=0: raise ValueError('bad rational')
    n,d=a,b;p0,p1,q0,q1=0,1,1,0;rows=[]
    while d:
        k,r=divmod(n,d);p,q=k*p1+p0,k*q1+q0
        rows.append([k,p,q,abs(a*q-b*p),b*q])
        n,d,p0,p1,q0,q1=d,r,p1,p,q1,q
    return rows

def _det(a,b): return a[0]*b[1]-a[1]*b[0]
def _dot(a,b): return a[0]*b[0]+a[1]*b[1]
def _norm(a): return _dot(a,a)
def _vec(a): return isinstance(a,(list,tuple)) and len(a)==2 and all(_int(x,10000) for x in a)

def reduce_lattice(a,b):
    if not _vec(a) or not _vec(b): raise ValueError('bad lattice coordinates')
    determinant=_det(a,b)
    if not determinant: raise ValueError('dependent basis')
    u,v=list(a),list(b)
    for steps in range(129):
        if _norm(v)<_norm(u): u,v=v,u
        s,d=_norm(u),_dot(u,v)
        if 2*abs(d)<=s:
            def coeff(w): return [_det(w,b)//determinant,_det(a,w)//determinant]
            D=_det(u,v);sign=1 if D>0 else -1
            return dict(basis=[u,v],transform=[coeff(u),coeff(v)],determinant=D,
                        reciprocalNumerators=[[sign*v[1],-sign*v[0]],[-sign*u[1],sign*u[0]]],
                        reciprocalDenominator=abs(D),steps=steps)
        if steps==128: break
        k=(2*d+s)//(2*s);w=[v[i]-k*u[i] for i in range(2)]
        if _norm(w)>=_norm(v): raise ValueError('non-decreasing Gauss step')
        v=w
    raise ValueError('Gauss step budget exhausted')
