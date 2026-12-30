"""Bounded exact real tensor and operator reference; see docs/exact-tensor-operators.md."""
def _matrix(a):
    if not isinstance(a, (list, tuple)) or not 1 <= len(a) <= 8: raise ValueError("Matrix size")
    if not isinstance(a[0], (list, tuple)) or not 1 <= len(a[0]) <= 8: raise ValueError("Matrix size")
    if any(not isinstance(r,(list,tuple)) or len(r)!=len(a[0]) or any(type(x) is not int or abs(x)>16 for x in r) for r in a): raise ValueError("Matrix entries")
    return a

def _build(m,n,f): return [[f(i,j) for j in range(n)] for i in range(m)]
def _tr(a): return list(map(list,zip(*a)))
def _mul(a,b): return _build(len(a),len(b[0]),lambda i,j:sum(a[i][k]*b[k][j] for k in range(len(b))))
def _trace(a): return sum(a[i][i] for i in range(len(a)))

def exact_tensor_contract(a,b):
    _matrix(a); _matrix(b)
    if len(a[0])!=len(b): raise ValueError("Contracted dimensions differ")
    return _mul(a,b)

def exact_tensor_kronecker(a,b):
    _matrix(a); _matrix(b)
    m,n=len(b),len(b[0])
    return _build(len(a)*m,len(a[0])*n,lambda i,j:a[i//m][j//n]*b[i%m][j%n])

def exact_operator_commutator(a,b):
    _matrix(a); _matrix(b)
    n=len(a)
    if len(a[0])!=n or len(b)!=n or len(b[0])!=n: raise ValueError("Square operators")
    ab,ba=_mul(a,b),_mul(b,a)
    return dict(matrix=_build(n,n,lambda i,j:ab[i][j]-ba[i][j]),traceA=_trace(a),traceB=_trace(b))

def exact_bipartite_reduction(a):
    _matrix(a)
    left,right=_mul(a,_tr(a)),_mul(_tr(a),a)
    denominator=_trace(left)
    if not denominator: raise ValueError("Zero state")
    return dict(left=left,right=right,denominator=denominator,purityNumerator=sum(v*v for r in left for v in r),purityDenominator=denominator**2)

def exact_real_kraus_channel(a,ks,scale):
    _matrix(a)
    if not isinstance(ks,(list,tuple)) or not 1<=len(ks)<=8 or type(scale) is not int or not 1<=scale<=16384: raise ValueError("Kraus count/scale")
    n=len(a)
    for k in ks:
        _matrix(k)
        if len(k)!=len(ks[0]) or len(k[0])!=n: raise ValueError("Kraus shapes")
    products=[_mul(_tr(k),k) for k in ks]
    completeness=_build(n,n,lambda i,j:sum(p[i][j] for p in products))
    if any(v!=(scale if i==j else 0) for i,r in enumerate(completeness) for j,v in enumerate(r)): raise ValueError("Kraus completeness")
    original=exact_bipartite_reduction(a)
    factors=[_mul(k,a) for k in ks]
    gram=[_mul(f,_tr(f)) for f in factors]
    out=_build(len(ks[0]),len(ks[0]),lambda i,j:sum(g[i][j] for g in gram))
    return dict(completeness=completeness,factors=factors,out=out,denominator=scale*original["denominator"])
