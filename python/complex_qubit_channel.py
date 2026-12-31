"""Bounded Gaussian-integer qubit channel, with exact real #121 parity."""
from fractions import Fraction
from math import sqrt
from .exact_tensors import exact_real_kraus_channel

def _integer(v, lo, hi):
    if type(v) is not int or not lo <= v <= hi: raise ValueError('bounded integer required')
    return v

def _matrix(a, lo, hi):
    if not isinstance(a,(list,tuple)) or len(a)!=2 or not isinstance(a[0],(list,tuple)) or not lo<=len(a[0])<=hi: raise ValueError('bounded 2-row matrix')
    n=len(a[0]); out=[]
    for row in a:
        if not isinstance(row,(list,tuple)) or len(row)!=n: raise ValueError('rectangular factor')
        rr=[]
        for z in row:
            if not isinstance(z,(list,tuple)) or len(z)!=2: raise ValueError('Gaussian integer pair')
            rr.append(tuple(_integer(v,-5,5) for v in z))
        out.append(rr)
    return out

def _add(a,b): return (a[0]+b[0],a[1]+b[1])
def _mul(a,b): return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def _conj(a): return (a[0],-a[1])
def _abs2(a): return a[0]**2+a[1]**2
def _sum(xs):
    r=(0,0)
    for v in xs:r=_add(r,v)
    return r
def _make(m,n,f): return [[f(i,j) for j in range(n)] for i in range(m)]
def _dag(a): return _make(len(a[0]),len(a),lambda i,j:_conj(a[j][i]))
def _product(a,b): return _make(len(a),len(b[0]),lambda i,j:_sum(_mul(v,b[k][j]) for k,v in enumerate(a[i])))
def _gram(a): return _product(a,_dag(a))
def _trace(a): return _sum(r[i] for i,r in enumerate(a))
def _real(a): return all(v[1]==0 for row in a for v in row)
def _reals(a): return [[v[0] for v in row] for row in a]
def _ck(x):
    if not x:raise RuntimeError('internal exact channel certificate failure')
def _det(a):
    x,y=a[0][0],a[1][1]
    _ck(x[1]==0 and y[1]==0 and a[0][1]==_conj(a[1][0]))
    return x[0]*y[0]-_abs2(a[0][1])
def _fidelity(a,t,b,u):
    den=t*u; overlap,im=_trace(_product(a,b)); da,db=_det(a),_det(b);rad=da*db
    _ck(im==0 and da>=0 and db>=0 and 0<=overlap<=den and (den-overlap)**2>=4*rad)
    one=(den-overlap)**2==4*rad;zero=overlap==0 and rad==0
    score=1.0 if one else 0.0 if zero else overlap/den+2*sqrt(rad)/den
    return dict(overlap=str(Fraction(overlap,den)),determinantProduct=str(Fraction(rad,den*den)),squaredFidelity=score,exactZero=zero,exactOne=one)

def qubit_channel_exact(factor,ks,scale,other=None):
    A=_matrix(factor,1,4);B=None if other is None else _matrix(other,1,4);scale=_integer(scale,1,400)
    if not isinstance(ks,(list,tuple)) or not 1<=len(ks)<=4:raise ValueError('1..4 Kraus matrices required')
    K=[_matrix(k,2,2) for k in ks]
    complete=[_product(_dag(k),k) for k in K];completeness=_make(2,2,lambda i,j:_sum(k[i][j] for k in complete))
    if completeness!=_make(2,2,lambda i,j:(scale if i==j else 0,0)):raise ValueError('Kraus completeness failed')
    columns=[[k[i%2][i//2] for i in range(4)] for k in K]
    choi=_make(4,4,lambda i,j:_sum(_mul(col[i],_conj(col[j])) for col in columns))
    ptr=_make(2,2,lambda i,j:_sum(choi[2*i+o][2*j+o] for o in range(2)))
    _ck(ptr==_make(2,2,lambda i,j:_conj(completeness[i][j])) and _trace(choi)==(2*scale,0))
    def state(a):
        g=_gram(a);t,im=_trace(g)
        if not t:raise ValueError('zero state cannot be normalized')
        _ck(im==0 and _det(g)>=0)
        factors=[_product(k,a) for k in K];grams=[_gram(f) for f in factors]
        h=_make(2,2,lambda i,j:_sum(v[i][j] for v in grams));u=scale*t
        action=_make(2,2,lambda o,p:_sum(_mul(g[i][j],choi[2*i+o][2*j+p]) for i in range(2) for j in range(2)))
        _ck(h==action and _trace(h)==(u,0) and _det(h)>=0)
        parity=None
        if all(_real(k) for k in K) and _real(a):
            p=exact_real_kraus_channel(_reals(a),[_reals(k) for k in K],scale)
            _ck(p['denominator']==u and p['out']==_reals(h) and p['completeness']==_reals(completeness) and p['factors']==[_reals(v) for v in factors]);parity=True
        return dict(inputNumerator=g,inputDenominator=t,krausFactors=factors,outputNumerator=h,outputDenominator=u,choiActionNumerator=action,realParentParity=parity)
    first=state(A);second=None if B is None else state(B)
    fid=None if second is None else {'input':_fidelity(first['inputNumerator'],first['inputDenominator'],second['inputNumerator'],second['inputDenominator']),'output':_fidelity(first['outputNumerator'],first['outputDenominator'],second['outputNumerator'],second['outputDenominator'])}
    return dict(completeness=completeness,choiColumns=columns,choiNumerator=choi,choiDenominator=scale,choiTraceOutNumerator=ptr,first=first,second=second,fidelity=fid)
