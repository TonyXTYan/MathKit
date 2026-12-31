"""Exact finite Hodge star in oriented diagonal orthonormal coframes."""
from .grassmann_koszul import grassmann_algebra
def _integer(x,a,b):
    if type(x) is not int or not a<=x<=b:raise ValueError("bounded integer")
    return x
def _unit(x):
    x=_integer(x,-1,1)
    if x==0:raise ValueError("signature/orientation +/-1")
    return x
def _setup(signature,orientation,grade):
    if not isinstance(signature,(list,tuple)) or not 1<=len(signature)<=4:raise ValueError("dimension 1..4")
    sig=[_unit(x) for x in signature];d=len(sig);n=1<<d;o=_unit(orientation);k=_integer(grade,0,d);q=sum(v<0 for v in sig);basis=[]
    for m in range(n):
        if m.bit_count()!=k:continue
        complement=(n-1)^m;metric=1;inversions=0
        for i in range(d):
            if m&(1<<i):
                metric*=sig[i];inversions+=sum(bool(complement&(1<<j)) for j in range(i))
        basis.append(dict(mask=m,complement=complement,sign=o*metric*(-1 if inversions%2 else 1),metricSign=metric))
    return dict(sig=sig,d=d,n=n,o=o,k=k,q=q,basis=basis,sign=-1 if (k*(d-k)+q)%2 else 1)
def _coeff(a,g):
    if not isinstance(a,(list,tuple)) or len(a)!=g['n']:raise ValueError("full blade-mask coefficient vector")
    a=[_integer(x,-16,16) for x in a]
    if any(v and m.bit_count()!=g['k'] for m,v in enumerate(a)):raise ValueError("inhomogeneous grade")
    return a
def _apply(a,g):
    out=[0]*g['n']
    for b in g['basis']:out[b['complement']]=a[b['mask']]*b['sign']
    return out
def _inner(a,b,g):return sum(z['metricSign']*a[z['mask']]*b[z['mask']] for z in g['basis'])
def hodge_star(signature,orientation,grade,coeff):
    g=_setup(signature,orientation,grade);a=_coeff(coeff,g);dual=_setup(g['sig'],g['o'],g['d']-g['k']);star=_apply(a,g);square=_apply(star,dual)
    if square!=[g['sign']*x for x in a]:raise ArithmeticError("Hodge square invariant")
    return dict(star=star,starSquared=square,starSquaredSign=g['sign'],grade=g['k'],dualGrade=g['d']-g['k'],negativeDirections=g['q'],basis=g['basis'],certificateValid=True)
def hodge_metric_pairing(signature,orientation,grade,left,right):
    g=_setup(signature,orientation,grade);a,b=_coeff(left,g),_coeff(right,g);star_right=_apply(b,g);metric=_inner(a,b,g)
    wedge=grassmann_algebra([0]*g['d'],a,star_right)['product'];top=wedge[-1];expected=g['o']*metric
    if top!=expected or any(wedge[:-1]):raise ArithmeticError("metric wedge-star invariant")
    return dict(metricInner=metric,wedgeTop=top,expectedTop=expected,wedgeProduct=wedge,starRight=star_right,certificateValid=True)
def hodge_four_decompose(orientation,coeff):
    g=_setup([1]*4,orientation,2);a=_coeff(coeff,g);star=_apply(a,g);p=[x+y for x,y in zip(a,star)];m=[x-y for x,y in zip(a,star)]
    ps,ms=_apply(p,g),_apply(m,g);dot=_inner(p,m,g);norm=_inner(a,a,g);pn=_inner(p,p,g);mn=_inner(m,m,g)
    if ps!=p or ms!=[-x for x in m] or [x+y for x,y in zip(p,m)]!=[2*x for x in a] or dot!=0 or pn+mn!=4*norm:raise ArithmeticError("duality invariant")
    return dict(star=star,selfDualNumerator=p,antiSelfDualNumerator=m,denominator=2,selfStar=ps,antiStar=ms,dotNumerators=dot,normSquared=norm,selfNormNumerator=pn,antiNormNumerator=mn,normDenominator=4,certificateValid=True)
