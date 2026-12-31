"""Bounded native numerical methods. See docs/safeguarded-numerical-methods.md."""
from math import isfinite,log2,floor
MAX=1e100;NORMAL=2.**-1022
def real(x,l=-MAX,h=MAX):
    if type(x) not in (int,float) or not l<=x<=h or not isfinite(x):raise ValueError('Bounded finite real required')
    return float(x) if x else 0.
def integer(x,l,h):
    if type(x) is not int or not l<=x<=h:raise ValueError('Bounded integer required')
    return x
def total(xs):
    s=c=0.
    for x in xs:
        t=s+x;c+=(s-t)+x if abs(s)>=abs(x) else (x-t)+s;s=t
    return s+c
def midpoint(a,b):return a+(b-a)/2
def opposite(a,b):return a<0<b or b<0<a
def valid(x):return type(x) in (int,float) and -MAX<=x<=MAX and isfinite(x)
def root_bracket(f,lo,hi,method='bisection',derivative=None,x_tolerance=1e-10,relative_tolerance=0,max_iterations=128):
    if not callable(f) or method not in ('bisection','newton','secant') or (method=='newton' and not callable(derivative)):raise ValueError('Invalid root callback/method')
    a,b=real(lo),real(hi)
    if not a<b:raise ValueError('Expected ordered distinct endpoints')
    at,rt=real(x_tolerance,0,MAX),real(relative_tolerance,0,1);integer(max_iterations,1,256)
    evaluations=de=0;fa=fb=None;trace=[]
    def evaluate(x):
        nonlocal evaluations
        evaluations+=1;y=f(x);return float(y) if valid(y) else None
    def finish(status):
        i=fa is not None and (fb is None or abs(fa)<=abs(fb));est=a if i else None if fb is None else b;value=fa if i else fb;m=midpoint(a,b)
        return dict(status=status,lo=a,hi=b,fLo=fa,fHi=fb,estimate=est,residual=None if value is None else abs(value),midpoint=m,radius=max(m-a,b-m),
            signBracket=fa is not None and fb is not None and (fa==0 or fb==0 or opposite(fa,fb)),evaluations=evaluations,derivativeEvaluations=de,trace=trace)
    fa,fb=evaluate(a),evaluate(b)
    if fa is None or fb is None:return finish('invalidEvaluation')
    if fa==0:b=a;fb=fa;return finish('sampledZero')
    if fb==0:a=b;fa=fb;return finish('sampledZero')
    if not opposite(fa,fb):return finish('noSignChange')
    for _ in range(max_iterations):
        width=b-a
        if width<=at+rt*max(abs(a),abs(b)):return finish('widthReached')
        m=midpoint(a,b)
        if not a<m<b:return finish('stagnated')
        x=m;used='bisection';candidate=float('nan')
        if method=='newton':
            p,y=(a,fa) if abs(fa)<=abs(fb) else (b,fb);de+=1;d=derivative(p)
            if valid(d) and d!=0:candidate=p-y/float(d)
        elif method=='secant':
            aa,bb=abs(fa),abs(fb);candidate=a+width*(aa/(aa+bb))
        if a<candidate<b and candidate-a>=width/4 and b-candidate>=width/4:x=candidate;used=method
        y=evaluate(x);trace.append(dict(lo=a,hi=b,fLo=fa,fHi=fb,x=x,fx=y,used=used))
        if y is None:return finish('invalidEvaluation')
        if y==0:a=b=x;fa=fb=y;return finish('sampledZero')
        if opposite(fa,y):b,fb=x,y
        else:a,fa=x,y
    return finish('widthReached' if b-a<=at+rt*max(abs(a),abs(b)) else 'iterationLimit')
def samples(x,y,l,h):
    if not isinstance(x,(list,tuple)) or not isinstance(y,(list,tuple)) or len(x)!=len(y) or not l<=len(x)<=h:raise ValueError('Invalid interpolation samples')
    rows=sorted((real(a),real(b)) for a,b in zip(x,y))
    if any(rows[i][0]<=rows[i-1][0] for i in range(1,len(rows))):raise ValueError('Duplicate interpolation node')
    return rows
def point(rows,t):
    t=real(t)
    if not rows[0][0]<=t<=rows[-1][0]:raise ValueError('Extrapolation unsupported')
    return t
def product(a,b):
    v=a*b
    if a!=0 and b!=0 and (not isfinite(v) or abs(v)<NORMAL):raise ValueError('Underresolved product')
    return v
def ratio(a,b):
    v=a/b
    if a!=0 and abs(v)<NORMAL:raise ValueError('Underresolved ratio')
    return v
def barycentric_interpolate(x,y,t):
    rows=samples(x,y,1,32);t=point(rows,t)
    for i,(u,v) in enumerate(rows):
        if u==t:return dict(value=v,condition=1.,numeratorCondition=1.,nodeIndex=i)
    if len(rows)==2:
        r=linear_pair(rows[0],rows[1],t);return dict(value=r['value'],condition=1.,numeratorCondition=r['numeratorCondition'],nodeIndex=None)
    span=rows[-1][0]-rows[0][0];weights=[]
    for i,(u,_) in enumerate(rows):
        factors=[];sign=1.
        for j,(v,_) in enumerate(rows):
            if i!=j:
                d=(u-v)/span
                if abs(d)<1e-8:raise ValueError('Unresolved relative node separation')
                sign*=1 if d>0 else -1;factors.append(abs(d))
        p=1.
        for z in sorted(factors):p*=z
        weights.append(sign/p)
    scale=max(map(abs,weights));delta=[t-u for u,_ in rows];nearest=min(map(abs,delta))
    terms=[product(ratio(w,scale),ratio(nearest,d)) for w,d in zip(weights,delta)]
    denominator=total(terms)
    if denominator==0:raise ValueError('Unresolved barycentric conditioning')
    condition=total(map(abs,terms))/abs(denominator)
    if not isfinite(condition) or condition>1e8:raise ValueError('Unresolved barycentric conditioning')
    weighted=[product(w,r[1]) for w,r in zip(terms,rows)];numerator=total(weighted);mass=total(map(abs,weighted))
    nc=1. if mass==0 else float('inf') if numerator==0 else mass/abs(numerator)
    if not isfinite(nc) or nc>1e8:raise ValueError('Unresolved barycentric numerator cancellation')
    value=numerator/denominator
    if not isfinite(value) or (numerator!=0 and abs(value)<NORMAL):raise ValueError('Unresolved interpolated value')
    return dict(value=value,condition=condition,numeratorCondition=nc,nodeIndex=None)
def two_sum(a,b):
    s=a+b;z=s-a;return s,(a-(s-z))+(b-z)
def two_product(a,b):
    if a==0 or b==0:return 0.,0.
    p=a*b
    if not isfinite(p) or abs(p)<2.**-900:raise ValueError('Unresolved exact product expansion')
    def split(x):
        t=134217729*x;h=t-(t-x);return h,x-h
    ah,al=split(a);bh,bl=split(b)
    return p,al*bl-(((p-ah*bh)-al*bh)-ah*bl)
def exact_linear(a,b,fa,fb,t):
    span=b-a;scale=2.**floor(log2(span));expansion=[]
    def grow(v):
        nonlocal expansion
        q=v;nxt=[]
        for e in expansion:
            s,r=two_sum(q,e)
            if r!=0:nxt.append(r)
            q=s
        if q!=0:nxt.append(q)
        expansion=nxt
    for u,v,y in ((b,t,fa),(t,a,fb)):
        for d in two_sum(u,-v):
            for z in two_product(ratio(d,scale),y):grow(z)
    num=total(expansion);val=num/(span/scale)
    if not isfinite(val) or (num!=0 and abs(val)<NORMAL):raise ValueError('Unresolved interpolated value')
    return val
def linear_pair(left,right,t):
    a,fa=left;b,fb=right;w,v=ratio(b-t,b-a),ratio(t-a,b-a)
    p,q=product(w,fa),product(v,fb);num=total([p,q]);mass=abs(p)+abs(q)
    c=1. if mass==0 else float('inf') if num==0 else mass/abs(num)
    value=exact_linear(a,b,fa,fb,t) if c>1e4 else num
    recovered=1. if mass==0 else float('inf') if value==0 else mass/abs(value)
    return dict(value=value,weights=[w,v],numeratorCondition=recovered if isfinite(recovered) else None)
def piecewise_linear(x,y,t):
    rows=samples(x,y,2,512);t=point(rows,t)
    for i,(u,v) in enumerate(rows):
        if u==t:return dict(value=v,nodeIndex=i,segment=None,weights=None,numeratorCondition=1.)
    j=next(j for j,r in enumerate(rows) if r[0]>t);r=linear_pair(rows[j-1],rows[j],t)
    return dict(**r,nodeIndex=None,segment=[j-1,j])
def grid(a,b):
    m=midpoint(a,b);w=b-a
    if not a<m<b or abs((m-a)/w-.5)>5e-9 or abs((b-m)/w-.5)>5e-9:return None
    return m
def panel(a,b,fa,fm,fb):
    s=total([fa,4*fm,fb]);avg=s/6
    if s!=0 and abs(avg)<NORMAL:return None
    v=(b-a)*avg
    if avg!=0 and (not isfinite(v) or abs(v)<NORMAL):return None
    return v
def adaptive_simpson(f,lo,hi,absolute_tolerance=1e-8,max_evaluations=8193,max_depth=20,min_depth=0):
    if not callable(f):raise ValueError('Expected native callable')
    a,b=real(lo),real(hi);tol=real(absolute_tolerance,1e-250,1e200);integer(max_evaluations,3,8193);integer(max_depth,0,24);integer(min_depth,0,max_depth)
    sign=1
    if a>b:a,b=b,a;sign=-1
    evaluations=deepest=0;accepted=[];errors=[];trace=[];stack=[]
    def evaluate(x):
        nonlocal evaluations
        evaluations+=1;y=f(x);return float(y) if valid(y) else None
    def finish(status,known=True,extra=()):
        return dict(status=status,value=sign*total([*accepted,*extra,*(z[6] for z in stack)]) if known else None,
            estimatedError=total(errors) if status=='estimatedConverged' else None,evaluations=evaluations,acceptedPanels=len(accepted),
            unresolvedPanels=len(extra)+len(stack),maxDepthReached=deepest,trace=trace)
    if a==b:return finish('estimatedConverged')
    m=grid(a,b)
    if m is None:return finish('stagnated',False)
    fa,fm,fb=evaluate(a),evaluate(m),evaluate(b)
    if None in (fa,fm,fb):return finish('invalidEvaluation',False)
    s=panel(a,b,fa,fm,fb)
    if s is None:return finish('numericFailure',False)
    stack.append((a,b,m,fa,fm,fb,s,0,tol))
    while stack:
        a,b,m,fa,fm,fb,s,depth,local=stack.pop();deepest=max(deepest,depth);l,r=grid(a,m),grid(m,b)
        if l is None or r is None:return finish('stagnated',True,[s])
        if evaluations+2>max_evaluations:return finish('evaluationLimit',True,[s])
        fl,fr=evaluate(l),evaluate(r)
        if fl is None or fr is None:return finish('invalidEvaluation',False,[s])
        sl,sr=panel(a,m,fa,fl,fm),panel(m,b,fm,fr,fb)
        if sl is None or sr is None:return finish('numericFailure',False,[s])
        refined=total([sl,sr]);delta=total([sl,sr,-s]);err=abs(delta/15);corrected=total([refined,delta/15])
        if depth>=min_depth and err<=local:
            accepted.append(corrected);errors.append(err);trace.append(dict(lo=a,hi=b,depth=depth,estimatedError=err,value=corrected));continue
        if depth>=max_depth:return finish('depthLimit',True,[refined])
        nxt=local/2
        if nxt==0:return finish('numericFailure',True,[refined])
        stack.extend([(m,b,r,fm,fr,fb,sr,depth+1,nxt),(a,m,l,fa,fl,fm,sl,depth+1,nxt)])
    return finish('estimatedConverged')
