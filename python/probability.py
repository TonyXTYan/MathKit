"""Finite probability, deterministic reference sampling and row-stochastic chains."""
from math import isfinite, sqrt, floor, gcd
from sys import float_info
from .implicit import solve_linear

MAX_SUPPORT, MAX_STATES, MAX_DRAWS, RNG_MOD, TOL = 4096, 128, 1_000_000, 2**32, 1e-12


def _finite(x):
    if type(x) not in (int, float):
        raise ValueError("Expected finite real numbers")
    try:
        y = float(x)
    except OverflowError as exc:
        raise ValueError("Expected finite real numbers") from exc
    if not isfinite(y):
        raise ValueError("Expected finite real numbers")
    return y


def _vector(a, limit=MAX_SUPPORT):
    if not isinstance(a, (list, tuple)) or not 1 <= len(a) <= limit:
        raise ValueError("Invalid vector length")
    return [_finite(x) for x in a]


def _count(n, maximum=MAX_DRAWS):
    if type(n) is not int or not 0 <= n <= maximum:
        raise ValueError("Invalid count")
    return n


def _sum(a):
    s = c = 0.0
    for x in a:
        y = _finite(x-c)
        t = _finite(s+y)
        c, s = _finite((t-s)-y), t
    return s


def _normalize(w):
    w = _vector(w)
    scale = max(w)
    if min(w) < 0 or scale == 0:
        raise ValueError("Expected nonnegative weights with positive total")
    z = [x/scale for x in w]
    total = _sum(z)
    p = [x/total for x in z]
    if any(x < float_info.min and v > 0 for x,v in zip(p,w)):
        raise ValueError("Positive weight is under-resolved")
    return p


def _cdf(p):
    s = c = prev = 0.0
    last = max(i for i,x in enumerate(p) if x > 0)
    out = []
    for i,x in enumerate(p):
        if i >= last:
            prev = 1.0
        elif x != 0:
            y = x-c
            t = s+y
            c,s = (t-s)-y,t
            prev = max(prev,min(1.0,s))
        out.append(prev)
    return out


def _pmf(s,w):
    s,p = _vector(s),_normalize(w)
    if len(s) != len(p) or any(a >= b for a,b in zip(s,s[1:])):
        raise ValueError("Support must be strictly increasing, one weight per point")
    return s,p


def finite_pmf(s,w):
    return _pmf(s,w)[1]


def finite_cdf(s,w):
    return _cdf(_pmf(s,w)[1])


def cdf_at(s,w,x):
    xs,p = _pmf(s,w)
    x = _finite(x)
    i = next((i for i,v in enumerate(xs) if v>x),len(xs))
    return 0.0 if i==0 else 1.0 if i==len(xs) else _cdf(p)[i-1]


def quantile(s,w,u):
    xs,p = _pmf(s,w)
    u = _finite(u)
    if not 0 <= u <= 1:
        raise ValueError("Expected quantile in [0,1]")
    if u==0: return xs[next(i for i,x in enumerate(p) if x>0)]
    if u==1: return xs[max(i for i,x in enumerate(p) if x>0)]
    return xs[next(i for i,v in enumerate(_cdf(p)) if v>=u)]


def _midpoint(lo,hi):
    span=hi-lo
    return lo+span/2 if isfinite(span) else lo/2+hi/2


def _variance(value,spread):
    if spread and value < float_info.min:
        raise ValueError("Variance is under-resolved")
    return value


def finite_moments(s,w):
    xs,p = _pmf(s,w)
    support=[x for x,q in zip(xs,p) if q>0]
    lo,hi=support[0],support[-1]
    origin=_midpoint(lo,hi)
    d=[0.0 if q==0 else _finite(x-origin) for x,q in zip(xs,p)]
    shifted_mean=_sum(x*q for x,q in zip(d,p))
    terms=[]
    for x,q in zip(d,p):
        if q==0: terms.append(0.0)
        else:
            a = sqrt(q)*_finite(x-shifted_mean)
            terms.append(_finite(a*a))
    return _sum(x*q for x,q in zip(xs,p)),_variance(_sum(terms),lo!=hi)


def sample_statistics(values):
    values = _vector(values,MAX_DRAWS)
    n=len(values)
    lo,hi=min(values),max(values)
    origin=_midpoint(lo,hi)
    d=[_finite(x-origin) for x in values]
    shifted_mean=_sum(x/n for x in d)
    mean=_finite(origin+shifted_mean)
    if n==1:return n,mean,None,None
    scale=1/sqrt(n-1)
    def term(x):
        a=scale*_finite(x-shifted_mean)
        return _finite(a*a)
    variance=_variance(_sum(term(x) for x in d),lo!=hi)
    return n,mean,variance,sqrt(variance)/sqrt(n)


def next_seed(seed):
    return (1664525*_count(seed,RNG_MOD-1)+1013904223)%RNG_MOD


def _sample_index(edges,u):
    lo,hi=0,len(edges)
    while lo<hi:
        m=(lo+hi)//2
        if edges[m]>u: hi=m
        else: lo=m+1
    return lo


def seeded_samples(s,w,seed,n):
    xs,p=_pmf(s,w)
    edges=_cdf(p)
    seed,n=_count(seed,RNG_MOD-1),_count(n)
    values=[]
    for _ in range(n):
        seed=next_seed(seed)
        values.append(xs[_sample_index(edges,seed/RNG_MOD)])
    return values,seed


def binomial_pmf(n,p):
    n,p=_count(n,512),_finite(p)
    if not 0 <= p <= 1: raise ValueError("Expected probability in [0,1]")
    support=list(range(n+1)); w=[0.0]*(n+1)
    if p in (0,1):
        w[0 if p==0 else n]=1.0
        return support,w
    mode=min(n,floor((n+1)*p));w[mode]=1.0
    for i in range(mode,0,-1):
        w[i-1]=_finite(w[i]*(i/(n-i+1))*((1-p)/p))
    for i in range(mode,n):
        w[i+1]=_finite(w[i]*((n-i)/(i+1))*(p/(1-p)))
    if any(x==0 for x in w):raise ValueError("Positive binomial probability underflows")
    return support,_normalize(w)


def _probability(a,n):
    a=_vector(a,MAX_STATES)
    if len(a)!=n or min(a)<0 or max(a)>1 or abs(_sum(a)-1)>TOL:
        raise ValueError("Expected a normalized probability vector")
    return _normalize(a)


def _matrix(P):
    if not isinstance(P,(list,tuple)) or not 1<=len(P)<=MAX_STATES:
        raise ValueError("Invalid transition matrix size")
    return [_probability(row,len(P)) for row in P]


def _step(P,p):
    return _normalize([_sum(v*P[i][j] for i,v in enumerate(p)) for j in range(len(p))])


def markov_step(P,p):
    P=_matrix(P)
    return _step(P,_probability(p,len(P)))


def markov_propagate(P,p,n):
    P=_matrix(P);p=_probability(p,len(P));n=_count(n,10000)
    if n*len(P)**2>20_000_000:raise ValueError("Propagation work limit exceeded")
    for _ in range(n):p=_step(P,p)
    return p


def markov_path(P,start,seed,n):
    P=_matrix(P);start=_count(start,len(P)-1);seed=_count(seed,RNG_MOD-1);n=_count(n)
    edges=[_cdf(row) for row in P];states=[start]
    for _ in range(n):
        seed=next_seed(seed);start=_sample_index(edges[start],seed/RNG_MOD);states.append(start)
    return states,seed


def _distances(P,start,reverse=False):
    d=[-1]*len(P);d[start]=0;queue=[start]
    for u in queue:
        for v in range(len(P)):
            if d[v]<0 and (P[v][u] if reverse else P[u][v])>0:
                d[v]=d[u]+1;queue.append(v)
    return d


def _classify(P):
    d=_distances(P,0)
    if -1 in d or -1 in _distances(P,0,True):return False,None,None
    period=0
    for i,row in enumerate(P):
        for j,x in enumerate(row):
            if x>0:period=gcd(period,abs(d[i]+1-d[j]))
    return True,period,period==1


def classify_markov(P):
    return _classify(_matrix(P))


def _off_diagonal(P,i):
    return _sum(x for j,x in enumerate(P[i]) if j!=i)


def stationary_distribution(P):
    P=_matrix(P);n=len(P)
    if not _classify(P)[0]:raise ValueError("Stationary solver requires an irreducible chain")
    A=[[-_off_diagonal(P,i) if i==j else P[j][i] for j in range(n)] for i in range(n)]
    A[-1]=[1.0]*n;b=[0.0]*n;b[-1]=1.0
    raw=solve_linear(A,b)
    if any(x<=0 or x>1+TOL for x in raw):raise ValueError("Unresolved stationary solution")
    p=_normalize(raw)
    if any(abs(x-y)>1e-10 for x,y in zip(_step(P,p),p)):raise ValueError("Unresolved stationary residual")
    return p


def hitting_times(P,target):
    P=_matrix(P);n=len(P);target=_count(target,n-1)
    bad=[x<0 for x in _distances(P,target,True)]
    changed=True
    while changed:
        changed=False
        for i,row in enumerate(P):
            if i!=target and not bad[i] and any(x>0 and bad[j] for j,x in enumerate(row)):
                bad[i]=True;changed=True
    good=[i for i in range(n) if i!=target and not bad[i]]
    out=[None]*n;out[target]=0.0
    if not good:return out
    A=[[_off_diagonal(P,i) if i==j else -P[i][j] for j in good] for i in good]
    h=solve_linear(A,[1.0]*len(good))
    if any(x<1-TOL for x in h):raise ValueError("Unresolved hitting-time solution")
    for i,x in zip(good,h):out[i]=max(1.0,x)
    for i in good:
        terms=[0.0 if p==0 or i==j else _finite(p*_finite(out[i]-out[j])) for j,p in enumerate(P[i])]
        if abs(_sum(terms)-1)>1e-8*max(1.0,_sum(abs(x) for x in terms)):
            raise ValueError("Unresolved hitting-time residual")
    return out
