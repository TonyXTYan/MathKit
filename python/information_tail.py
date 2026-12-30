"""Stable finite information metrics, deterministic prefix codes and log binomial tails."""
from math import fsum,log,log1p,exp,expm1,isfinite,gcd
SCALE=10**6
def _int(x,l,u):
    if type(x) is not int or not l<=x<=u:raise ValueError("invalid bounded integer")
    return x
def _weights(v):
    if not isinstance(v,(list,tuple)) or not 1<=len(v)<=128:raise ValueError("invalid weight vector")
    a=[_int(x,0,SCALE) for x in v]
    if not any(a):raise ValueError("zero mass")
    return a
def _fdiv(P,Q,p,q):
    if not p:return q/Q
    a=p*Q;b=q*P;d=a-b;t=d/b
    if not d:return 0.
    if abs(t)<=.125:
        h=0.
        for k in range(24,1,-1):h=h*t+(1 if k%2==0 else -1)/(k*(k-1))
        f=t*t*h
    else:
        r=a/b;f=r*log(r)-r+1
    return q/Q*f
def _kl(p,q,P,Q):
    if any(a>0 and b==0 for a,b in zip(p,q)):return None
    return fsum(_fdiv(P,Q,a,b) for a,b in zip(p,q) if b)
def finite_information_metrics(prior,other):
    p=_weights(prior);q=_weights(other)
    if len(p)!=len(q):raise ValueError("support length mismatch")
    P=sum(p);Q=sum(q);ent=fsum(v/P*log1p((P-v)/v) for v in p if v)
    div=_kl(p,q,P,Q);cross=None if div is None else fsum(v/P*log1p((Q-q[i])/q[i]) for i,v in enumerate(p) if v)
    return dict(entropy=ent,crossEntropy=cross,klDivergence=div,supportMismatch=div is None)
def _tree(w):
    forest=[(v,i,i) for i,v in enumerate(w) if v]
    while len(forest)>1:
        forest.sort(key=lambda z:z[:2]);a=forest.pop(0);b=forest.pop(0)
        forest.append((a[0]+b[0],min(a[1],b[1]),(a[2],b[2])))
    return forest[0]
def _walk(node,codes,prefix):
    if type(node) is int:codes[node]=prefix or "0"
    else:_walk(node[0],codes,prefix+"0");_walk(node[1],codes,prefix+"1")
def huffman_codebook_exact(input):
    w=_weights(input);total,_,root=_tree(w);codes=[None]*len(w);_walk(root,codes,"")
    cost=sum(v*len(c) for v,c in zip(w,codes) if c is not None);g=gcd(cost,total)
    return dict(codes=codes,weightedBits=cost,totalWeight=total,averageBits=[cost//g,total//g])
def huffman_encode_exact(input,symbols):
    codes=huffman_codebook_exact(input)["codes"]
    if not isinstance(symbols,(tuple,list)) or len(symbols)>4096:raise ValueError("invalid message length")
    parts=[]
    for x in symbols:
        c=codes[_int(x,0,len(codes)-1)]
        if c is None:raise ValueError("zero-weight symbol")
        parts.append(c)
    out="".join(parts)
    if len(out)>65536:raise ValueError("bit limit exceeded")
    return out
def huffman_decode_exact(input,bits):
    _,_,root=_tree(_weights(input))
    if type(bits) is not str or len(bits)>65536 or any(c not in "01" for c in bits):raise ValueError("invalid bit string")
    if type(root) is int:
        if "1" in bits or len(bits)>4096:raise ValueError("invalid singleton code or message length")
        return [root]*len(bits)
    out=[];node=root
    for b in bits:
        node=node[int(b)]
        if type(node) is int:
            out.append(node)
            if len(out)>4096:raise ValueError("message limit exceeded")
            node=root
    if node is not root:raise ValueError("incomplete final code")
    return out
def _logs(p):
    return (log(p/SCALE),log1p(-p/SCALE)) if p<=SCALE//2 else (log1p(-(SCALE-p)/SCALE),log((SCALE-p)/SCALE))
def bernoulli_cgf_reference(p,theta):
    p=_int(p,0,SCALE)
    if type(theta) not in (int,float) or not -1000<=theta<=1000 or not isfinite(theta):raise ValueError("invalid tilt")
    if p==0:return dict(cgf=0.,tiltedMean=0.,tiltedVariance=0.)
    if p==SCALE:return dict(cgf=float(theta),tiltedMean=1.,tiltedVariance=0.)
    lp,lq=_logs(p);a=lq;b=lp+theta;m=max(a,b)
    c=log1p(p/SCALE*expm1(theta)) if abs(theta)<=.5 else m+log1p(exp(min(a,b)-m))
    v=exp(-abs(b-a));den=1+v;mean=1/den if b>=a else v/den;comp=v/den if b>=a else 1/den
    return dict(cgf=c,tiltedMean=mean,tiltedVariance=mean*comp)
def _logmass(n,k,p):
    lp,lq=_logs(p);r=min(k,n-k)
    return fsum(log1p((n-2*j+1)/j) for j in range(1,r+1))+k*lp+(n-k)*lq
def _direct(n,k,p,upper):
    t=1.;terms=[t]
    for j in (range(k,n) if upper else range(k,0,-1)):
        t*=((n-j)*p)/((j+1)*(SCALE-p)) if upper else j*(SCALE-p)/((n-j+1)*p)
        terms.append(t)
        if t==0:break
    L=_logmass(n,k,p)+log(fsum(terms))
    if not L<0:raise ValueError("unresolved rounded tail")
    return L
def binomial_tail_rate_reference(n,k,p):
    n=_int(n,1,4096);k=_int(k,0,n+1);p=_int(p,0,SCALE)
    if k==0 or p==SCALE and k<=n:return dict(tail=1.,logTail=0.,complement=0.,logComplement=None,rate=0.,chernoffBound=1.,logChernoff=0.)
    if k>n or p==0:return dict(tail=0.,logTail=None,complement=1.,logComplement=0.,rate=None,chernoffBound=0.,logChernoff=None)
    up=k*SCALE>n*p;L=_direct(n,k if up else k-1,p,up);a=exp(L);b=-expm1(L);lb=log1p(-a) if a<=.5 else log(b)
    rate=_kl([k,n-k],[p,SCALE-p],n,SCALE) if up else 0.;lc=-n*rate
    return dict(tail=a if up else b,logTail=L if up else lb,complement=b if up else a,logComplement=lb if up else L,rate=rate,chernoffBound=exp(lc),logChernoff=lc)
