"""Bounded finite MH/Gibbs/rejection, ideal and independent-midpoint grid diagnostics."""
import math,sys
from .probability import finite_pmf,finite_cdf,classify_markov
from .continuous_probability import open_uniform
M=2**32;MIN=2.**-400
def _count(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi:raise ValueError("integer domain")
    return x
def _real(x,lo,hi):
    if type(x) not in (int,float) or not lo<=x<=hi or not math.isfinite(x):raise ValueError("real domain")
    return float(x)
def _weights(a,n=None):
    if not isinstance(a,(list,tuple)) or not 1<=len(a)<=32 or (n is not None and len(a)!=n):raise ValueError("weight shape")
    return [_real(x,0,sys.float_info.max) for x in a]
def _prod(a,b):
    if a==0 or b==0:return (0.,0.)
    p=a*b
    def split(x):
        c=134217729*x;h=c-(c-x);return h,x-h
    ah,al=split(a);bh,bl=split(b);return p,al*bl-(((p-ah*bh)-al*bh)-ah*bl)
def _diff(a,b):return math.fsum([*a,-b[0],-b[1]])
def _threshold(p):return max(0,min(M,math.ceil(p*M-.5)))
def _near_grid(p):
    t=p*M-.5;return abs(t-round(t))<=2e-6
def _dist(w):
    s=list(range(len(w)));p=finite_pmf(s,w)
    if any(0<x<MIN for x in p):raise ValueError("positive normalized mass below 2^-400")
    cdf=finite_cdf(s,w);edges=[_threshold(x) for x in cdf];counts=[e-(0 if i==0 else edges[i-1]) for i,e in enumerate(edges)]
    return p,edges,counts,sum(_near_grid(x) for x in cdf)
def _choose(edges,seed):
    for i,e in enumerate(edges):
        if seed<e:return i
    raise ValueError("grid partition unresolved")
def _class(p,K):
    s=[i for i,v in enumerate(p) if v>0];a,b,c=classify_markov([[K[i][j] for j in s] for i in s]);return dict(irreducible=a,period=b,aperiodic=c)
def _residuals(p,K):
    db=st=row=0.
    for i in range(len(p)):
        row=max(row,abs(math.fsum(K[i])-1));terms=[]
        for j in range(len(p)):
            db=max(db,abs(_diff(_prod(p[i],K[i][j]),_prod(p[j],K[j][i]))));terms.extend(_prod(p[j],K[j][i]))
        st=max(st,abs(math.fsum([*terms,-p[i]])))
    return dict(detailedBalanceResidual=db,stationarityResidual=st,rowResidual=row)
def _inspect(p,K,G):
    le=lh=0
    for i,v in enumerate(p):
        if v>0:
            for j,q in enumerate(K[i]):
                if q>0 and G[i][j]==0:
                    if i==j:lh+=1
                    else:le+=1
    a=_residuals(p,K);g=_residuals(p,G)
    if max(a.values())>1e-12:raise ValueError("kernel numeric residual unresolved")
    return dict(target=p,support=[i for i,v in enumerate(p) if v>0],kernel=K,gridKernel=G,idealClass=_class(p,K),gridClass=_class(p,G),idealResiduals=a,gridResiduals=g,lostEdges=le,lostHolds=lh)
def _mh(target,proposal):
    w=_weights(target);n=len(w);p,_,_,_=_dist(w)
    if not isinstance(proposal,(list,tuple)) or len(proposal)!=n:raise ValueError("proposal shape")
    rows=[_dist(_weights(r,n)) for r in proposal];Q=[r[0] for r in rows];A=[[0.]*n for _ in w];K=[[0.]*n for _ in w];G=[[0.]*n for _ in w];ac=[[0]*n for _ in w]
    nb=lp=la=lr=ng=0
    for i in range(n):
        A[i][i]=1.;ac[i][i]=M
        if p[i]==0:K[i][i]=G[i][i]=1.;continue
        rej=[Q[i][i]];grej=[rows[i][2][i]/M];lp+=int(Q[i][i]>0 and rows[i][2][i]==0)
        for j in range(n):
            if i==j:continue
            q=Q[i][j]
            if q==0:continue
            lp+=int(rows[i][2][j]==0);f=_prod(p[i],q);rev=_prod(p[j],Q[j][i]);delta=_diff(f,rev)
            if rev[0]>0 and abs(delta)<=2e-14*max(f[0],rev[0]) and i<j:nb+=1
            rejected=0.
            if delta<=0:A[i][j]=1.;K[i][j]=q
            else:A[i][j]=min(1.,rev[0]/f[0]);K[i][j]=min(q,rev[0]/p[i]);rejected=delta/p[i]
            rej.append(rejected);ac[i][j]=_threshold(A[i][j]);ng+=int(_near_grid(A[i][j]));qp=rows[i][2][j]/M;ap=ac[i][j]/M;G[i][j]=qp*ap;grej.append(qp*(1-ap));la+=int(A[i][j]>0 and ac[i][j]==0);lr+=int(rejected>0 and ac[i][j]==M)
        K[i][i]=min(1.,math.fsum(rej));G[i][i]=math.fsum(grej)
    public=dict(**_inspect(p,K,G),proposal=Q,proposalGridCounts=[r[2] for r in rows],acceptance=A,acceptGridCounts=ac,nearBalancePairs=nb,lostProposalBins=lp,lostAcceptanceBins=la,lostRejectionBins=lr,nearProposalGridBoundaries=sum(r[3] for r in rows),nearAcceptanceGridBoundaries=ng)
    return p,rows,ac,public
def mh_kernel(target,proposal):return _mh(target,proposal)[3]
def _visits(p,states):
    v=[0]*len(p)
    for x in states:v[x]+=1
    return dict(visits=v,unvisitedPositiveStates=[i for i,c in enumerate(v) if p[i]>0 and c==0])
def mh_sample(target,proposal,start,seed,steps):
    p,rows,ac,_=_mh(target,proposal);start=_count(start,0,len(p)-1)
    if p[start]==0:raise ValueError("start outside target support")
    seed=_count(seed,0,M-1);steps=_count(steps,0,8192);states=[start];proposals=[];accepted=[];accept=move=0
    for _ in range(steps):
        u=open_uniform(seed);j=_choose(rows[start][1],u["seed"]);v=open_uniform(u["seed"]);seed=v["seed"];ok=seed<ac[start][j];proposals.append(j);accepted.append(ok)
        if ok:accept+=1;move+=int(j!=start);start=j
        states.append(start)
    return dict(states=states,proposals=proposals,accepted=accepted,acceptCount=accept,moveCount=move,seed=seed,**_visits(p,states))
def _gibbs(joint):
    if not isinstance(joint,(list,tuple)) or not 1<=len(joint)<=8 or not isinstance(joint[0],(list,tuple)):raise ValueError("joint shape")
    m=len(joint);n=_count(len(joint[0]),1,8)
    if m*n>32:raise ValueError("joint state count")
    W=[_weights(r,n) for r in joint];p,_,_,_=_dist([v for row in W for v in row]);rows=[_dist(r) if any(r) else None for r in W];cols=[_dist(r) if any(r) else None for r in zip(*W)]
    K=[[0.]*(m*n) for _ in p];G=[[0.]*(m*n) for _ in p];lost=sum(v>0 and c==0 for r in rows+cols if r is not None for v,c in zip(r[0],r[2]))
    for i in range(m):
        for j in range(n):
            a=i*n+j
            if p[a]==0:K[a][a]=G[a][a]=1.;continue
            for u in range(m):K[a][u*n+j]+=.5*cols[j][0][u];G[a][u*n+j]+=.5*cols[j][2][u]/M
            for v in range(n):K[a][i*n+v]+=.5*rows[i][0][v];G[a][i*n+v]+=.5*rows[i][2][v]/M
    public=dict(**_inspect(p,K,G),shape=[m,n],conditionalY=[r[0] if r else None for r in rows],conditionalX=[r[0] if r else None for r in cols],conditionalYGridCounts=[r[2] if r else None for r in rows],conditionalXGridCounts=[r[2] if r else None for r in cols],lostConditionalBins=lost,nearConditionalGridBoundaries=sum(r[3] for r in rows+cols if r is not None))
    return m,n,p,rows,cols,public
def gibbs_kernel(joint):return _gibbs(joint)[5]
def gibbs_sample(joint,start,seed,steps):
    m,n,p,rows,cols,_=_gibbs(joint);start=_count(start,0,len(p)-1)
    if p[start]==0:raise ValueError("start outside target support")
    seed=_count(seed,0,M-1);steps=_count(steps,0,8192);states=[start];updates=[];move=0
    for _ in range(steps):
        i,j=divmod(start,n);u=open_uniform(seed);v=open_uniform(u["seed"]);seed=v["seed"]
        if u["seed"]<M//2:updates.append(0);i=_choose(cols[j][1],seed)
        else:updates.append(1);j=_choose(rows[i][1],seed)
        nxt=i*n+j;move+=int(nxt!=start);start=nxt;states.append(start)
    return dict(states=states,coordinates=[list(divmod(a,n)) for a in states],updates=updates,moveCount=move,seed=seed,**_visits(p,states))
def _rejection(target,proposal):
    w=_weights(target);p,_,_,_=_dist(w);q=_dist(_weights(proposal,len(w)))
    if any(v>0 and q[0][i]==0 for i,v in enumerate(p)):raise ValueError("proposal lacks target support")
    ratios=[0. if v==0 else v/q[0][i] for i,v in enumerate(p)];env=max(ratios);alpha=[v/env for v in ratios];ac=[_threshold(v) for v in alpha];grid=math.fsum(c/M*(a/M) for c,a in zip(q[2],ac));lost=sum(v>0 and (q[2][i]==0 or ac[i]==0) for i,v in enumerate(p))
    return q,ac,dict(target=p,proposal=q[0],proposalGridCounts=q[2],envelope=env,idealAcceptance=1/env,acceptance=alpha,acceptGridCounts=ac,gridAcceptance=grid,lostTargetBins=lost,nearProposalGridBoundaries=q[3],nearAcceptanceGridBoundaries=sum(_near_grid(x) for x in alpha))
def rejection_reference(target,proposal):return _rejection(target,proposal)[2]
def rejection_samples(target,proposal,seed,n,budget):
    q,ac,_=_rejection(target,proposal);seed=_count(seed,0,M-1);initial=seed;n=_count(n,0,8192);budget=_count(budget,0,8192);attempts=0;values=[]
    while len(values)<n and attempts<budget:
        u=open_uniform(seed);j=_choose(q[1],u["seed"]);v=open_uniform(u["seed"]);seed=v["seed"];attempts+=1
        if seed<ac[j]:values.append(j)
    complete=len(values)==n
    return dict(complete=complete,values=values if complete else [],seed=seed if complete else initial,attempts=attempts,acceptedBeforeExhaustion=len(values))
def _ints(a,n,hi):
    if not isinstance(a,(list,tuple)) or len(a)!=n:raise ValueError("integer shape")
    return [_count(x,0,hi) for x in a]
def exact_kernel_certificate(target,kernel,denominator):
    if not isinstance(target,(list,tuple)):raise ValueError("target shape")
    n=_count(len(target),1,32);p=_ints(target,n,2**20);d=_count(denominator,1,2**24)
    if not any(p) or not isinstance(kernel,(list,tuple)) or len(kernel)!=n:raise ValueError("certificate shape")
    K=[_ints(r,n,d) for r in kernel]
    if any(sum(r)!=d for r in K):raise ValueError("exact row sum")
    b=max(abs(p[i]*K[i][j]-p[j]*K[j][i]) for i in range(n) for j in range(n));v=max(abs(sum(p[j]*K[j][i] for j in range(n))-p[i]*d) for i in range(n))
    return dict(detailedBalance=b==0,invariant=v==0,maxBalanceNumerator=b,maxInvarianceNumerator=v)
def exact_mh_acceptance(target,proposal,i,j):
    if not isinstance(target,(list,tuple)):raise ValueError("target shape")
    n=_count(len(target),1,32);w=_ints(target,n,4096)
    if not isinstance(proposal,(list,tuple)) or len(proposal)!=n:raise ValueError("proposal shape")
    q=[_ints(r,n,4096) for r in proposal];R=[sum(r) for r in q]
    if any(v==0 for v in R):raise ValueError("zero proposal row")
    i=_count(i,0,n-1);j=_count(j,0,n-1)
    if w[i]==0:raise ValueError("start outside target support")
    if q[i][j]==0 or w[j]==0:return [0,1]
    num=w[j]*q[j][i]*R[i];den=w[i]*q[i][j]*R[j]
    if num>=den:return [1,1]
    g=math.gcd(num,den);return [num//g,den//g]
def mcmc_diagnostics(values,burn_in,max_lag,thin=1):
    if not isinstance(values,(list,tuple)):raise ValueError("values shape")
    N=_count(len(values),2,8193);a=[_real(x,-1e6,1e6) for x in values]
    if any(0<abs(x)<2.**-200 for x in a):raise ValueError("observable magnitude below resolution domain")
    burn_in=_count(burn_in,0,N-2);thin=_count(thin,1,N);x=a[burn_in::thin];n=_count(len(x),2,8193);max_lag=_count(max_lag,0,min(256,n-1));off=[v-x[0] for v in x];scale=max(map(abs,off))
    if scale==0:return dict(burnIn=burn_in,thin=thin,count=n,mean=x[0],variance=0.,autocorrelation=[None]*(max_lag+1),tau=None,ess=None,usedLags=0,windowExhausted=False,negativeCorrelation=False,constant=True)
    u=[v/scale for v in off];mu=math.fsum(u)/n;c=[v-mu for v in u];den=math.fsum(v*v for v in c);rho=[1.]
    for lag in range(1,max_lag+1):rho.append(math.fsum(v*w for v,w in zip(c[:-lag],c[lag:]))/den)
    tau=1.;used=0;exhausted=True
    for lag in range(1,max_lag,2):
        pair=rho[lag]+rho[lag+1]
        if pair<=0:exhausted=False;break
        tau+=2*pair;used=lag+1
    return dict(burnIn=burn_in,thin=thin,count=n,mean=x[0]+math.fsum(off)/n if scale<=abs(x[0])/2 else math.fsum(x)/n,variance=scale*scale*den/(n-1),autocorrelation=rho,tau=None if max_lag<2 else tau,ess=None if max_lag<2 else n/tau,usedLags=used,windowExhausted=exhausted,negativeCorrelation=any(v<0 for v in rho),constant=False)
