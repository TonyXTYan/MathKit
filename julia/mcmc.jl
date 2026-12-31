module FiniteMcmc
include("continuous_probability.jl")
using .ContinuousProbability: open_uniform
using .ContinuousProbability.Probability: finite_pmf,finite_cdf,classify_markov
export mh_kernel,mh_sample,gibbs_kernel,gibbs_sample,rejection_reference,rejection_samples,exact_kernel_certificate,exact_mh_acceptance,mcmc_diagnostics
const M=Int(2)^32
const MIN=2.0^-400
function count(n,lo,hi)
    n isa Integer&&!(n isa Bool)&&lo<=n<=hi||throw(ArgumentError("integer domain"));Int(n)
end
function realnum(x,lo,hi)
    x isa Real&&!(x isa Bool)&&lo<=x<=hi||throw(ArgumentError("real domain"))
    v=Float64(x);isfinite(v)&&lo<=v<=hi&&(x==0||v!=0)||throw(ArgumentError("real domain"));v
end
function weights(a,n=nothing)
    (a isa AbstractVector||a isa Tuple)&&1<=length(a)<=32&&(n===nothing||length(a)==n)||throw(ArgumentError("weight shape"))
    Float64[realnum(x,0,floatmax(Float64)) for x in a]
end
function esum(a)
    e=Float64[]
    for x in a
        q=x;out=Float64[]
        for v in e
            t=q+v;b=t-q;l=(q-(t-b))+(v-b);l!=0&&push!(out,l);q=t
        end
        q!=0&&push!(out,q);e=out
    end
    foldl(+,e;init=0.)
end
function prod2(a,b)
    p=a*b;(p,fma(a,b,-p))
end
diff2(a,b)=esum((a[1],a[2],-b[1],-b[2]))
threshold(p)=clamp(ceil(Int,p*M-.5),0,M)
neargrid(p)=begin t=p*M-.5;abs(t-round(t))<=2e-6 end
function dist(w)
    s=collect(0:length(w)-1);p=finite_pmf(s,w);any(v->0<v<MIN,p)&&throw(ArgumentError("positive normalized mass below 2^-400"))
    cdf=finite_cdf(s,w);edges=threshold.(cdf);counts=[e-(i==1 ? 0 : edges[i-1]) for (i,e) in enumerate(edges)]
    (p=p,edges=edges,counts=counts,near=sum(neargrid(v) for v in cdf))
end
function choose(edges,seed)
    i=findfirst(e->seed<e,edges);i===nothing&&throw(ArgumentError("grid partition unresolved"));i
end
function classify(p,K)
    s=findall(>(0),p);a,b,c=classify_markov([[K[i][j] for j in s] for i in s]);(irreducible=a,period=b,aperiodic=c)
end
function residuals(p,K)
    db=st=row=0.
    for i in eachindex(p)
        row=max(row,abs(esum(K[i])-1));terms=Float64[]
        for j in eachindex(p)
            db=max(db,abs(diff2(prod2(p[i],K[i][j]),prod2(p[j],K[j][i]))));append!(terms,prod2(p[j],K[j][i]))
        end
        st=max(st,abs(esum([terms;-p[i]])))
    end
    (detailedBalanceResidual=db,stationarityResidual=st,rowResidual=row)
end
function inspect(p,K,G)
    le=lh=0
    for i in eachindex(p),j in eachindex(p)
        if p[i]>0&&K[i][j]>0&&G[i][j]==0;if i==j;lh+=1;else;le+=1;end;end
    end
    a=residuals(p,K);g=residuals(p,G);maximum(a)<=1e-12||throw(ArgumentError("kernel numeric residual unresolved"))
    (target=p,support=findall(>(0),p).-1,kernel=K,gridKernel=G,idealClass=classify(p,K),gridClass=classify(p,G),idealResiduals=a,gridResiduals=g,lostEdges=le,lostHolds=lh)
end
function mh(target,proposal)
    w=weights(target);n=length(w);p=dist(w).p
    (proposal isa AbstractVector||proposal isa Tuple)&&length(proposal)==n||throw(ArgumentError("proposal shape"))
    rows=[dist(weights(r,n)) for r in proposal];Q=[r.p for r in rows]
    A=[zeros(n) for _=1:n];K=[zeros(n) for _=1:n];G=[zeros(n) for _=1:n];ac=[zeros(Int,n) for _=1:n];nb=lp=la=lr=ng=0
    for i=1:n
        A[i][i]=1.;ac[i][i]=M
        if p[i]==0;K[i][i]=G[i][i]=1.;continue;end
        rej=[Q[i][i]];gr=[rows[i].counts[i]/M];lp+=Int(Q[i][i]>0&&rows[i].counts[i]==0)
        for j=1:n
            q=Q[i][j];(i==j||q==0)&&continue;lp+=Int(rows[i].counts[j]==0)
            f=prod2(p[i],q);rev=prod2(p[j],Q[j][i]);delta=diff2(f,rev)
            rev[1]>0&&abs(delta)<=2e-14*max(f[1],rev[1])&&i<j&&(nb+=1)
            if delta<=0;A[i][j]=1.;K[i][j]=q;rejected=0.
            else;A[i][j]=min(1.,rev[1]/f[1]);K[i][j]=min(q,rev[1]/p[i]);rejected=delta/p[i];end
            push!(rej,rejected);ac[i][j]=threshold(A[i][j]);ng+=Int(neargrid(A[i][j]));qp=rows[i].counts[j]/M;ap=ac[i][j]/M;G[i][j]=qp*ap;push!(gr,qp*(1-ap));la+=Int(A[i][j]>0&&ac[i][j]==0);lr+=Int(rejected>0&&ac[i][j]==M)
        end
        K[i][i]=min(1.,esum(rej));G[i][i]=esum(gr)
    end
    public=merge(inspect(p,K,G),(proposal=Q,proposalGridCounts=[r.counts for r in rows],acceptance=A,acceptGridCounts=ac,nearBalancePairs=nb,lostProposalBins=lp,lostAcceptanceBins=la,lostRejectionBins=lr,nearProposalGridBoundaries=sum(r.near for r in rows),nearAcceptanceGridBoundaries=ng))
    rows,public
end
mh_kernel(t,q)=mh(t,q)[2]
function visits(p,states)
    v=zeros(Int,length(p));for x in states;v[x+1]+=1;end
    (visits=v,unvisitedPositiveStates=[i-1 for i in eachindex(v) if p[i]>0&&v[i]==0])
end
function mh_sample(target,proposal,start,seed,steps)
    rows,r=mh(target,proposal);p=r.target;start=count(start,0,length(p)-1)+1;p[start]>0||throw(ArgumentError("start outside target support"));seed=count(seed,0,M-1);steps=count(steps,0,8192)
    states=[start-1];proposals=Int[];accepted=Bool[];acceptCount=moveCount=0
    for _=1:steps
        u=open_uniform(seed);j=choose(rows[start].edges,u.seed);v=open_uniform(u.seed);seed=v.seed;ok=seed<r.acceptGridCounts[start][j];push!(proposals,j-1);push!(accepted,ok)
        if ok;acceptCount+=1;moveCount+=Int(j!=start);start=j;end;push!(states,start-1)
    end
    merge((states=states,proposals=proposals,accepted=accepted,acceptCount=acceptCount,moveCount=moveCount,seed=seed),visits(p,states))
end
conditional(w)=any(>(0),w) ? dist(w) : nothing
function gibbs(joint)
    (joint isa AbstractVector||joint isa Tuple)&&1<=length(joint)<=8&&(joint[1] isa AbstractVector||joint[1] isa Tuple)||throw(ArgumentError("joint shape"))
    m=length(joint);n=count(length(joint[1]),1,8);m*n<=32||throw(ArgumentError("joint state count"))
    W=[weights(r,n) for r in joint];p=dist(vcat(W...)).p;rows=conditional.(W);cols=[conditional([r[j] for r in W]) for j=1:n]
    K=[zeros(m*n) for _=1:m*n];G=[zeros(m*n) for _=1:m*n];lost=near=0
    for d in [rows;cols]
        if d!==nothing;near+=d.near;lost+=sum(v>0&&c==0 for (v,c) in zip(d.p,d.counts));end
    end
    for i=1:m,j=1:n
        a=(i-1)*n+j
        if p[a]==0;K[a][a]=G[a][a]=1.;continue;end
        for u=1:m;K[a][(u-1)*n+j]+=.5*cols[j].p[u];G[a][(u-1)*n+j]+=.5*cols[j].counts[u]/M;end
        for v=1:n;K[a][(i-1)*n+v]+=.5*rows[i].p[v];G[a][(i-1)*n+v]+=.5*rows[i].counts[v]/M;end
    end
    public=merge(inspect(p,K,G),(shape=[m,n],conditionalY=[r===nothing ? nothing : r.p for r in rows],conditionalX=[r===nothing ? nothing : r.p for r in cols],conditionalYGridCounts=[r===nothing ? nothing : r.counts for r in rows],conditionalXGridCounts=[r===nothing ? nothing : r.counts for r in cols],lostConditionalBins=lost,nearConditionalGridBoundaries=near))
    rows,cols,public
end
gibbs_kernel(joint)=gibbs(joint)[3]
function gibbs_sample(joint,start,seed,steps)
    rows,cols,r=gibbs(joint);p=r.target;n=r.shape[2];start=count(start,0,length(p)-1);p[start+1]>0||throw(ArgumentError("start outside target support"))
    seed=count(seed,0,M-1);steps=count(steps,0,8192);states=[start];updates=Int[];moveCount=0
    for _=1:steps
        i,j=divrem(start,n);u=open_uniform(seed);v=open_uniform(u.seed);seed=v.seed
        if u.seed<M÷2;push!(updates,0);i=choose(cols[j+1].edges,seed)-1
        else;push!(updates,1);j=choose(rows[i+1].edges,seed)-1;end
        next=i*n+j;moveCount+=Int(next!=start);start=next;push!(states,start)
    end
    merge((states=states,coordinates=[collect(divrem(a,n)) for a in states],updates=updates,moveCount=moveCount,seed=seed),visits(p,states))
end
function rejection(target,proposal)
    w=weights(target);p=dist(w).p;q=dist(weights(proposal,length(w)));any(v>0&&q.p[i]==0 for (i,v) in enumerate(p))&&throw(ArgumentError("proposal lacks target support"))
    ratios=[v==0 ? 0. : v/q.p[i] for (i,v) in enumerate(p)];envelope=maximum(ratios);a=ratios./envelope;ac=threshold.(a);grid=esum((q.counts./M).*(ac./M));lost=sum(v>0&&(q.counts[i]==0||ac[i]==0) for (i,v) in enumerate(p))
    q,(target=p,proposal=q.p,proposalGridCounts=q.counts,envelope=envelope,idealAcceptance=1/envelope,acceptance=a,acceptGridCounts=ac,gridAcceptance=grid,lostTargetBins=lost,nearProposalGridBoundaries=q.near,nearAcceptanceGridBoundaries=sum(neargrid(v) for v in a))
end
rejection_reference(t,q)=rejection(t,q)[2]
function rejection_samples(target,proposal,seed,n,budget)
    q,r=rejection(target,proposal);seed=count(seed,0,M-1);initial=seed;n=count(n,0,8192);budget=count(budget,0,8192);attempts=0;values=Int[]
    while length(values)<n&&attempts<budget
        u=open_uniform(seed);j=choose(q.edges,u.seed);v=open_uniform(u.seed);seed=v.seed;attempts+=1;seed<r.acceptGridCounts[j]&&push!(values,j-1)
    end
    complete=length(values)==n;(complete=complete,values=complete ? values : Int[],seed=complete ? seed : initial,attempts=attempts,acceptedBeforeExhaustion=length(values))
end
function ints(a,n,hi)
    (a isa AbstractVector||a isa Tuple)&&length(a)==n||throw(ArgumentError("integer shape"));[count(x,0,hi) for x in a]
end
function exact_kernel_certificate(target,kernel,denominator)
    (target isa AbstractVector||target isa Tuple)||throw(ArgumentError("target shape"))
    n=count(length(target),1,32);p=ints(target,n,2^20);d=count(denominator,1,2^24)
    any(>(0),p)&&(kernel isa AbstractVector||kernel isa Tuple)&&length(kernel)==n||throw(ArgumentError("certificate shape"))
    K=[ints(r,n,d) for r in kernel];all(r->sum(r)==d,K)||throw(ArgumentError("exact row sum"));b=v=0
    for i=1:n
        q=0
        for j=1:n;b=max(b,abs(p[i]*K[i][j]-p[j]*K[j][i]));q+=p[j]*K[j][i];end
        v=max(v,abs(q-p[i]*d))
    end
    (detailedBalance=b==0,invariant=v==0,maxBalanceNumerator=b,maxInvarianceNumerator=v)
end
function exact_mh_acceptance(target,proposal,i,j)
    (target isa AbstractVector||target isa Tuple)||throw(ArgumentError("target shape"));n=count(length(target),1,32);w=ints(target,n,4096)
    (proposal isa AbstractVector||proposal isa Tuple)&&length(proposal)==n||throw(ArgumentError("proposal shape"));q=[ints(r,n,4096) for r in proposal];R=sum.(q);all(>(0),R)||throw(ArgumentError("zero proposal row"))
    i=count(i,0,n-1)+1;j=count(j,0,n-1)+1;w[i]>0||throw(ArgumentError("start outside target support"));(q[i][j]==0||w[j]==0)&&return [0,1]
    num=w[j]*q[j][i]*R[i];den=w[i]*q[i][j]*R[j];num>=den&&return [1,1];g=gcd(num,den);[num÷g,den÷g]
end
function mcmc_diagnostics(values,burnIn,maxLag,thin=1)
    (values isa AbstractVector||values isa Tuple)||throw(ArgumentError("values shape"));N=count(length(values),2,8193);a=Float64[realnum(v,-1e6,1e6) for v in values];any(v->0<abs(v)<2.0^-200,a)&&throw(ArgumentError("observable magnitude below resolution domain"))
    burnIn=count(burnIn,0,N-2);thin=count(thin,1,N);x=a[burnIn+1:thin:end];n=count(length(x),2,8193);maxLag=count(maxLag,0,min(256,n-1));off=x.-x[1];scale=maximum(abs,off)
    scale==0&&return (burnIn=burnIn,thin=thin,count=n,mean=x[1],variance=0.,autocorrelation=fill(nothing,maxLag+1),tau=nothing,ess=nothing,usedLags=0,windowExhausted=false,negativeCorrelation=false,constant=true)
    u=off./scale;mu=esum(u)/n;c=u.-mu;den=esum(c.^2);rho=[1.]
    for lag=1:maxLag;push!(rho,esum(c[1:n-lag].*c[lag+1:n])/den);end
    tau=1.;used=0;exhausted=true
    for lag=1:2:maxLag-1
        pair=rho[lag+1]+rho[lag+2]
        if pair<=0;exhausted=false;break;end
        tau+=2*pair;used=lag+1
    end
    (burnIn=burnIn,thin=thin,count=n,mean=scale<=abs(x[1])/2 ? x[1]+esum(off)/n : esum(x)/n,variance=scale*scale*den/(n-1),autocorrelation=rho,tau=maxLag<2 ? nothing : tau,ess=maxLag<2 ? nothing : n/tau,usedLags=used,windowExhausted=exhausted,negativeCorrelation=any(<(0),rho),constant=false)
end
end
