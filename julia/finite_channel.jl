module FiniteChannel
include("information_tail.jl")
using .InformationTail: finite_information_metrics
export finite_channel_information,binary_channel_capacity_grid,secded_encode,secded_decode
function count(x,lo,hi)
    x isa Integer&&!(x isa Bool)&&lo<=x<=hi||throw(ArgumentError("bounded integer domain"));Int(x)
end
function weights(x,n=nothing)
    (x isa AbstractVector||x isa Tuple)&&1<=length(x)<=8&&(n===nothing||n==length(x))||throw(ArgumentError("weight shape"))
    Int[count(v,0,1000) for v in x]
end
function channel(W)
    (W isa AbstractVector||W isa Tuple)&&1<=length(W)<=8||throw(ArgumentError("channel shape"))
    rows=[weights(r) for r in W];n=length(rows[1]);D=sum(rows[1])
    1<=D<=1000&&all(r->length(r)==n&&sum(r)==D,rows)||throw(ArgumentError("common channel row total 1..1000"))
    (rows=rows,n=n,D=D)
end
function ksum(xs)
    s=c=0.
    for x in xs;y=x-c;t=s+y;c=(t-s)-y;s=t;end
    s
end
function evaluate(w,C)
    p=weights(w,length(C.rows));P=count(sum(p),1,1000);D=C.D
    joint=[p[i].*C.rows[i] for i in eachindex(p)];out=[sum(r[j] for r in joint) for j=1:C.n]
    info=[finite_information_metrics(r,out) for r in C.rows];h=ksum(p[i]*info[i].entropy/P for i in eachindex(p));ds=[r.klDivergence for r in info]
    mi=ksum(p[i]*ds[i]/P for i in eachindex(p) if p[i]>0);raw=any(isnothing,ds) ? nothing : maximum(ds);cross=raw!==nothing&&raw<mi;upper=raw===nothing ? nothing : max(mi,raw)
    (priorTicks=p,priorTotal=P,channelTotal=D,jointTicks=joint,jointTotal=P*D,outputTicks=out,inputEntropy=finite_information_metrics(p,p).entropy,outputEntropy=finite_information_metrics(out,out).entropy,conditionalEntropy=h,mutualInformation=mi,rowDivergences=ds,lowerBound=mi,upperBound=upper,dualGap=upper===nothing ? nothing : upper-mi,roundoffCrossing=cross)
end
finite_channel_information(p,w)=evaluate(p,channel(w))
function binary_channel_capacity_grid(w,grid=1000)
    C=channel(w);length(C.rows)==2||throw(ArgumentError("binary input required"));grid=count(grid,2,1000)
    lower=-1.;upper=Inf;lp=up=nothing;cross=false
    for k in 0:grid
        p=[grid-k,k];r=evaluate(p,C)
        if r.lowerBound>lower;lower=r.lowerBound;lp=p;end
        if r.upperBound!==nothing&&r.upperBound<upper;upper=r.upperBound;up=p;end
        cross|=r.roundoffCrossing
    end
    cross|=upper<lower;upper=max(upper,lower)
    (grid=grid,examined=grid+1,lowerBound=lower,upperBound=upper,dualGap=upper-lower,lowerPriorTicks=lp,upperPriorTicks=up,roundoffCrossing=cross)
end
bit(w,i)=(w>>i)&1
parity(w)=sum(bit(w,i) for i=0:7)%2
function syndrome(w)
    s=0
    for i=1:7;if bit(w,i-1)==1;s=xor(s,i);end;end
    s
end
function secded_encode(data)
    d=count(data,0,15);w=sum(bit(d,i-1)<<(j-1) for (i,j) in enumerate((3,5,6,7)));s=syndrome(w)
    for j in (1,2,4);if s&j!=0;w|=1<<(j-1);end;end
    w|(parity(w)<<7)
end
function secded_decode(word)
    w=count(word,0,255);s=syndrome(w);p=parity(w)
    if s!=0&&p==0;return (status="detectedDouble",syndrome=s,overallParity=p,corrected=nothing,correctedPosition=nothing,data=nothing);end
    pos=p==1 ? (s==0 ? 8 : s) : nothing;v=pos===nothing ? w : xor(w,1<<(pos-1))
    (status=p==1 ? "correctedSingle" : "clean",syndrome=s,overallParity=p,corrected=v,correctedPosition=pos,data=sum(bit(v,j-1)<<(i-1) for (i,j) in enumerate((3,5,6,7))))
end
end
