"""Bounded finite channel exact ticks, numerical dual bounds, SECDED reference."""
import math
from .information_tail import finite_information_metrics

def _int(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi:raise ValueError("bounded integer domain")
    return x

def _vec(x,n=None):
    if not isinstance(x,(list,tuple)) or not 1<=len(x)<=8 or (n is not None and n!=len(x)):raise ValueError("weight shape")
    return [_int(v,0,1000) for v in x]

def _channel(W):
    if not isinstance(W,(list,tuple)) or not 1<=len(W)<=8:raise ValueError("channel shape")
    rows=[_vec(r) for r in W];n=len(rows[0]);D=sum(rows[0])
    if not 1<=D<=1000 or any(len(r)!=n or sum(r)!=D for r in rows):raise ValueError("common channel row total 1..1000")
    return rows,n,D

def _evaluate(w,C):
    rows,n,D=C;p=_vec(w,len(rows));P=sum(p)
    if not 1<=P<=1000:raise ValueError("prior total 1..1000")
    joint=[[v*x for x in rows[i]] for i,v in enumerate(p)];out=[sum(r[j] for r in joint) for j in range(n)]
    r=[finite_information_metrics(x,out) for x in rows];conditional=math.fsum(v*t["entropy"]/P for v,t in zip(p,r))
    ds=[t["klDivergence"] for t in r];mi=math.fsum(v*d/P for v,d in zip(p,ds) if v)
    raw=None if None in ds else max(ds);cross=raw is not None and raw<mi;upper=None if raw is None else max(mi,raw)
    return dict(priorTicks=p,priorTotal=P,channelTotal=D,jointTicks=joint,jointTotal=P*D,outputTicks=out,inputEntropy=finite_information_metrics(p,p)["entropy"],outputEntropy=finite_information_metrics(out,out)["entropy"],conditionalEntropy=conditional,mutualInformation=mi,rowDivergences=ds,lowerBound=mi,upperBound=upper,dualGap=None if upper is None else upper-mi,roundoffCrossing=cross)

def finite_channel_information(prior,channel_weights):return _evaluate(prior,_channel(channel_weights))

def binary_channel_capacity_grid(channel_weights,grid=1000):
    C=_channel(channel_weights);grid=_int(grid,2,1000)
    if len(C[0])!=2:raise ValueError("binary input required")
    lower=-1.;upper=math.inf;lp=up=None;cross=False
    for k in range(grid+1):
        p=[grid-k,k];r=_evaluate(p,C)
        if r["lowerBound"]>lower:lower=r["lowerBound"];lp=p
        if r["upperBound"] is not None and r["upperBound"]<upper:upper=r["upperBound"];up=p
        cross=cross or r["roundoffCrossing"]
    cross=cross or upper<lower;upper=max(lower,upper)
    return dict(grid=grid,examined=grid+1,lowerBound=lower,upperBound=upper,dualGap=upper-lower,lowerPriorTicks=lp,upperPriorTicks=up,roundoffCrossing=cross)

def _bit(w,i):return (w>>i)&1

def _parity(w):return sum(_bit(w,i) for i in range(8))%2

def _syndrome(w):
    s=0
    for i in range(1,8):
        if _bit(w,i-1):s^=i
    return s

def secded_encode(data):
    data=_int(data,0,15);w=sum(_bit(data,i)<<(p-1) for i,p in enumerate((3,5,6,7)));s=_syndrome(w)
    for p in (1,2,4):
        if s&p:w|=1<<(p-1)
    return w|(_parity(w)<<7)

def secded_decode(word):
    word=_int(word,0,255);s=_syndrome(word);p=_parity(word)
    if s and not p:return dict(status="detectedDouble",syndrome=s,overallParity=p,corrected=None,correctedPosition=None,data=None)
    pos=(s or 8) if p else None;w=word^(1<<(pos-1)) if pos else word
    return dict(status="correctedSingle" if p else "clean",syndrome=s,overallParity=p,corrected=w,correctedPosition=pos,data=sum(_bit(w,b-1)<<i for i,b in enumerate((3,5,6,7))))
