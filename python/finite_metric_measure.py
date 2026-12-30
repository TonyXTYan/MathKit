"""Bounded exact finite metric/atomic measure examples; matches JS integer contract."""
CAP=1_000_000
def _integer(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi:raise ValueError('Integer outside finite reference domain')
    return x
def _vec(x,n,lo,hi):
    if not isinstance(x,(list,tuple)) or len(x)!=n:raise ValueError('Invalid finite array shape')
    return [_integer(v,lo,hi) for v in x]
def _metric(n,dist):
    _integer(n,1,64);return _vec(dist,n*n,0,CAP)
def _failure(n,d):
    for i in range(n):
        if d[i*n+i]!=0:return [1,i,i,-1]
    for i in range(n):
        for j in range(i+1,n):
            if d[i*n+j]==0 or d[j*n+i]==0:return [2,i,j,-1]
            if d[i*n+j]!=d[j*n+i]:return [3,i,j,-1]
    for i in range(n):
        for j in range(n):
            for k in range(n):
                if d[i*n+k]>d[i*n+j]+d[j*n+k]:return [4,i,j,k]
    return [0,-1,-1,-1]
def finite_metric_check(n,dist):
    return _failure(n,_metric(n,dist))
def _checked_metric(n,dist):
    d=_metric(n,dist)
    if _failure(n,d)[0]:raise ValueError('Distance matrix violates metric axioms')
    return d
def _ratio(num,den,positive=False):
    _integer(num,1 if positive else 0,CAP);_integer(den,1,CAP)
def finite_metric_ball(n,dist,center,num,den,closed):
    d=_checked_metric(n,dist);_integer(center,0,n-1);_ratio(num,den)
    if type(closed) is not bool:raise ValueError('Expected open/closed selection')
    return [j for j in range(n) if (den*d[center*n+j]<=num if closed else den*d[center*n+j]<num)]
def finite_metric_contraction(n,dist,mapping,start,num,den):
    d=_checked_metric(n,dist);f=_vec(mapping,n,0,n-1);_integer(start,0,n-1);_ratio(num,den)
    if num>=den:raise ValueError('Expected strict contraction')
    for i in range(n):
        for j in range(n):
            if den*d[f[i]*n+f[j]]>num*d[i*n+j]:
                return dict(valid=False,witness=[i,j],fixed=None,orbit=[],distances=[])
    orbit=[start];x=start
    for _ in range(d[start*n+f[start]]+1):
        nxt=f[x]
        if nxt==x:return dict(valid=True,witness=[],fixed=x,orbit=orbit,distances=[d[j*n+x] for j in orbit])
        orbit.append(nxt);x=nxt
    raise RuntimeError('Internal contraction certificate failure')
def finite_metric_cauchy_tail(n,dist,sequence,num,den):
    d=_checked_metric(n,dist);_ratio(num,den,True)
    if not isinstance(sequence,(list,tuple)):raise ValueError('Invalid sequence')
    m=_integer(len(sequence),1,128);seq=_vec(sequence,m,0,n-1);diameters=[0]*m;first=m
    for i in reversed(range(m)):
        v=diameters[i+1] if i+1<m else 0
        for j in range(i+1,m):v=max(v,d[seq[i]*n+seq[j]])
        diameters[i]=v
        if den*v<num:first=i
    return dict(first=first,diameters=diameters)
def _weights(w,cap=CAP,maxn=64):
    if not isinstance(w,(list,tuple)):raise ValueError('Invalid atom weights')
    return _vec(w,_integer(len(w),1,maxn),0,cap)
def _indices(s,n):
    if not isinstance(s,(list,tuple)) or len(s)>n:raise ValueError('Invalid subset')
    a=_vec(s,len(s),0,n-1)
    if len(set(a))!=len(a):raise ValueError('Repeated atom in subset')
    return a
def finite_atomic_measure(w,subset):
    a=_weights(w);s=_indices(subset,len(a))
    return sum(a[j] for j in s)
def finite_atomic_integral(w,values,subset):
    a=_weights(w);v=_vec(values,len(a),-CAP,CAP);s=_indices(subset,len(a))
    mass=integral=l1=0;levels={}
    for j in s:
        mass+=a[j];integral+=a[j]*v[j];l1+=a[j]*abs(v[j])
        level=levels.setdefault(v[j],dict(value=v[j],mass=0,indices=[]))
        level['mass']+=a[j];level['indices'].append(j)
    return dict(mass=mass,integral=integral,l1=l1,levels=[dict(value=k,mass=l['mass'],indices=sorted(l['indices'])) for k,l in sorted(levels.items())])
def finite_atomic_deviation(w,reference,sample,num,den):
    a=_weights(w);r=_vec(reference,len(a),-CAP,CAP);v=_vec(sample,len(a),-CAP,CAP);_ratio(num,den,True)
    badMass=l1=essentialMax=pointwiseMax=0;bad=[]
    for j,weight in enumerate(a):
        diff=abs(v[j]-r[j])
        if den*diff>=num:badMass+=weight;bad.append(j)
        l1+=weight*diff;pointwiseMax=max(pointwiseMax,diff)
        if weight>0:essentialMax=max(essentialMax,diff)
    return dict(badMass=badMass,l1=l1,essentialMax=essentialMax,pointwiseMax=pointwiseMax,bad=bad)
def finite_observed_tail_below(values,threshold):
    if not isinstance(values,(list,tuple)):raise ValueError('Invalid sequence')
    m=_integer(len(values),1,128);v=_vec(values,m,0,10**15);_integer(threshold,1,10**15+1)
    first=m
    for i in reversed(range(m)):
        if v[i]>=threshold:break
        first=i
    return first
def finite_atomic_product_integral(row_weights,col_weights,values):
    a,b=_weights(row_weights,1000,32),_weights(col_weights,1000,32);n,m=len(a),len(b)
    v=_vec(values,n*m,-CAP,CAP);rows=[0]*n;columns=[0]*m;direct=0
    for i in range(n):
        for j in range(m):
            x=v[i*m+j];direct+=a[i]*b[j]*x;rows[i]+=b[j]*x;columns[j]+=a[i]*x
    return dict(direct=direct,rowTotal=sum(a[i]*x for i,x in enumerate(rows)),colTotal=sum(b[j]*x for j,x in enumerate(columns)),rows=rows,columns=columns)
