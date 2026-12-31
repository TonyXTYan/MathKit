"""Bounded exact integer Smith reduction and integral chain homology."""
CAP=2**20
FUEL=512
def _integer(x,a,b):
    if type(x) is not int or not a<=x<=b:raise ValueError("bounded integer")
    return x
def _dim(x):return _integer(x,0,5)
def _matrix(r,c,data):return dict(rows=r,cols=c,data=list(data))
def _input(r,c,data):
    r,c=_dim(r),_dim(c)
    if not isinstance(data,(list,tuple)) or len(data)!=r*c:raise ValueError("flat row-major shape")
    return _matrix(r,c,[_integer(x,-32,32) for x in data])
def _get(a,i,j):return a['data'][i*a['cols']+j]
def _set(a,i,j,x):a['data'][i*a['cols']+j]=x
def _copy(a):return _matrix(a['rows'],a['cols'],a['data'])
def _eye(n):return _matrix(n,n,(int(i==j) for i in range(n) for j in range(n)))
def _bound(a):
    if any(abs(x)>CAP for x in a['data']):raise ValueError("Smith intermediate cap exceeded")
    return a
def _mm(a,b):
    if a['cols']!=b['rows']:raise ArithmeticError("matrix shape invariant")
    return _matrix(a['rows'],b['cols'],(sum(_get(a,i,k)*_get(b,k,j) for k in range(a['cols'])) for i in range(a['rows']) for j in range(b['cols'])))
def _rs(a,i,j):
    for k in range(a['cols']):
        x,y=_get(a,i,k),_get(a,j,k);_set(a,i,k,y);_set(a,j,k,x)
def _cs(a,i,j):
    for k in range(a['rows']):
        x,y=_get(a,k,i),_get(a,k,j);_set(a,k,i,y);_set(a,k,j,x)
def _ra(a,i,j,q):
    for k in range(a['cols']):_set(a,i,k,_get(a,i,k)+q*_get(a,j,k))
def _ca(a,i,j,q):
    for k in range(a['rows']):_set(a,k,i,_get(a,k,i)+q*_get(a,k,j))
def _rn(a,i):
    for k in range(a['cols']):_set(a,i,k,-_get(a,i,k))
def _cn(a,j):
    for k in range(a['rows']):_set(a,k,j,-_get(a,k,j))
def _trunc(a,b):return (abs(a)//abs(b))*(-1 if (a<0)!=(b<0) else 1)
def _smith(original):
    _bound(original);a=_copy(original);u=_eye(a['rows']);ui=_eye(a['rows']);v=_eye(a['cols']);vi=_eye(a['cols']);ops=[]
    def record(kind,target,source,multiple,*ms):
        if len(ops)>=FUEL:raise ValueError("Smith operation fuel exceeded")
        for m in ms:_bound(m)
        ops.append(dict(kind=kind,target=target,source=source,multiple=multiple))
    def rs(i,j):
        if i==j:return
        _rs(a,i,j);_rs(u,i,j);_cs(ui,i,j);record('row-swap',i,j,0,a,u,ui)
    def cs(i,j):
        if i==j:return
        _cs(a,i,j);_cs(v,i,j);_rs(vi,i,j);record('column-swap',i,j,0,a,v,vi)
    def ra(i,j,q):
        if not q:return
        _ra(a,i,j,q);_ra(u,i,j,q);_ca(ui,j,i,-q);record('row-add',i,j,q,a,u,ui)
    def ca(i,j,q):
        if not q:return
        _ca(a,i,j,q);_ca(v,i,j,q);_ra(vi,j,i,-q);record('column-add',i,j,q,a,v,vi)
    def rn(i):
        _rn(a,i);_rn(u,i);_cn(ui,i);record('row-negate',i,i,-1,a,u,ui)
    limit=min(a['rows'],a['cols']);rank=0
    for k in range(limit):
        pivots=[(abs(_get(a,i,j)),i,j) for i in range(k,a['rows']) for j in range(k,a['cols']) if _get(a,i,j)]
        if not pivots:break
        _,i,j=min(pivots);rs(k,i);cs(k,j)
        while True:
            p=_get(a,k,k)
            if not p:raise ArithmeticError("zero pivot invariant")
            i=next((i for i in range(k+1,a['rows']) if _get(a,i,k)),None)
            if i is not None:
                ra(i,k,-_trunc(_get(a,i,k),p))
                if _get(a,i,k):rs(i,k)
                continue
            j=next((j for j in range(k+1,a['cols']) if _get(a,k,j)),None)
            if j is not None:
                ca(j,k,-_trunc(_get(a,k,j),p))
                if _get(a,k,j):cs(j,k)
                continue
            bad=next((r for r in range(k+1,a['rows']) if any(_get(a,r,c)%p for c in range(k+1,a['cols']))),None)
            if bad is not None:ra(k,bad,1);continue
            if p<0:rn(k)
            rank+=1;break
    diagonal=[_get(a,i,i) for i in range(limit)]
    if _mm(_mm(u,original),v)!=a or _mm(u,ui)!=_eye(a['rows']) or _mm(ui,u)!=_eye(a['rows']) or _mm(v,vi)!=_eye(a['cols']) or _mm(vi,v)!=_eye(a['cols']):raise ArithmeticError("unimodular transform certificate")
    if any(_get(a,i,j) for i in range(a['rows']) for j in range(a['cols']) if i!=j):raise ArithmeticError("non diagonal result")
    if any((x<=0 or (i>0 and x%diagonal[i-1])) if i<rank else x!=0 for i,x in enumerate(diagonal)):raise ArithmeticError("Smith divisibility certificate")
    return dict(a=a,u=u,ui=ui,v=v,vi=vi,rank=rank,diagonal=diagonal,ops=ops)
def _publish(s):
    return dict(diagonalMatrix=s['a'],diagonal=s['diagonal'],rank=s['rank'],rowTransform=s['u'],rowInverse=s['ui'],columnTransform=s['v'],columnInverse=s['vi'],operations=s['ops'],certificateValid=True)
def smith_normal_form(rows,cols,data):return _publish(_smith(_input(rows,cols,data)))
def _sub(a,r0,r1,c0,c1):return _matrix(r1-r0,c1-c0,(_get(a,i,j) for i in range(r0,r1) for j in range(c0,c1)))
def _col(a,j):return _sub(a,0,a['rows'],j,j+1)
def integral_chain_homology(p,n,q,lower_data,upper_data):
    p,n,q=_dim(p),_dim(n),_dim(q);lower=_input(p,n,lower_data);upper=_input(n,q,upper_data)
    if any(_mm(lower,upper)['data']):raise ValueError("not a chain complex")
    s=_smith(lower);r=s['rank'];k=n-r;K=_sub(s['v'],0,n,r,n);coordinates=_bound(_mm(s['vi'],upper))
    if any(_sub(coordinates,0,r,0,q)['data']):raise ArithmeticError("image outside kernel")
    C=_bound(_sub(coordinates,r,n,0,q));z=_smith(C);G=_bound(_mm(K,z['ui']))
    if any(_mm(lower,G)['data']):raise ArithmeticError("generator cycle certificate")
    relations=[]
    for j in range(z['rank']):
        order=z['diagonal'][j];generator=_col(G,j);witness=_col(z['v'],j)
        if _matrix(n,1,(x*order for x in generator['data']))!=_mm(upper,witness):raise ArithmeticError("integral torsion relation certificate")
        relations.append(dict(index=j,order=order,generator=generator['data'],witness=witness['data']))
    free=[_col(G,j)['data'] for j in range(z['rank'],k)];torsion=[v for v in relations if v['order']>1]
    return dict(lowerSmith=_publish(s),quotientSmith=_publish(z),kernelBasis=K,imageCoordinates=C,coordinateImage=coordinates,quotientGenerators=G,rankLower=r,rankUpper=z['rank'],freeRank=k-z['rank'],torsion=[v['order']for v in torsion],relations=relations,torsionGenerators=torsion,freeGenerators=free,certificateValid=True)
