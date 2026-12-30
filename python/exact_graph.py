"""Bounded exact integer polynomial DAG, AD and interval certificates."""
LIMIT = 2**53-1

def _int(x):
    if type(x) is not int or abs(x)>LIMIT:
        raise ValueError("expected exact safe integer")
    return x

def _seq(x):
    if not isinstance(x,(tuple,list)):
        raise ValueError("expected list or tuple")
    return x

def _vector(x):
    if not 1<=len(_seq(x))<=16:
        raise ValueError("invalid variable vector")
    return [_int(v) for v in x]

def _graph(nodes,n):
    if not 1<=len(_seq(nodes))<=128:
        raise ValueError("invalid graph size")
    g=[]
    for i,row in enumerate(nodes):
        if len(_seq(row))!=3:
            raise ValueError("invalid node")
        op,a,b=map(_int,row)
        if not 0<=op<=5 or (op==0 and b!=0) or (op==1 and (not 0<=a<n or b!=0)) or (op>=2 and (not 0<=a<i or (b!=0 if op==5 else not 0<=b<i))):
            raise ValueError("invalid opcode or forward reference")
        g.append((op,a,b))
    return g

def _add(a,b): return _int(a+b)
def _sub(a,b): return _int(a-b)
def _mul(a,b): return _int(a*b)
def _neg(a): return _int(-a)
def _primal(op,a,b): return _add(a,b) if op==2 else _sub(a,b) if op==3 else _mul(a,b) if op==4 else _neg(a)

def exact_graph_forward(nodes,inputs):
    x=_vector(inputs);g=_graph(nodes,len(x));values=[];gradients=[]
    for op,a,b in g:
        if op<2:
            values.append(a if op==0 else x[a]);gradients.append([int(op==1 and a==j) for j in range(len(x))]);continue
        values.append(_primal(op,values[a],values[b]))
        gradients.append([_add(u,v) if op==2 else _sub(u,v) if op==3 else _neg(u) if op==5 else _add(_mul(u,values[b]),_mul(values[a],v)) for u,v in zip(gradients[a],gradients[b])])
    return dict(values=values,gradients=gradients,value=values[-1],gradient=gradients[-1])

def exact_graph_reverse(nodes,inputs):
    x=_vector(inputs);g=_graph(nodes,len(x));values=[]
    for op,a,b in g:
        values.append(a if op==0 else x[a] if op==1 else _primal(op,values[a],values[b]))
    adj=[0]*len(g);adj[-1]=1;grad=[0]*len(x)
    for i in range(len(g)-1,-1,-1):
        op,a,b=g[i];d=adj[i]
        if not d or op==0:continue
        if op==1:grad[a]=_add(grad[a],d)
        elif op==2:adj[a]=_add(adj[a],d);adj[b]=_add(adj[b],d)
        elif op==3:adj[a]=_add(adj[a],d);adj[b]=_sub(adj[b],d)
        elif op==4:adj[a]=_add(adj[a],_mul(d,values[b]));adj[b]=_add(adj[b],_mul(d,values[a]))
        else:adj[a]=_sub(adj[a],d)
    return dict(values=values,adjoints=adj,value=values[-1],gradient=grad)

def _box(x):
    if not 1<=len(_seq(x))<=16:raise ValueError("invalid box")
    out=[]
    for p in x:
        if len(_seq(p))!=2:raise ValueError("invalid interval")
        l,u=map(_int,p)
        if l>u:raise ValueError("reversed interval")
        out.append([l,u])
    return out

def _interval(op,a,b):
    l,u=a
    if op==5:return [_neg(u),_neg(l)]
    v,w=b
    if op==2:return [_add(l,v),_add(u,w)]
    if op==3:return [_sub(l,w),_sub(u,v)]
    p=[_mul(l,v),_mul(l,w),_mul(u,v),_mul(u,w)]
    return [min(p),max(p)]

def exact_graph_intervals(nodes,inputs):
    x=_box(inputs);g=_graph(nodes,len(x));out=[]
    for op,a,b in g:
        out.append([a,a] if op==0 else x[a][:] if op==1 else _interval(op,out[a],out[b]))
    return dict(intervals=out,interval=out[-1])

def exact_graph_root_bracket(nodes,lo,hi):
    l,u=_box([[lo,hi]])[0]
    a=exact_graph_intervals(nodes,[[l,l]])["interval"][0];b=exact_graph_intervals(nodes,[[u,u]])["interval"][0]
    L,U=exact_graph_intervals(nodes,[[l,u]])["interval"]
    return dict(endpointValues=[a,b],bracket=a==0 or b==0 or a<0<b or b<0<a,excluded=L>0 or U<0,interval=[L,U])

def exact_graph_integral_bounds(nodes,partition):
    if not 2<=len(_seq(partition))<=129:raise ValueError("invalid partition")
    p=list(map(_int,partition));lo=hi=0
    for a,b in zip(p,p[1:]):
        if b<=a:raise ValueError("partition must strictly increase")
        w=_sub(b,a);l,u=exact_graph_intervals(nodes,[[a,b]])["interval"]
        lo=_add(lo,_mul(w,l));hi=_add(hi,_mul(w,u))
    return [lo,hi]
