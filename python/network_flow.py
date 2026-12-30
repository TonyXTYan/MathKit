"""Exact bounded directed max flow and independent certificate checker."""
def integer(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi:raise ValueError("bounded integer")
    return x
def listing(x,lo,hi):
    if not isinstance(x,(list,tuple)) or not lo<=len(x)<=hi:raise ValueError("shape")
    return list(x)
def graph(n,edges,s,t):
    n=integer(n,2,10);s=integer(s,0,n-1);t=integer(t,0,n-1)
    if s==t:raise ValueError("distinct source and sink")
    e=[]
    for row in listing(edges,0,32):
        u,v,c=listing(row,3,3);u=integer(u,0,n-1);v=integer(v,0,n-1);c=integer(c,0,16)
        if u==v:raise ValueError("self loops not supported")
        e.append([u,v,c])
    return n,e,s,t
def checked(g,flows,source_side,value):
    n,e,s,t=g;value=integer(value,0,512)
    f=[integer(v,0,e[i][2]) for i,v in enumerate(listing(flows,len(e),len(e)))]
    cut=[integer(v,0,n-1) for v in listing(source_side,1,n-1)];side=set(cut)
    if len(side)!=len(cut) or s not in side or t in side:return False
    bal=[0]*n;cap=0
    for i,(u,v,c) in enumerate(e):
        bal[u]+=f[i];bal[v]-=f[i]
        if u in side and v not in side:cap+=c
    return cap==value and all(b==(value if v==s else -value if v==t else 0) for v,b in enumerate(bal))
def verify_max_flow_certificate(n,edges,s,t,flows,source_side,value):
    try:return checked(graph(n,edges,s,t),flows,source_side,value)
    except ValueError:return False
def residual_bfs(g,f):
    n,e,s,_=g;seen=[False]*n;parent=[None]*n;queue=[s];seen[s]=True
    for u in queue:
        for i,(a,b,c) in enumerate(e):
            v,dir=-1,0
            if a==u and f[i]<c:v,dir=b,1
            elif b==u and f[i]>0:v,dir=a,-1
            if v>=0 and not seen[v]:seen[v]=True;parent[v]=u,i,dir;queue.append(v)
    return seen,parent
def max_flow_certificate(n,edges,s,t):
    g=graph(n,edges,s,t);n,e,s,t=g;f=[0]*len(e);augmentations=[];value=0;bound=sum(c for u,v,c in e if u==s)
    while True:
        seen,parent=residual_bfs(g,f)
        if not seen[t]:
            source_side=[i for i,x in enumerate(seen) if x];cut_edges=[i for i,(u,v,c) in enumerate(e) if seen[u] and not seen[v]];cap=sum(e[i][2] for i in cut_edges)
            if not checked(g,f,source_side,value) or cap!=value:raise ArithmeticError("primal/dual certificate")
            return dict(flows=f,value=value,sourceSide=source_side,cutEdges=cut_edges,cutCapacity=cap,augmentations=augmentations)
        v=t;delta=bound+1;path=[v];edge_ids=[];directions=[]
        while v!=s:
            u,i,dir=parent[v];delta=min(delta,e[i][2]-f[i] if dir==1 else f[i]);path.append(u);edge_ids.append(i);directions.append(dir);v=u
        path.reverse();edge_ids.reverse();directions.reverse()
        if delta<=0 or value+delta>bound or len(augmentations)>=bound:raise ArithmeticError("augmentation bound")
        for i,dir in zip(edge_ids,directions):f[i]+=dir*delta
        value+=delta;augmentations.append(dict(path=path,edgeIds=edge_ids,directions=directions,bottleneck=delta))
