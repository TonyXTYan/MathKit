"""Bounded exact nonnegative directed shortest paths, checked certificates."""
MAX_N, MAX_E, MAX_W=32,256,1000000
MAX_D=(MAX_N-1)*MAX_W
def _int(x,lo,hi):
    if type(x) is not int or not lo<=x<=hi: raise ValueError("bounded integer")
    return x
def _list(x,lo,hi):
    if not isinstance(x,(list,tuple)) or not lo<=len(x)<=hi: raise ValueError("bounded shape")
    return list(x)
def _graph(n,edges,source):
    n=_int(n,1,MAX_N);source=_int(source,0,n-1)
    e=[tuple(_int(x,0,MAX_W if i==2 else n-1) for i,x in enumerate(_list(row,3,3))) for row in _list(edges,0,MAX_E)]
    return n,e,source
def _verified(g,distances,parents):
    n,e,s=g
    d=[None if x is None else _int(x,0,MAX_D) for x in _list(distances,n,n)]
    p=[None if x is None else _int(x,0,len(e)-1) for x in _list(parents,n,n)]
    if d[s]!=0 or p[s] is not None:return False
    for u,v,w in e:
        if d[u] is not None and (d[v] is None or d[v]>d[u]+w):return False
    for v in range(n):
        if d[v] is None:
            if p[v] is not None:return False
            continue
        if v==s:continue
        cur=v
        for _ in range(n):
            if cur==s:break
            if p[cur] is None:return False
            u,to,w=e[p[cur]]
            if to!=cur or d[u] is None or d[cur]!=d[u]+w:return False
            cur=u
        if cur!=s:return False
    return True
def verify_shortest_path_certificate(n,edges,source,distances,parents):
    try:return _verified(_graph(n,edges,source),distances,parents)
    except ValueError:return False
def shortest_path_certificate(n,edges,source):
    g=_graph(n,edges,source);n,e,s=g
    d=[None]*n;p=[None]*n;settled=[False]*n;order=[];d[s]=0
    for _ in range(n):
        u=min((i for i in range(n) if not settled[i] and d[i] is not None),key=lambda i:(d[i],i),default=None)
        if u is None:break
        settled[u]=True;order.append(u)
        for i,(a,v,w) in enumerate(e):
            if a!=u or settled[v]:continue
            c=d[u]+w
            if d[v] is None or c<d[v]:d[v]=c;p[v]=i
    if not _verified(g,d,p):raise ArithmeticError("internal shortest-path certificate failure")
    paths=[]
    for v,x in enumerate(d):
        if x is None:paths.append(None);continue
        vertices=[v];edge_ids=[]
        while v!=s:
            i=p[v];edge_ids.append(i);v=e[i][0];vertices.append(v)
        paths.append({"vertices":vertices[::-1],"edgeIds":edge_ids[::-1]})
    return {"distances":d,"parents":p,"settledOrder":order,"paths":paths}
