module NetworkFlow
export max_flow_certificate,verify_max_flow_certificate
function integer(x,lo,hi)
    x isa Integer && !(x isa Bool) && lo<=x<=hi || throw(ArgumentError("bounded integer"))
    Int64(x)
end
function listing(x,lo,hi)
    (x isa AbstractVector || x isa Tuple)&&lo<=length(x)<=hi || throw(ArgumentError("shape"))
    Any[v for v in x]
end
function graph(n,edges,s,t)
    n=integer(n,2,10);s=integer(s,0,n-1);t=integer(t,0,n-1);s!=t||throw(ArgumentError("distinct source and sink"))
    e=Vector{Int64}[]
    for row in listing(edges,0,32)
        u,v,c=listing(row,3,3);u=integer(u,0,n-1);v=integer(v,0,n-1);c=integer(c,0,16)
        u!=v||throw(ArgumentError("self loops not supported"))
        push!(e,[u,v,c])
    end
    n,e,s,t
end
function checked(g,flows,sourceSide,value)
    n,e,s,t=g;value=integer(value,0,512)
    f=[integer(v,0,e[i][3]) for (i,v) in enumerate(listing(flows,length(e),length(e)))]
    cut=[integer(v,0,n-1) for v in listing(sourceSide,1,n-1)];side=Set(cut)
    length(side)==length(cut)&&s in side&&!(t in side)||return false
    bal=zeros(Int64,n);cap=0
    for (i,(u,v,c)) in enumerate(e)
        bal[u+1]+=f[i];bal[v+1]-=f[i]
        u in side&&!(v in side)&&(cap+=c)
    end
    cap==value&&all(bal[v+1]==(v==s ? value : v==t ? -value : 0) for v in 0:n-1)
end
function verify_max_flow_certificate(n,edges,s,t,f,side,value)
    try
        checked(graph(n,edges,s,t),f,side,value)
    catch err
        err isa ArgumentError || rethrow()
        false
    end
end
function bfs(g,f)
    n,e,s,t=g;seen=falses(n);parent=Vector{Union{Nothing,Tuple{Int64,Int64,Int64}}}(nothing,n);queue=[s];seen[s+1]=true;h=1
    while h<=length(queue)
        u=queue[h];h+=1
        for (i,(a,b,c)) in enumerate(e)
            v,dir=-1,0
            if a==u&&f[i]<c
                v,dir=b,1
            elseif b==u&&f[i]>0
                v,dir=a,-1
            end
            if v>=0&&!seen[v+1]
                seen[v+1]=true;parent[v+1]=(u,i,dir);push!(queue,v)
            end
        end
    end
    seen,parent
end
function max_flow_certificate(n,edges,s,t)
    g=graph(n,edges,s,t);n,e,s,t=g;f=zeros(Int64,length(e));value=0;aug=NamedTuple[]
    bound=sum(c for (u,v,c) in e if u==s;init=0)
    while true
        seen,parent=bfs(g,f)
        if !seen[t+1]
            side=[i-1 for i in 1:n if seen[i]]
            cut=[i-1 for (i,(u,v,c)) in enumerate(e) if seen[u+1]&&!seen[v+1]]
            cap=sum(e[i+1][3] for i in cut;init=0)
            checked(g,f,side,value)&&cap==value||error("primal/dual certificate")
            return (flows=f,value=value,sourceSide=side,cutEdges=cut,cutCapacity=cap,augmentations=aug)
        end
        v=t;delta=bound+1;path=[v];ids=Int64[];dirs=Int64[]
        while v!=s
            u,i,dir=parent[v+1];delta=min(delta,dir==1 ? e[i][3]-f[i] : f[i]);push!(path,u);push!(ids,i-1);push!(dirs,dir);v=u
        end
        reverse!(path);reverse!(ids);reverse!(dirs)
        delta>0&&value+delta<=bound&&length(aug)<bound||error("augmentation bound")
        for (i,dir) in zip(ids,dirs)
            f[i+1]+=dir*delta
        end
        value+=delta;push!(aug,(path=path,edgeIds=ids,directions=dirs,bottleneck=delta))
    end
end
end
