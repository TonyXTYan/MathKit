module ShortestPath
export shortest_path_certificate,verify_shortest_path_certificate
const MAX_N=32;const MAX_E=256;const MAX_W=1000000;const MAX_D=(MAX_N-1)*MAX_W
function bounded(x,lo,hi)
    x isa Integer && !(x isa Bool) && lo<=x<=hi || throw(ArgumentError("bounded integer"))
    Int(x)
end
function shape(x,lo,hi)
    (x isa AbstractVector || x isa Tuple) && lo<=length(x)<=hi || throw(ArgumentError("bounded shape"))
    collect(x)
end
function graph(n,e,s)
    n=bounded(n,1,MAX_N);s=bounded(s,0,n-1)
    e=NTuple{3,Int}[Tuple(bounded(x,0,i==3 ? MAX_W : n-1) for (i,x) in enumerate(shape(row,3,3))) for row in shape(e,0,MAX_E)]
    n,e,s
end
function verified(g,distances,parents)
    n,e,s=g;d=[x===nothing ? nothing : bounded(x,0,MAX_D) for x in shape(distances,n,n)]
    p=[x===nothing ? nothing : bounded(x,0,length(e)-1) for x in shape(parents,n,n)]
    d[s+1]===0&&p[s+1]===nothing||return false
    for (u,v,w) in e
        d[u+1]!==nothing&&(d[v+1]===nothing||d[v+1]>d[u+1]+w)&&return false
    end
    for v in 0:n-1
        if d[v+1]===nothing
            p[v+1]===nothing||return false;continue
        end
        cur=v
        for _ in 1:n
            cur==s&&break
            p[cur+1]===nothing&&return false
            u,to,w=e[p[cur+1]+1]
            to==cur&&d[u+1]!==nothing&&d[cur+1]==d[u+1]+w||return false
            cur=u
        end
        cur==s||return false
    end
    true
end
function verify_shortest_path_certificate(n,e,s,d,p)
    try
        verified(graph(n,e,s),d,p)
    catch err
        err isa ArgumentError||rethrow()
        false
    end
end
function shortest_path_certificate(n,e,s)
    g=graph(n,e,s);n,e,s=g
    d=Union{Nothing,Int}[nothing for _ in 1:n];p=copy(d);settled=falses(n);order=Int[];d[s+1]=0
    for _ in 1:n
        u=-1
        for i in 0:n-1
            !settled[i+1]&&d[i+1]!==nothing&&(u<0||d[i+1]<d[u+1])&&(u=i)
        end
        u<0&&break
        settled[u+1]=true;push!(order,u)
        for (i,(a,v,w)) in enumerate(e)
            (a!=u||settled[v+1])&&continue
            c=d[u+1]+w
            if d[v+1]===nothing||c<d[v+1]
                d[v+1]=c;p[v+1]=i-1
            end
        end
    end
    verified(g,d,p)||error("internal shortest-path certificate failure")
    paths=Union{Nothing,NamedTuple}[]
    for v in 0:n-1
        if d[v+1]===nothing
            push!(paths,nothing);continue
        end
        vertices=[v];edgeIds=Int[]
        while v!=s
            i=p[v+1];push!(edgeIds,i);v=e[i+1][1];push!(vertices,v)
        end
        push!(paths,(vertices=reverse(vertices),edgeIds=reverse(edgeIds)))
    end
    (distances=d,parents=p,settledOrder=order,paths=paths)
end
end
