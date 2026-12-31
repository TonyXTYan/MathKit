module DelaunayVoronoi
export delaunay_voronoi
sub(a,b)=(a[1]-b[1],a[2]-b[2])
cross(a,b)=a[1]*b[2]-a[2]*b[1]
norm2(a)=a[1]^2+a[2]^2
orient(a,b,c)=cross(sub(b,a),sub(c,a))
function incircle(a,b,c,d)
    u,v,w=sub(a,d),sub(b,d),sub(c,d)
    norm2(u)*cross(v,w)-norm2(v)*cross(u,w)+norm2(w)*cross(u,v)
end
function rat(n,d)
    g=gcd(n,d);[string(div(n,g)),string(div(d,g))]
end
check(b)=b || error("internal geometry certificate failure")
bad(k,t)=(valid=false,witness=(kind=k,indices=collect(t).-1))
function delaunay_voronoi(sites)
    (sites isa AbstractVector || sites isa Tuple) && 3<=length(sites)<=12 || throw(ArgumentError("3–12 sites required"))
    p=Tuple{Int128,Int128}[]
    for s in sites
        (s isa AbstractVector || s isa Tuple) && length(s)==2 && all(x->x isa Integer && !(x isa Bool) && -100000<=x<=100000,s) || throw(ArgumentError("bounded integer coordinate pair required"))
        push!(p,(Int128(s[1]),Int128(s[2])))
    end
    n=length(p);ids=1:n
    for i in 1:n-1,j in i+1:n
        norm2(sub(p[i],p[j]))==0 && return bad("duplicate",[i,j])
    end
    for i in 1:n-2,j in i+1:n-1,k in j+1:n
        orient(p[i],p[j],p[k])==0 && return bad("collinear",[i,j,k])
    end
    for i in 1:n-3,j in i+1:n-2,k in j+1:n-1,l in k+1:n
        incircle(p[i],p[j],p[k],p[l])==0 && return bad("cocircular",[i,j,k,l])
    end
    triangles=NamedTuple[];em=Dict{Tuple{Int,Int},Vector{NTuple{3,Int}}}()
    for i in 1:n-2,j in i+1:n-1,k in j+1:n
        t=orient(p[i],p[j],p[k])>0 ? [i,j,k] : [i,k,j]
        a,b,c=p[t]
        any(q->!(q in t)&&incircle(a,b,c,p[q])>=0,ids)&&continue
        u,v=sub(b,a),sub(c,a);D=2cross(u,v)
        x=norm2(u)*v[2]-norm2(v)*u[2];y=u[1]*norm2(v)-v[1]*norm2(u)
        X,Y=D*a[1]+x,D*a[2]+y;r=x*x+y*y
        check(D>0)
        for q in ids
            gap=norm2((D*p[q][1]-X,D*p[q][2]-Y))-r
            check(q in t ? gap==0 : gap>0)
        end
        ti=length(triangles)
        push!(triangles,(sites=t.-1,center=(x=rat(X,D),y=rat(Y,D)),radiusSquared=rat(r,D*D)))
        for e in 1:3
            a,b=t[e],t[mod1(e+1,3)];push!(get!(em,minmax(a,b),NTuple{3,Int}[]),(a,b,ti))
        end
    end
    edges=NamedTuple[];dual=NamedTuple[];nxt=Dict{Int,Int}();used=Set{Int}()
    for k in sort!(collect(keys(em)))
        arr=em[k];s=collect(k).-1;union!(used,k);ts=[v[3] for v in arr]
        check(length(arr) in (1,2));push!(edges,(sites=s,triangles=ts))
        if length(arr)==2
            check(arr[1][1]==arr[2][2]&&arr[1][2]==arr[2][1])
            push!(dual,(sites=s,type="segment",vertices=ts))
        else
            a,b,t=arr[1];check(!haskey(nxt,a));nxt[a]=b
            check(all(q->q==a||q==b||orient(p[a],p[b],p[q])>0,ids))
            dx,dy=sub(p[b],p[a]);g=gcd(dx,dy)
            push!(dual,(sites=s,type="ray",vertex=t,direction=[Int(div(dy,g)),Int(div(-dx,g))]))
        end
    end
    check(length(used)==n&&length(nxt)>=3)
    hull=Int[];first=cur=minimum(keys(nxt))
    while true
        check(haskey(nxt,cur)&&!(cur in hull));push!(hull,cur);cur=nxt[cur]
        cur==first&&break
    end
    check(length(hull)==length(nxt)&&length(triangles)==2n-2-length(hull)&&length(edges)==3n-3-length(hull)&&n-length(edges)+length(triangles)==1)
    for h in 1:length(edges)-1,z in h+1:length(edges)
        a,b=edges[h].sites.+1;c,d=edges[z].sites.+1
        length(Set([a,b,c,d]))==4||continue
        check(!(orient(p[a],p[b],p[c])*orient(p[a],p[b],p[d])<0&&orient(p[c],p[d],p[a])*orient(p[c],p[d],p[b])<0))
    end
    (valid=true,triangles=triangles,edges=edges,hull=hull.-1,voronoiEdges=dual)
end
end
