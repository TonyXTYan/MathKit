module SU2GaugeTransport
export su2_multiply,su2_inverse,su2_transport,su2_gauge_certificate,su2_cocycle
const CAP=Int128(2)^26
bounded(x,a,b)=x isa Integer && !(x isa Bool) && a<=x<=b ? Int128(x) : throw(ArgumentError("bounded integer"))
function canonical(q)
    g=foldl(gcd,q;init=Int128(0));iszero(g)&&throw(ArgumentError("zero homogeneous tuple"))
    r=ntuple(i->q[i]÷g,5)
    r[5]>0 && all(x->abs(x)<=CAP,r) || throw(ArgumentError("quaternion primitive cap"))
    sum(x*x for x in r[1:4])==r[5]^2 || throw(ArgumentError("not a unit quaternion"))
    r
end
function quat(q)
    (q isa Tuple || q isa AbstractVector) && length(q)==5 || throw(ArgumentError("five integers"))
    canonical(ntuple(i->bounded(q[i],i==5 ? 1 : -CAP,CAP),5))
end
function mul(p,q)
    a,b,c,d,s=p;e,f,g,h,t=q
    canonical((a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e,s*t))
end
invq(q)=(q[1],-q[2],-q[3],-q[4],q[5])
function traceq(q)
    a,b=2q[1],q[5];g=gcd(a,b);(a÷g,b÷g)
end
su2_multiply(p,q)=mul(quat(p),quat(q))
su2_inverse(p)=invq(quat(p))
vertex(x)=Int(bounded(x,0,15))
function edgeset(edges)
    (edges isa Tuple || edges isa AbstractVector) && length(edges)<=64 || throw(ArgumentError("at most 64 edges"))
    lookup=Dict{Tuple{Int,Int},NTuple{5,Int128}}();out=Tuple{Int,Int,NTuple{5,Int128}}[]
    for row in edges
        (row isa Tuple || row isa AbstractVector) && length(row)==3 || throw(ArgumentError("edge triple"))
        u,v,q=vertex(row[1]),vertex(row[2]),quat(row[3])
        u!=v && !haskey(lookup,(u,v)) || throw(ArgumentError("self/duplicate edge"))
        lookup[u,v]=q;lookup[v,u]=invq(q);push!(out,(u,v,q))
    end
    lookup,out
end
function pathvertices(p)
    (p isa Tuple || p isa AbstractVector) && 1<=length(p)<=33 || throw(ArgumentError("path length"))
    Int[vertex(v) for v in p]
end
function transport(lookup,path)
    q=(Int128(1),Int128(0),Int128(0),Int128(0),Int128(1));factors=NTuple{5,Int128}[]
    for i in 2:length(path)
        u,v=path[i-1],path[i];haskey(lookup,(u,v)) || throw(ArgumentError("missing edge"))
        a=lookup[u,v];q=mul(a,q);push!(factors,a)
    end
    closed=first(path)==last(path)
    (;transport=q,steps=length(path)-1,closed,trace=closed ? traceq(q) : nothing,factors)
end
function su2_transport(edges,path)
    lookup,_=edgeset(edges);transport(lookup,pathvertices(path))
end
function su2_gauge_certificate(edges,path,gauges)
    lookup,es=edgeset(edges);vertices=pathvertices(path)
    (gauges isa Tuple || gauges isa AbstractVector) && 1<=length(gauges)<=16 || throw(ArgumentError("site gauges"))
    gs=[quat(q) for q in gauges]
    any(v->v>=length(gs),vertices) && throw(ArgumentError("missing gauge"))
    any(e->e[1]>=length(gs)||e[2]>=length(gs),es) && throw(ArgumentError("missing gauge"))
    tes=[(u,v,mul(mul(gs[v+1],q),invq(gs[u+1]))) for (u,v,q) in es]
    original=transport(lookup,vertices);transformed=su2_transport(tes,vertices)
    expected=mul(mul(gs[last(vertices)+1],original.transport),invq(gs[first(vertices)+1]))
    covariance=expected==transformed.transport;traceInvariant=original.closed ? original.trace==transformed.trace : nothing
    covariance && traceInvariant!==false || error("exact covariance invariant")
    (;original,transformed,transformedEdges=tes,expected,covariance,traceInvariant)
end
function su2_cocycle(qab,qbc,qac)
    composed=mul(quat(qbc),quat(qab));direct=quat(qac)
    (;composed,direct,consistent=composed==direct)
end
end
