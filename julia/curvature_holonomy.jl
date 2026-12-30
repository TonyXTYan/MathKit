module CurvatureHolonomy
export warped_metric,warped_parallel_transport,gauge_holonomy
function integer(x,lo,hi)
    x isa Integer && !(x isa Bool) && lo<=x<=hi || throw(ArgumentError("bounded integer"))
    Int64(x)
end
function vector(a,n,bound=16)
    a isa AbstractVector && length(a)==n || throw(ArgumentError("shape"))
    [integer(x,-bound,bound) for x in a]
end
function coordinates(path,s)
    path isa AbstractVector && 2<=length(path)<=33 || throw(ArgumentError("path length"))
    [vector(p,2,16*s) for p in path]
end
rat(n,d=1)=begin r=n//d; denominator(r)==1 ? string(numerator(r)) : string(numerator(r),"/",denominator(r)) end
F(f,x,s)=f[1]*s*s+f[2]*x*s+f[3]*x*x
D(f,x,s)=f[2]*s+2*f[3]*x
function positive(f,xs,s)
    a,b=extrema(xs);F(f,a,s)>0 && F(f,b,s)>0 || throw(ArgumentError("warp not positive"))
    c0,c1,c2=f
    if c2>0 && 2*c2*a<=-c1*s<=2*c2*b && 4*c2*c0-c1*c1<=0
        throw(ArgumentError("warp nonpositive inside path x interval"))
    end
end
function warped_metric(coefficients,numerator,scale)
    s=integer(scale,1,16);x=integer(numerator,-16*s,16*s);f=vector(coefficients,3);positive(f,[x],s)
    w=F(f,x,s);d=D(f,x,s);e=2*f[3];ss=s*s;qq=ss*ss
    cross=rat(d*s,w);yy=rat(-w*d,s*ss);K=rat(-e*ss,w);R=rat(-e*w,ss)
    (;warp=rat(w,ss),warpPrime=rat(d,s),warpSecond=rat(e),metric=["1","0","0",rat(w*w,qq)],inverseMetric=["1","0","0",rat(qq,w*w)],
    christoffel=["0","0","0",yy,"0",cross,cross,"0"],riemannXYXY=R,ricci=[K,"0","0",R],gaussian=K,scalar=rat(-2*e*ss,w),
    metricYYDerivative=rat(2*w*d,s*ss),metricYYConnectionTerm=rat(2*w*d,s*ss))
end
function details(points)
    edges=collect(zip(points[1:end-1],points[2:end]));closed=first(points)==last(points)
    closed,edges,sum(p[1]*q[2]-p[2]*q[1] for (p,q) in edges)
end
function warped_parallel_transport(coefficients,path,scale)
    s=integer(scale,1,16);points=coordinates(path,s);f=vector(coefficients,3);positive(f,first.(points),s)
    closed,edges,area2=details(points);den=2*s*s
    phases=[-(D(f,p[1],s)+D(f,q[1],s))*(q[2]-p[2]) for (p,q) in edges]
    (;closed,edgeAngles=rat.(phases,den),angle=rat(sum(phases),den),signedArea=closed ? rat(area2,den) : nothing,curvatureFlux=closed ? rat(-2*f[3]*area2,den) : nothing)
end
function edge_phase(a,p,q,s)
    u,v=p+q
    (2*a[1]*s+a[2]*u+a[3]*v)*(q[1]-p[1])+(2*a[4]*s+a[5]*u+a[6]*v)*(q[2]-p[2])
end
function chi(g,p,s)
    x,y=p
    g[1]*s*s+g[2]*x*s+g[3]*y*s+g[4]*x*x+g[5]*x*y+g[6]*y*y
end
function gauge_holonomy(connection,gauge,path,scale)
    s=integer(scale,1,16);points=coordinates(path,s);a=vector(connection,6);g=vector(gauge,6)
    b=a+[g[2],2*g[4],g[5],g[3],g[5],2*g[6]];den=2*s*s
    closed,edges,area2=details(points);p=[edge_phase(a,x,y,s) for (x,y) in edges];q=[edge_phase(b,x,y,s) for (x,y) in edges]
    c=a[5]-a[3];d=b[5]-b[3]
    (;closed,connectionAfter=rat.(b),edgePhases=rat.(p,den),gaugedEdgePhases=rat.(q,den),phase=rat(sum(p),den),gaugedPhase=rat(sum(q),den),
    gaugeEndpointDifference=rat(chi(g,last(points),s)-chi(g,first(points),s),s*s),curvature=rat(c),gaugedCurvature=rat(d),
    signedArea=closed ? rat(area2,den) : nothing,curvatureFlux=closed ? rat(c*area2,den) : nothing)
end
end
