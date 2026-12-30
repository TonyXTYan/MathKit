module ScaleConformal
export ising_decimation_certificate,projective_cross_ratio_certificate,two_point_weight_certificate
function integer(x,lo,hi)
    x isa Integer && !(x isa Bool) && lo<=x<=hi || throw(ArgumentError("bounded integer"))
    Int64(x)
end
function listing(x,n)
    (x isa AbstractVector || x isa Tuple)&&length(x)==n || throw(ArgumentError("shape"))
    Any[v for v in x]
end
function ising_decimation_certificate(n,d,steps)
    d=integer(d,1,8);n=integer(n,-d,d);steps=integer(steps,0,3)
    u,v,b=n,d,1;rows=Vector{Int64}[]
    for i in 0:steps
        push!(rows,[b,u,v,v+u,v-u,2*v,2*u,v,b*n^(b-1),d^(b-1)])
        i==steps && break
        diag,off,nu,nv=v+u,v-u,u*u,v*v
        diag^2+off^2==2*(nv+nu)&&2*diag*off==2*(nv-nu)||error("transfer square certificate")
        u,v,b=nu,nv,2*b
    end
    (rows=rows,fixedPoints=[[0,1,0,1],[1,1,2,1]])
end
function matrix(m)
    a=[integer(x,-4,4) for x in listing(m,4)];det=a[1]*a[4]-a[2]*a[3]
    det!=0||throw(ArgumentError("singular projective matrix"))
    a,det
end
function point(p)
    a=[integer(x,-4,4) for x in listing(p,2)]
    a!=[0,0]||throw(ArgumentError("zero homogeneous point"))
    a
end
wedge(p,q)=p[1]*q[2]-p[2]*q[1]
image(a,p)=[a[1]*p[1]+a[2]*p[2],a[3]*p[1]+a[4]*p[2]]
wedges(p)=[wedge(p[i],p[j]) for i in 1:length(p) for j in i+1:length(p)]
equal_ratio(a,b)=a[1]*b[2]==b[1]*a[2]
function projective_cross_ratio_certificate(m,points)
    a,det=matrix(m);p=[point(q) for q in listing(points,4)];w=wedges(p)
    all(!iszero,w)||throw(ArgumentError("distinct projective points required"))
    transformed=[image(a,q) for q in p];z=wedges(transformed)
    all(z[i]==det*w[i] for i in eachindex(w))||error("wedge certificate")
    ratio=[w[2]*w[5],w[3]*w[4]];tr=[z[2]*z[5],z[3]*z[4]]
    equal_ratio(ratio,tr)||error("cross ratio certificate")
    (determinant=det,transformed=transformed,wedgeProducts=w,transformedWedges=z,ratio=ratio,transformedRatio=tr)
end
function two_point_weight_certificate(m,p,q)
    a,det=matrix(m);x,y=point(p),point(q);w=wedge(x,y);u,v=image(a,x),image(a,y);z=wedge(u,v)
    all(!iszero,(w,x[2],y[2],u[2],v[2]))||throw(ArgumentError("distinct finite input and output chart points required"))
    z==det*w||error("wedge certificate")
    corr=[(x[2]*y[2])^2,w*w];tc=[(u[2]*v[2])^2,z*z];dx=[det*x[2]^2,u[2]^2];dy=[det*y[2]^2,v[2]^2]
    weighted=[tc[1]*dx[1]*dy[1],tc[2]*dx[2]*dy[2]]
    equal_ratio(corr,weighted)||error("weight covariance certificate")
    (determinant=det,transformed=[u,v],correlator=corr,transformedCorrelator=tc,derivatives=[dx,dy],weighted=weighted)
end
end
