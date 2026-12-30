module RandomMatrices
export ensemble_normals, ensemble_matrix, spectral_histogram, ensemble_spectrum, real_eigen2, symmetric_eigen, spectral_projector, symmetric_resolvent
function shape(kind,n,m)
    kind in ("goe","gue","wishart") && n isa Integer && !(n isa Bool) && m isa Integer && !(m isa Bool) && 1<=n<=16 && 1<=m<=32 && (kind=="wishart" || m==n) || throw(ArgumentError("bad ensemble shape"))
    n=Int(n); m=Int(m)
    n,m,kind=="goe" ? n*(n+1)÷2 : kind=="gue" ? n*n : n*m
end
function ensemble_normals(kind,n,m,seed)
    n,m,count=shape(kind,n,m)
    seed isa Integer && !(seed isa Bool) && 0<=seed<=typemax(UInt32) || throw(ArgumentError("bad seed"))
    s=UInt32(seed); a=Float64[]
    function uniform()
        s=UInt32(1664525)*s+UInt32(1013904223)
        (Float64(s)+0.5)/4294967296.
    end
    while length(a)<count
        r=sqrt(-2*log(uniform())); p=2*pi*uniform()
        push!(a,r*cos(p)); length(a)<count && push!(a,r*sin(p))
    end
    a
end
function ensemble_matrix(kind,n,m,z)
    n,m,count=shape(kind,n,m)
    z isa Union{AbstractVector,Tuple} && length(z)==count && all(x->x isa Union{Integer,AbstractFloat} && !(x isa Bool) && isfinite(x) && -1e6<=x<=1e6 && (x==0 || abs(Float64(x))>=1e-70),z) || throw(ArgumentError("bad normal variates"))
    z=Float64[x for x in z]; re=zeros(n,n); im=zeros(n,n); p=1
    for i in 1:n, j in i:n
        if kind=="wishart"
            v=sum(z[(i-1)*m+k]*z[(j-1)*m+k]/m for k in 1:m); re[i,j]=re[j,i]=v
        else
            scale=kind=="goe" ? (i==j ? sqrt(2/n) : 1/sqrt(n)) : (i==j ? 1/sqrt(n) : 1/sqrt(2*n))
            re[i,j]=re[j,i]=z[p]*scale; p+=1
            if kind=="gue" && i!=j
                im[i,j]=z[p]*scale; im[j,i]=-im[i,j]; p+=1
            end
        end
    end
    re,im
end
function jacobi(A,vectors=false)
    n=size(A,1); scale=maximum(abs,A)
    q=[Float64(i==j) for i in 1:n,j in 1:n]
    scale==0 && return vectors ? (;values=zeros(n),vectors=q,sweeps=0) : zeros(n)
    a=A./scale
    for sweep in 0:80
        off=0.
        for i in 1:n, j in i+1:n
            off=max(off,abs(a[i,j]))
        end
        if off<=2e-15
            ids=sortperm([a[i,i] for i in 1:n]);values=[a[i,i]*scale for i in ids]
            return vectors ? (;values,vectors=q[:,ids],sweeps=sweep) : values
        end
        sweep==80 && break
        for i in 1:n, j in i+1:n
            b=a[i,j]; abs(b)<=2e-15 && continue
            d=a[j,j]-a[i,i]; t=2*b/(d+(d<0 ? -1 : 1)*hypot(d,2*b)); c=1/sqrt(1+t*t); s=t*c
            if vectors
                for k in 1:n
                    u,v=q[k,i],q[k,j];q[k,i]=c*u-s*v;q[k,j]=s*u+c*v
                end
            end
            a[i,i]-=t*b; a[j,j]+=t*b; a[i,j]=a[j,i]=0.
            for k in 1:n
                if k!=i && k!=j
                    u,v=a[k,i],a[k,j]; a[k,i]=a[i,k]=c*u-s*v; a[k,j]=a[j,k]=s*u+c*v
                end
            end
        end
    end
    throw(ArgumentError("Jacobi failed to converge"))
end
function spectral_histogram(values,edges)
    valid(a)=a isa Union{AbstractVector,Tuple} && all(x->x isa Union{Integer,AbstractFloat} && !(x isa Bool) && isfinite(x) && -floatmax(Float64)<=x<=floatmax(Float64),a)
    valid(values) && length(values)<=16 && valid(edges) && 2<=length(edges)<=129 || throw(ArgumentError("bad histogram"))
    values=Float64[x for x in values]; edges=Float64[x for x in edges]
    all(i->edges[i]<edges[i+1],1:length(edges)-1) || throw(ArgumentError("bad histogram"))
    counts=zeros(Int,length(edges)-1); below=above=0
    for x in values
        if x<edges[1]
            below+=1
        elseif x>edges[end]
            above+=1
        else
            i=1; while i<length(counts) && x>=edges[i+1]; i+=1; end
            counts[i]+=1
        end
    end
    (;counts,below,above)
end
function ensemble_spectrum(kind,n,m,z,edges)
    n,m,_=shape(kind,n,m); re,im=ensemble_matrix(kind,n,m,z)
    if kind=="gue"
        block=[re -im;im re]; v=jacobi(block); scale=maximum(abs,block)
        all(i->abs(v[i]-v[i+1])<=1e-11*scale,1:2:2*n) || throw(ArgumentError("GUE pair mismatch"))
        values=[(v[i]+v[i+1])/2 for i in 1:2:2*n]
    else
        values=jacobi(re)
    end
    moment1=sum(re[i,i]/n for i in 1:n); moment2=sum((re[i,j]^2+im[i,j]^2)/n for i in 1:n,j in 1:n)
    (;values,spacings=diff(values),moment1,moment2,spectral_histogram(values,edges)...)
end

const EPS=eps(Float64)
sp_valid(v)=v isa Union{Integer,AbstractFloat} && !(v isa Bool) && isfinite(v) && -1e100<=v<=1e100 && (v==0 || abs(Float64(v))>=1e-200)
function spectral_matrix(a,limit=32)
    a isa AbstractMatrix && 1<=size(a,1)<=limit && size(a,2)==size(a,1) && all(sp_valid,a) || throw(ArgumentError("bad spectral matrix"))
    A=Float64.(a);sc=maximum(abs,A);scale=sc==0 ? 1. : sc
    any(v->v!=0 && abs(v/scale)<1e-100,A) && throw(ArgumentError("unresolved scale"))
    A,scale
end
function real_eigen2(A)
    A,scale=spectral_matrix(A,2);size(A,1)==2 || throw(ArgumentError("expected 2x2"))
    a,b,c,d=A[1,1],A[1,2],A[2,1],A[2,2];x,y,z,w=(a,b,c,d)./scale;center=a/2+d/2;h=(a/2-d/2)/scale;m=center/scale
    exact=all(v->isinteger(v) && abs(v)<=2^24,(a,b,c,d))
    delta=exact ? ((a-d)^2+4*b*c)/4/scale/scale : h*h+y*z
    unresolved()=(;kind="unresolved",values=nothing,discriminantScaled=delta)
    if b==0 || c==0
        roots=[[min(a,d),0.],[max(a,d),0.]];kind=a!=d ? "real" : b==0 && c==0 ? "scalar" : "defective"
    elseif !exact && abs(delta)<=64*EPS*(h*h+abs(y*z))
        return unresolved()
    elseif delta==0
        roots=[[center,0.],[center,0.]];kind="defective"
    elseif delta<0
        roots=[[center,-sqrt(-delta)*scale],[center,sqrt(-delta)*scale]];kind="complex"
    else
        r=sqrt(delta);large=m+(m<0 ? -r : r);det=exact ? (a*d-b*c)/scale/scale : x*w-y*z
        !exact && abs(det)<=64*EPS*(abs(x*w)+abs(y*z)) && return unresolved()
        u=large*scale;v=det/large*scale
        u==v && return unresolved()
        roots=[[min(u,v),0.],[max(u,v),0.]];kind="real"
    end
    all(isfinite,Iterators.flatten(roots)) || return unresolved()
    (;kind,values=roots,discriminantScaled=delta)
end
function sp_dot(a,b)
    s=c=0.
    for (u,v) in zip(a,b)
        p=u*v;t=s+p;c+=abs(s)>=abs(p) ? (s-t)+p : (p-t)+s;s=t
    end
    s+c
end
sp_norm(a)=foldl(hypot,a;init=0.)
function symmetric_eigen(A)
    A,scale=spectral_matrix(A);n=size(A,1)
    A==transpose(A) || throw(ArgumentError("expected exact stored symmetry"))
    S=A./scale;e=jacobi(S,true);Q=e.vectors;ls=e.values
    residuals=[sp_norm(sp_dot(S[i,:],Q[:,j])-ls[j]*Q[i,j] for i in 1:n) for j in 1:n]
    orth=sp_norm(sp_dot(Q[:,i],Q[:,j])-Float64(i==j) for i in 1:n for j in 1:n)
    sp_norm(residuals)<=64*n*EPS && orth<=64*n*EPS || throw(ArgumentError("unresolved eigenpairs"))
    (;values=ls.*scale,vectors=Q,scale,sweeps=e.sweeps,residualsScaled=residuals,orthogonalityResidual=orth)
end
function sp_boundary(v,scale)
    sp_valid(v) || throw(ArgumentError("bad spectral boundary"));v=Float64(v);z=v/scale
    isfinite(z) && (v==0 || abs(z)>=1e-100) || throw(ArgumentError("bad spectral boundary"));z
end
function spectral_projector(A,lo,hi)
    e=symmetric_eigen(A);n=size(A,1);l=sp_boundary(lo,e.scale);h=sp_boundary(hi,e.scale);ls=e.values./e.scale;margin=64*n*EPS
    l<h && all(v->min(abs(v-l),abs(v-h))>margin,ls) || throw(ArgumentError("unresolved spectral interval"))
    ids=findall(v->l<v<h,ls);other=findall(v->!(l<v<h),ls);q=e.vectors
    gap=isempty(ids)||isempty(other) ? nothing : minimum(abs(ls[i]-ls[j]) for i in ids for j in other)
    sensitivity=gap===nothing ? 0. : (sp_norm(e.residualsScaled)+8*n*EPS)/gap
    isfinite(sensitivity) && sensitivity<=1e-6 || throw(ArgumentError("unresolved spectral subspace"))
    P=[length(ids)==n ? Float64(i==j) : sp_dot(q[i,ids],q[j,ids]) for i in 1:n,j in 1:n]
    (;projector=P,rank=length(ids),indices=ids.-1,marginScaled=margin,gapScaled=gap,sensitivity)
end
function symmetric_resolvent(A,shift)
    A,_=spectral_matrix(A);e=symmetric_eigen(A);n=size(A,1);z=sp_boundary(shift,e.scale);d=e.values./e.scale.-z;distance=minimum(abs,d)
    distance>64*n*EPS || throw(ArgumentError("unresolved spectral shift"));q=e.vectors
    R=[sp_dot(q[i,:]./d,q[j,:])/e.scale for i in 1:n,j in 1:n]
    all(isfinite,R) || throw(ArgumentError("unresolved resolvent"))
    B=[A[i,j]/e.scale-(i==j ? z : 0.) for i in 1:n,j in 1:n];C=R.*e.scale
    residual=sp_norm(sp_dot(B[i,:],C[:,j])-Float64(i==j) for i in 1:n for j in 1:n)
    isfinite(residual) && residual<=1e-8 || throw(ArgumentError("unresolved resolvent residual"))
    (;matrix=R,distanceScaled=distance,residual)
end
end
