module RandomMatrices
export ensemble_normals, ensemble_matrix, spectral_histogram, ensemble_spectrum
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
    z isa Union{AbstractVector,Tuple} && length(z)==count && all(x->x isa Union{Integer,AbstractFloat} && !(x isa Bool) && isfinite(x) && -1e6<=x<=1e6 && (x==0 || abs(Float64(x))>=1e-100),z) || throw(ArgumentError("bad normal variates"))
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
function jacobi(A)
    n=size(A,1); scale=maximum(abs,A)
    scale==0 && return zeros(n)
    a=A./scale
    for sweep in 0:80
        off=0.
        for i in 1:n, j in i+1:n
            off=max(off,abs(a[i,j]))
        end
        off<=2e-15 && return sort([a[i,i]*scale for i in 1:n])
        sweep==80 && break
        for i in 1:n, j in i+1:n
            b=a[i,j]; abs(b)<=2e-15 && continue
            d=a[j,j]-a[i,i]; t=2*b/(d+(d<0 ? -1 : 1)*hypot(d,2*b)); c=1/sqrt(1+t*t); s=t*c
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
end
