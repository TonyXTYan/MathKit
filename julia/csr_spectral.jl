module CsrSpectral
export canonical_csr,csr_transpose_exact,csr_matvec_exact,csr_rayleigh_certificate,csr_power_sequence,csr_conjugate_gradient
const CAP=1000000
function int(x,lo,hi)
    x isa Integer && !(x isa Bool) && lo<=x<=hi || throw(ArgumentError("Integer outside CSR reference domain"))
    Int(x)
end
function vector(x,n,lo,hi)
    x isa AbstractVector&&length(x)==n||throw(ArgumentError("Invalid vector shape"))
    [int(v,lo,hi) for v in x]
end
function canonical_csr(a)
    all(k->hasproperty(a,k),(:rows,:cols,:rowPtr,:columns,:values))||throw(ArgumentError("Expected CSR fields"))
    rows,cols=int(a.rows,1,256),int(a.cols,1,256)
    a.values isa AbstractVector||throw(ArgumentError("Expected values"))
    nnz=int(length(a.values),0,4096);values=vector(a.values,nnz,-CAP,CAP)
    rowPtr=vector(a.rowPtr,rows+1,0,nnz);columns=vector(a.columns,nnz,0,cols-1)
    rowPtr[1]==0&&rowPtr[end]==nnz||throw(ArgumentError("Invalid CSR endpoints"))
    for i in 1:rows
        rowPtr[i]<=rowPtr[i+1]||throw(ArgumentError("CSR pointers must be monotone"))
        prev=-1
        for j in rowPtr[i]+1:rowPtr[i+1]
            columns[j]>prev&&values[j]!=0||throw(ArgumentError("CSR requires unique sorted columns and nonzero values"))
            prev=columns[j]
        end
    end
    (rows=rows,cols=cols,rowPtr=rowPtr,columns=columns,values=values)
end
function transpose_csr(m)
    ptr=zeros(Int,m.cols+1);cols=zeros(Int,length(m.values));values=similar(cols)
    for c in m.columns
        ptr[c+2]+=1
    end
    for i in 1:m.cols
        ptr[i+1]+=ptr[i]
    end
    nxt=copy(ptr)
    for i in 1:m.rows,j in m.rowPtr[i]+1:m.rowPtr[i+1]
        c=m.columns[j]+1;p=nxt[c]+1;nxt[c]+=1;cols[p]=i-1;values[p]=m.values[j]
    end
    (rows=m.cols,cols=m.rows,rowPtr=ptr,columns=cols,values=values)
end
csr_transpose_exact(a)=transpose_csr(canonical_csr(a))
matvec(m,x)=[sum((m.values[k]*x[m.columns[k]+1] for k in m.rowPtr[i]+1:m.rowPtr[i+1]),init=0) for i in 1:m.rows]
function csr_matvec_exact(a,x)
    m=canonical_csr(a);matvec(m,vector(x,m.cols,-CAP,CAP))
end
function spectral(a)
    m=canonical_csr(a);n=m.rows
    n==m.cols&&n<=32&&all(x->abs(x)<=1000,m.values)||throw(ArgumentError("Spectral domain: square n<=32, |Aij|<=1000"))
    m==transpose_csr(m)||throw(ArgumentError("Expected exactly symmetric CSR"))
    lower,upper=typemax(Int),typemin(Int)
    for i in 1:n
        diag=radius=0
        for j in m.rowPtr[i]+1:m.rowPtr[i+1]
            if m.columns[j]==i-1
                diag=m.values[j]
            else
                radius+=abs(m.values[j])
            end
        end
        lower=min(lower,diag-radius);upper=max(upper,diag+radius)
    end
    m,lower,upper
end
function rat(a,b)
    g=gcd(a,b);[a÷g,b÷g]
end
dotexact(a,b)=sum(big(x)*big(y) for (x,y) in zip(a,b))
function csr_rayleigh_certificate(a,x)
    m,lower,upper=spectral(a);v=vector(x,m.cols,-1000,1000);av=matvec(m,v);xx=dotexact(v,v)
    xx>0||throw(ArgumentError("Zero vector"))
    xv,yy=dotexact(v,av),dotexact(av,av);r=yy*xx-xv*xv
    r>=0||error("Internal Cauchy certificate failure")
    (rayleigh=rat(xv,xx),residualSquared=rat(r,xx*xx),normSquared=xx,exactEigenpair=r==0,lower=lower,upper=upper,image=av)
end
function sumterms(a)
    s=c=0.
    for v in a
        t=s+v;c+=abs(s)>=abs(v) ? (s-t)+v : (v-t)+s;s=t
    end
    s+c
end
dot(a,b)=sumterms(x*y for (x,y) in zip(a,b))
normv(a)=hypot(a...)
float_matvec(m,x)=[sumterms(m.values[k]*x[m.columns[k]+1] for k in m.rowPtr[i]+1:m.rowPtr[i+1]) for i in 1:m.rows]
function true_residual(m,b,x)
    out=Float64[]
    for i in 1:m.rows
        partials=Float64[]
        function add(v)
            j=1
            for k in eachindex(partials)
                y=partials[k]
                if abs(v)<abs(y);v,y=y,v;end
                hi=v+y;lo=y-(hi-v)
                if lo!=0;partials[j]=lo;j+=1;end
                v=hi
            end
            resize!(partials,j-1);push!(partials,v)
        end
        add(b[i])
        for k in m.rowPtr[i]+1:m.rowPtr[i+1]
            a=-Float64(m.values[k]);v=x[m.columns[k]+1]
            abs(v)<=2.0^500||return NaN
            product=a*v;add(product);add(fma(a,v,-product))
        end
        push!(out,sumterms(partials))
    end
    normv(out)
end
function inspect(m,v)
    image=float_matvec(m,v);vn=normv(v);rayleigh=dot(v,image)/dot(v,v);residual=normv(image.-rayleigh.*v)/vn
    isfinite(rayleigh)&&isfinite(residual)||throw(ArgumentError("Nonfinite iteration"))
    image,rayleigh,residual
end
function csr_power_sequence(a,initial,iterations)
    m,lower,upper=spectral(a);v0=vector(initial,m.cols,-1000,1000);iterations=int(iterations,0,128)
    vn=normv(Float64.(v0));vn>0||throw(ArgumentError("Zero initial direction"))
    v=v0./vn
    image0=matvec(m,v0);xx=dotexact(v0,v0);xy=dotexact(v0,image0);yy=dotexact(image0,image0)
    trace=[(rayleigh=Float64(xy)/Float64(xx),residual=sqrt(Float64(yy*xx-xy*xy)/Float64(xx*xx)))]
    w0=normv(Float64.(image0))
    if w0==0||iterations==0
        return (status=w0==0 ? "zero-image" : "iterations",iterations=0,vector=v,trace=trace,lower=lower,upper=upper)
    end
    v=image0./w0
    for k in 1:iterations
        image,rayleigh,residual=inspect(m,v);w=normv(image);push!(trace,(rayleigh=rayleigh,residual=residual))
        ambiguous=w<=64*eps(Float64)*max(abs(lower),abs(upper))
        if ambiguous||k==iterations
            return (status=ambiguous ? "unresolved-image" : "iterations",iterations=k,vector=v,trace=trace,lower=lower,upper=upper)
        end
        v=image./w
    end
    error("Internal power failure")
end
function csr_conjugate_gradient(a,rhs,iterations,tolerance)
    m,lower,upper=spectral(a);b=Float64.(vector(rhs,m.cols,-CAP,CAP));iterations=int(iterations,0,128)
    lower>0||throw(ArgumentError("CG requires positive Gershgorin lower bound"))
    tolerance isa Real && !(tolerance isa Bool) && 1e-12<=tolerance<=1||throw(ArgumentError("Invalid relative tolerance"))
    tol64=Float64(tolerance)
    tolerance=tol64>tolerance ? prevfloat(tol64) : tol64
    x=zeros(m.cols);r=copy(b);p=copy(r);rr=dot(r,r);bnorm=normv(b);trace=[(residual=bnorm,errorBound=bnorm/lower)]
    done(status)=(status=status,iterations=length(trace)-1,solution=x,trace=trace,lower=lower,upper=upper)
    (bnorm==0||tolerance==1)&&return done("converged")
    for _ in 1:iterations
        ap=float_matvec(m,p);den=dot(p,ap)
        den>0&&rr>0&&isfinite(den)&&isfinite(rr)||return done("breakdown")
        alpha=rr/den;next_x=x.+alpha.*p;rn=r.-alpha.*ap
        all(isfinite,next_x)&&all(isfinite,rn)||return done("breakdown")
        true_r=true_residual(m,b,next_x);isfinite(true_r)||return done("breakdown")
        x=next_x;push!(trace,(residual=true_r,errorBound=true_r/lower))
        true_r<=tolerance*bnorm*(1-16*eps(Float64))&&return done("converged")
        rrn=dot(rn,rn)
        rrn>0&&isfinite(rrn)||return done("breakdown")
        beta=rrn/rr;p=rn.+beta.*p;r=rn;rr=rrn
        all(isfinite,p)||return done("breakdown")
    end
    done("iterations")
end
end
