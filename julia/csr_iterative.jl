module CsrIterative
include("csr_spectral.jl")
export canonical_real_csr,csr_matvec_real,csr_gmres,csr_stationary
const MIN=1e-100;const MAX=1e100;const NORMAL=floatmin(Float64);const EPS=eps(Float64)
function realval(x)
    x isa Real&&!(x isa Bool)&&-MAX<=x<=MAX||throw(ArgumentError("Bounded real required"))
    v=Float64(x);isfinite(v)&&(x==0||v!=0&&abs(v)>=MIN)||throw(ArgumentError("Bounded real required"));v==0 ? 0. : v
end
function count(x,l,h)
    x isa Integer&&!(x isa Bool)&&l<=x<=h||throw(ArgumentError("Bounded integer required"));Int(x)
end
function vector(x,n)
    x isa AbstractVector&&length(x)==n||throw(ArgumentError("Invalid vector shape"));Float64[realval(v) for v in x]
end
function canonical_real_csr(a)
    all(k->hasproperty(a,k),(:rows,:cols,:rowPtr,:columns,:values))&&a.values isa AbstractVector||throw(ArgumentError("Expected bounded real CSR"))
    n=count(length(a.values),0,4096);values=vector(a.values,n);any(iszero,values)&&throw(ArgumentError("Explicit zero CSR entry"))
    pat=CsrSpectral.canonical_csr((rows=a.rows,cols=a.cols,rowPtr=a.rowPtr,columns=a.columns,values=ones(Int,n)))
    (rows=pat.rows,cols=pat.cols,rowPtr=pat.rowPtr,columns=pat.columns,values=values)
end
function total(xs)
    s=c=0.
    for x in xs;t=s+x;c+=abs(s)>=abs(x) ? (s-t)+x : (x-t)+s;s=t;end;s+c
end
function pair(a,b)
    (a==0||b==0)&&return (0.,0.);p=a*b
    isfinite(p)&&abs(p)>=2.0^-900||throw(ArgumentError("Unresolved product expansion"));(p,fma(a,b,-p))
end
function acc(base,pairs)
    partials=Float64[]
    function add(v)
        j=1
        for y0 in partials
            y=y0;if abs(v)<abs(y);v,y=y,v;end
            h=v+y;l=y-(h-v);if l!=0;partials[j]=l;j+=1;end;v=h
        end
        resize!(partials,j-1);push!(partials,v)
    end
    add(base)
    for (a,b) in pairs;p,e=pair(a,b);add(p);add(e);end
    x=total(partials);isfinite(x)||throw(ArgumentError("Unresolved accumulation"));x==0 ? 0. : x
end
norm(x)=foldl(hypot,x;init=0.)
maxabs(x)=maximum(abs,x;init=0.)
dot(x,y)=acc(0.,zip(x,y))
row(m,i,x,base=0.,sign=1.,off=false)=acc(base,((sign*m.values[k],x[m.columns[k]+1]) for k=m.rowPtr[i]+1:m.rowPtr[i+1] if !off||m.columns[k]!=i-1))
matvec(m,x)=[row(m,i,x) for i=1:m.rows]
residual(m,b,x)=[row(m,i,x,b[i],-1.) for i=1:m.rows]
function csr_matvec_real(a,x)
    m=canonical_real_csr(a);matvec(m,vector(x,m.cols))
end
function scale(x)
    a=maxabs(x);a==0 ? 1. : ldexp(1.,floor(Int,log2(a)))
end
function checked(x,cap=MAX)
    isfinite(x)&&abs(x)<=cap&&(x==0||abs(x)>=NORMAL)||throw(ArgumentError("Unresolved iterate"));x
end
function divided(a,b)
    b!=0||throw(ArgumentError("Singular division"));x=a/b
    a!=0&&x==0&&throw(ArgumentError("Underflow"));checked(x)
end
function prepare(input,rhs,tolerance,max_iterations,diagonal)
    m=canonical_real_csr(input);m.rows==m.cols||throw(ArgumentError("Expected square CSR"));b=vector(rhs,m.cols);count(max_iterations,0,256)
    tolerance isa Real&&!(tolerance isa Bool)&&1e-12<=tolerance<=1&&isfinite(Float64(tolerance))||throw(ArgumentError("Tolerance must be in [1e-12,1]"));tolerance=Float64(tolerance)
    a_scale=scale(m.values);bs=scale(b);a=merge(m,(values=m.values./a_scale,));bn=b./bs;diag=zeros(m.rows);anorm=0.
    for i=1:m.rows
        s=0.;for k=m.rowPtr[i]+1:m.rowPtr[i+1];s+=abs(m.values[k]);if m.columns[k]==i-1;diag[i]=a.values[k];end;end;anorm=max(anorm,s)
    end
    diagonal&&any(d->abs(d)<1e-12,diag)&&throw(ArgumentError("Unresolved diagonal preconditioner/stationary pivot"))
    (;m,b,a,bn,bs,factor=bs/a_scale,diag,anorm,bnorm=norm(b),bnormN=norm(bn),bmax=maxabs(b),tolerance)
end
mutable struct State
    x::Vector{Float64};z::Vector{Float64};r::Vector{Float64};matvecs::Int;trace::Vector{NamedTuple}
end
function state(p)
    x=zeros(p.m.cols);first=p.bnorm==0 ? 0. : 1.
    State(copy(x),x,copy(p.b),0,NamedTuple[(residual=p.bnorm,relativeResidual=first,backwardError=first,estimatedRelativeResidual=first,cycle=0,inner=0)])
end
function commit(s,p,candidate,estimated,cycle,inner)
    nx=Float64[]
    for v in candidate
        checked(v);w=v*p.factor;v!=0&&w==0&&throw(ArgumentError("Underflow physical iterate"));push!(nx,checked(w,1e200))
    end
    s.matvecs+=1;nr=residual(p.m,p.b,nx);rn=norm(nr);relative=rn/p.bnorm;den=p.anorm*maxabs(nx)+p.bmax;backward=den==0 ? 0. : maxabs(nr)/den
    isfinite(relative)&&isfinite(backward)||throw(ArgumentError("Unresolved residual"))
    s.x=nx;s.z=copy(candidate);s.r=nr;push!(s.trace,(residual=rn,relativeResidual=relative,backwardError=backward,estimatedRelativeResidual=estimated,cycle=cycle,inner=inner))
    relative<=p.tolerance*(1-64*EPS)
end
done(s,status,iterations,restarts,arnoldi=nothing)=(;status,iterations,restarts,solution=s.x,residualVector=s.r,matvecs=s.matvecs,trace=s.trace,arnoldi)
function normalized_residual(s,p)
    r=Float64[]
    for v in s.r;y=v/p.bs;v!=0&&y==0&&throw(ArgumentError("Underflow residual scaling"));push!(r,checked(y));end;r
end
function triangular(R,g,j)
    y=zeros(j)
    for i=j:-1:1
        sc=maximum(abs(R[k][i]) for k=i:j);abs(R[i][i])>64*EPS*sc||return nothing
        y[i]=divided(acc(g[i],((-R[k][i],y[k]) for k=i+1:j)),R[i][i])
    end;y
end
function csr_gmres(input,rhs,restart=20,max_iterations=128,tolerance=1e-8,preconditioner="none")
    preconditioner in ("none","diagonal")||throw(ArgumentError("Unknown preconditioner"))
    p=prepare(input,rhs,tolerance,max_iterations,preconditioner=="diagonal");n=p.m.rows;restart=min(count(restart,1,32),n);max_iterations=Int(max_iterations)
    s=state(p);iterations=restarts=0;arnoldi=nothing
    (p.bnorm==0||p.tolerance==1)&&return done(s,"converged",0,0)
    try
        while iterations<max_iterations
            r=normalized_residual(s,p);beta=norm(r);beta>0||return done(s,"breakdown",iterations,restarts,arnoldi)
            base=copy(s.z);V=[r./beta];Z=Vector{Float64}[];H=Vector{Float64}[];R=Vector{Float64}[];cs=Float64[];sn=Float64[];g=[beta];cycle=restarts+1
            arnoldi=(basis=V,preconditionedBasis=Z,hessenberg=H)
            for j=1:restart
                iterations>=max_iterations&&break;iterations+=1
                z=[preconditioner=="diagonal" ? divided(v,p.diag[i]) : v for (i,v) in enumerate(V[j])];s.matvecs+=1;w=matvec(p.a,z);w0=norm(w);h=zeros(j+1)
                for _=1:2,i=1:j
                    d=dot(V[i],w);h[i]=acc(h[i],((1.,d),));w=[acc(v,((-d,q),)) for (v,q) in zip(w,V[i])]
                end
                h[j+1]=norm(w);push!(Z,z);push!(H,copy(h));happy=h[j+1]<=64*EPS*n*w0
                !happy&&push!(V,w./h[j+1]);col=copy(h)
                for i=1:j-1
                    u,v=col[i],col[i+1];col[i]=acc(0.,((cs[i],u),(sn[i],v)));col[i+1]=acc(0.,((-sn[i],u),(cs[i],v)))
                end
                rho=hypot(col[j],col[j+1]);rho>64*EPS*w0||return done(s,"breakdown",iterations,restarts,arnoldi)
                c,ss=col[j]/rho,col[j+1]/rho;push!(cs,c);push!(sn,ss);col[j]=rho;col[j+1]=0.;push!(R,col)
                old=g[j];g[j]=acc(0.,((c,old),));push!(g,acc(0.,((-ss,old),)))
                y=triangular(R,g,j);isnothing(y)&&return done(s,"breakdown",iterations,restarts,arnoldi)
                candidate=[acc(v,((q,Z[i][k]) for (i,q) in enumerate(y))) for (k,v) in enumerate(base)]
                commit(s,p,candidate,abs(g[j+1])/p.bnormN,cycle,j)&&return done(s,"converged",iterations,restarts,arnoldi)
                happy&&return done(s,"breakdown",iterations,restarts,arnoldi)
            end
            iterations<max_iterations&&(restarts+=1)
        end
        done(s,"iterationLimit",iterations,restarts,arnoldi)
    catch e
        e isa ArgumentError||rethrow();done(s,"numericalBreakdown",iterations,restarts,arnoldi)
    end
end
function csr_stationary(input,rhs,method="jacobi",max_iterations=128,tolerance=1e-8)
    method in ("jacobi","gauss-seidel")||throw(ArgumentError("Unknown stationary method"))
    p=prepare(input,rhs,tolerance,max_iterations,true);max_iterations=Int(max_iterations);s=state(p);iterations=0
    (p.bnorm==0||p.tolerance==1)&&return done(s,"converged",0,0)
    try
        while iterations<max_iterations
            iterations+=1;nxt=copy(s.z)
            for i=1:length(nxt);nxt[i]=divided(row(p.a,i,method=="jacobi" ? s.z : nxt,p.bn[i],-1.,true),p.diag[i]);end
            commit(s,p,nxt,nothing,1,iterations)&&return done(s,"converged",iterations,0)
        end;done(s,"iterationLimit",iterations,0)
    catch e
        e isa ArgumentError||rethrow();done(s,"numericalBreakdown",iterations,0)
    end
end
end
