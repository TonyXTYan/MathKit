module ChebyshevGreen
include("pivoted_factorizations.jl")
using .PivotedFactorizations: solve_pivoted_lu
export chebyshev_lobatto,chebyshev_differentiate,chebyshev_dirichlet_bvp,dirichlet_green,dirichlet_homogeneous_lift,green_derivative_jump
const EPS=eps(Float64)
seq(a)=a isa AbstractVector||a isa Tuple
function integer(x,a,b)
    x isa Integer&&!(x isa Bool)&&a<=x<=b||throw(ArgumentError("integer domain"));Int(x)
end
function realnum(x,a,b)
    x isa Real&&!(x isa Bool)&&a<=x<=b||throw(ArgumentError("real domain"))
    v=Float64(x);isfinite(v)&&a<=v<=b&&(x==0||v!=0)||throw(ArgumentError("real domain"));v
end
function amplitude(x)
    x=realnum(x,-1e100,1e100);x!=0&&abs(x)<1e-100&&throw(ArgumentError("nonzero amplitude under resolution"));x
end
function parameter(k)
    k=realnum(k,0,64);k!=0&&k<2.0^-200&&throw(ArgumentError("kappa under resolution"));k
end
function checked_values(a,n)
    seq(a)&&length(a)==n||throw(ArgumentError("value shape"));Float64[amplitude(x) for x in a]
end
function two(a,b)
    t=a+b;v=t-a;(t,(a-(t-v))+(b-v))
end
prod2(a,b)=(p=a*b;(p,fma(a,b,-p)))
function esum(a)
    e=Float64[]
    for x in a
        q=x;out=Float64[]
        for v in e;t,l=two(q,v);l!=0&&push!(out,l);q=t;end
        q!=0&&push!(out,q);e=out
    end
    foldl(+,e;init=0.)
end
function dot2(a,b,offset=0.,sign=1.)
    t=Float64[offset];for(x,y) in zip(a,b);append!(t,prod2(x,sign*y));end;esum(t)
end
norminf(a)=maximum(abs,a)
matrixnorm(A)=maximum(esum(abs.(r)) for r in A)
function node(i,N)
    i==0&&return -1.;i==N&&return 1.;2*i==N&&return 0.;3*i==N&&return -.5;3*i==2*N&&return .5
    sin(pi*(2*i-N)/(2*N))
end
difference(i,j,N)=2*sin(pi*min(i+j,2*N-i-j)/(2*N))*sin(pi*(i-j)/(2*N))
weight(i,N)=(iseven(i) ? 1. : -1.)*((i==0||i==N) ? .5 : 1.)
function chebyshev_lobatto(N)
    N=integer(N,2,64);nodes=[node(i,N) for i=0:N]
    D=[[i==j ? 0. : weight(j,N)/(weight(i,N)*difference(i,j,N)) for j=0:N] for i=0:N]
    for i=1:N+1;D[i][i]=-esum(D[i]);end
    D2=[[i==j ? 0. : 2*D[i+1][j+1]*(D[i+1][i+1]-1/difference(i,j,N)) for j=0:N] for i=0:N]
    for i=1:N+1;D2[i][i]=-esum(D2[i]);end
    (nodes=nodes,D=D,D2=D2)
end
function derivative(A,v)
    result=Float64[]
    for (i,r) in enumerate(A)
        t=Float64[]
        for (j,x) in enumerate(v);if i!=j;for q in two(x,-v[i]);append!(t,prod2(r[j],q));end;end;end
        push!(result,esum(t))
    end
    result
end
function chebyshev_differentiate(samples,order=1)
    seq(samples)||throw(ArgumentError("value shape"));N=integer(length(samples)-1,2,64);v=checked_values(samples,N+1);g=chebyshev_lobatto(N);order=integer(order,1,2);(nodes=g.nodes,derivative=derivative(order==1 ? g.D : g.D2,v))
end
failure(q)=(resolved=false,reason=q)
function scaledsolve(f,b)
    n=length(b);y=Float64[]
    for i=1:n;push!(y,dot2(f.L[i][1:i-1],y,b[f.permutation[i]+1],-1.));end
    x=zeros(n);for i=n:-1:1;x[i]=dot2(f.U[i][i+1:end],x[i+1:end],y[i],-1.)/f.U[i][i];end;x
end
function condition(A,f)
    n=length(A);cols=[scaledsolve(f,Float64[i==j for i=1:n]) for j=1:n]
    matrixnorm([r./f.scale for r in A])*matrixnorm([[c[i] for c in cols] for i=1:n])
end
function affine(nodes,left,right)
    delta=two(right,-left);mid=two(left,right);mass=norminf(delta);lift=Float64[];err=0.
    for x in nodes
        t=[a for v in mid for a in prod2(.5,v)];append!(t,[a for v in delta for a in prod2(.5*x,v)]);g=x==-1 ? left : x==1 ? right : esum(t);push!(lift,g)
        if mass>0;err=max(err,abs(esum([g;-t]))/mass);end
    end
    lift,err
end
kproduct(k,x)=[a for v in prod2(k,k) for a in prod2(v,x)]
function chebyshev_dirichlet_bvp(forcing,left,right,kappa=0)
    seq(forcing)||throw(ArgumentError("value shape"));N=integer(length(forcing)-1,2,64);f=checked_values(forcing,N+1);left=amplitude(left);right=amplitude(right);kappa=parameter(kappa)
    g=chebyshev_lobatto(N);n=N-1;ks=prod2(kappa,kappa);scale=max(norminf(f),abs(left),abs(right));scale=scale==0 ? 1. : scale;lift,lv=affine(g.nodes,left,right);lv<=1e-6||return failure("boundary lift reconstruction unresolved")
    A=[[i==j ? esum([-g.D2[i+1][j+1],ks...]) : -g.D2[i+1][j+1] for j=1:n] for i=1:n]
    rhs=[esum([f[i];-kproduct(kappa,lift[i])])/scale for i=2:N]
    solved=try;solve_pivoted_lu(A,rhs);catch e;if e isa ArgumentError;return failure("pivoted LU: "*e.msg);else;rethrow();end;end
    cond=condition(A,solved.factor);indicator=64*n*EPS*cond;indicator<=1e-3||return failure("conditioning unresolved")
    correction=[0.;solved.coefficients.*scale;0.];u=[esum([a,b]) for(a,b)in zip(lift,correction)];u[1]=left;u[end]=right;cn=norminf(correction);vis=cn==0 ? 0. : maximum(abs(esum([v,-g0,-c]))/cn for(v,g0,c)in zip(u,lift,correction));vis<=1e-6||return failure("solution reconstruction unresolved")
    second=derivative(g.D2,u);res=[esum([f[i];second[i];-kproduct(kappa,u[i])]) for i=2:N];R=norminf(res);bs=matrixnorm(g.D2)*norminf(u)+kappa*kappa*norminf(u)+norminf(f[2:N]);cs=max(norminf(f[2:N]),(1+kappa*kappa)*norminf(u));back=bs==0 ? 0. : R/bs;eq=cs==0 ? 0. : R/cs
    back<=64*(N+1)*EPS&&eq<=1e-7||return failure("collocation residual unresolved")
    layer=kappa==0 ? nothing : count(x->1+x<=1/kappa,g.nodes[2:N]);warning=kappa>1&&layer<4
    (resolved=true,nodes=g.nodes,values=u,boundaryLayerNodes=layer,boundaryLayerWarning=warning,affineLift=lift,correction=correction,residual=res,residualInfinity=R,backwardResidual=back,equationResidual=eq,conditionEstimate=cond,conditionIndicator=indicator,boundaryLiftVisibility=lv,correctionVisibility=vis,parentBackwardError=solved.backwardError,parentFactorResidual=solved.factor.factorResidual,parentGrowthFactor=solved.factor.growthFactor)
end
function dirichlet_green(x,s,k=0)
    x=realnum(x,-1,1);s=realnum(s,-1,1);k=parameter(k);a=min(x,s)+1;b=1-max(x,s)
    (a==0||b==0)&&return 0.;k==0&&return .5*a*b
    .5*exp(-k*abs(x-s))*(-expm1(-2*k*a))*(-expm1(-2*k*b))/(k*(-expm1(-4*k)))
end
function sinh_ratio(a,k)
    a==0&&return 0.;a==2&&return 1.;exp(k*(a-2))*(-expm1(-2*k*a))/(-expm1(-4*k))
end
function sinhc(x)
    a=abs(x);if a<1e-4;q=a*a;return 1+q/6+q*q/120;end;sinh(a)/a
end
function dirichlet_homogeneous_lift(x,left,right,k=0)
    x=realnum(x,-1,1);left=amplitude(left);right=amplitude(right);k=parameter(k);x==-1&&return left;x==1&&return right
    er=k==0 ? 1. : cosh(k*x)/cosh(k);of=k==0 ? 1. : sinhc(k*x)/sinhc(k)
    even=[z for v in two(left,right) for z in prod2(.5*er,v)];odd=[z for v in two(right,-left) for w in prod2(v,x) for z in prod2(.5*of,w)];e=esum(even);o=esum(odd);v=esum([even;odd])
    mass=abs(e)+abs(o)
    if k!=0;a=prod2(left,sinh_ratio(1-x,k));b=prod2(right,sinh_ratio(1+x,k));m=abs(esum(a))+abs(esum(b));if m<mass;v=esum([a...;b...]);mass=m;end;mass>0&&abs(v)<=64000*(1+k)*EPS*mass&&throw(ArgumentError("homogeneous lift cancellation unresolved"));end;v
end
function green_derivative_jump(s,k=0)
    s=realnum(s,-1,1);s in (-1.,1.)&&throw(ArgumentError("source must be interior"));k=parameter(k);a=s+1;b=1-s;k==0&&return (leftDerivative=b/2,rightDerivative=-a/2,jump=-1.)
    d=-expm1(-4*k);l=.5*(1+exp(-2*k*a))*(-expm1(-2*k*b))/d;r=-.5*(-expm1(-2*k*a))*(1+exp(-2*k*b))/d;(leftDerivative=l,rightDerivative=r,jump=r-l)
end
end
