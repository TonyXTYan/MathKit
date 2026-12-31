module IntegralEquations
include("pivoted_factorizations.jl")
using .PivotedFactorizations: solve_pivoted_lu
export fredholm_trapezoid,volterra_trapezoid
const EPS=eps(Float64)
function realnum(x,a,b)
 x isa Real&&!(x isa Bool)&&a<=x<=b||throw(ArgumentError("numeric domain"));v=Float64(x)
 isfinite(v)&&a<=v<=b&&(x==0||v!=0)||throw(ArgumentError("numeric domain"));v
end
function amp(x,lim)
 x=realnum(x,-lim,lim);x!=0&&abs(x)<1e-100&&throw(ArgumentError("nonzero amplitude under resolution"));x
end
function two(a,b)
 s=a+b;v=s-a;(s,(a-(s-v))+(b-v))
end
function prod2(a,b)
 p=a*b;isfinite(p)||throw(ArgumentError("arithmetic range"));(a==0||b==0)&&return (0.,0.)
 split(x)=(t=134217729*x;h=t-(t-x);(h,x-h))
 ah,al=split(a);bh,bl=split(b);(p,al*bl-(((p-ah*bh)-al*bh)-ah*bl))
end
function summ(a)
 e=Float64[]
 for x in a
  isfinite(x)||throw(ArgumentError("arithmetic range"));q=x;out=Float64[]
  for v in e;q,l=two(q,v);l!=0&&push!(out,l);end
  q!=0&&push!(out,q);e=out
 end
 foldl(+,e;init=0.)
end
normc(a)=maximum(abs,a;init=0.)
row_norm(A)=maximum(summ(abs.(r)) for r in A)
seq(x)=x isa AbstractVector||x isa Tuple
function read_grid(kernel,forcing,T,lam,causal)
 T=realnum(T,.0625,16);lam=amp(lam,64);seq(kernel)&&seq(forcing)&&length(forcing)==length(kernel)||throw(ArgumentError("matrix/source shape"))
 N=length(forcing)-1;2<=N<=(causal ? 256 : 64)||throw(ArgumentError("grid size"))
 f=[amp(v,1e100) for v in forcing];K=Vector{Float64}[]
 for (i,r) in enumerate(kernel);seq(r)&&length(r)==(causal ? i : N+1)||throw(ArgumentError("kernel row shape"));push!(K,[amp(v,64) for v in r]);end
 den=2*N;h=T/N;base=prod2(lam,T)
 numerators=[[(causal&&i==1) ? [0.] : [z for w in base for p in prod2(w,v) for z in prod2(p,(j==1||j==(causal ? i : N+1)) ? 1 : 2)] for (j,v) in enumerate(r)] for (i,r) in enumerate(K)]
 B=[[summ(t)/den for t in r] for r in numerators];A=[[summ([i==j ? den : 0; -t])/den for (j,t) in enumerate(r)] for (i,r) in enumerate(numerators)]
 (;N,T,lam,f,K,den,h,numerators,B,A,nodes=[i==N ? T : i*T/N for i in 0:N],causal)
end
terms(g,i,u,stop)=[p for j in 1:stop for a in g.numerators[i][j] for p in prod2(a,u[j])]
function q_info(g)
 rows=[[v*(summ(t)<0 ? -1 : 1) for t in r for v in t] for r in g.numerators]
 (;q=maximum(summ(t)/g.den for t in rows),weak=all(summ([t;-g.den*2.0^-32])<=0 for t in rows),contraction=all(summ([t;-g.den;collect(prod2(g.den,64*length(g.f)*EPS))])<0 for t in rows))
end
function rhs_prefix(g,i,u,stop)
 t=terms(g,i,u,stop);c=summ(t)/g.den;f=g.f[i];v=summ([f,c])
 abs(v)<=1e-6*(abs(f)+abs(c)) ? summ([prod2(g.den,f)...;t...])/g.den : v
end
failure(reason)=(resolved=false,reason=reason)
function factor_solve(f,b)
 n=length(b);y=Float64[]
 for i in 1:n;push!(y,summ([b[f.permutation[i]+1];[p for j in 1:i-1 for p in prod2(-f.L[i][j],y[j])]]));end
 x=zeros(n)
 for i in n:-1:1;x[i]=summ([y[i];[p for j in i+1:n for p in prod2(-f.U[i][j],x[j])]])/f.U[i][i];end
 x
end
function condition(A,f)
 n=length(A);cols=[factor_solve(f,[Float64(i==j) for i in 1:n]) for j in 1:n]
 row_norm([r./f.scale for r in A])*row_norm([[c[i] for c in cols] for i in 1:n])
end
function diagnostics(g,u,metric,kind,parent,weakIterations=0)
 all(x->isfinite(x)&&abs(x)<=1e110,u)||return failure("solution range unresolved")
 ind=64*length(u)*EPS*metric;ind<=1e-3||return failure("conditioning unresolved")
 corr=Float64[];res=Float64[]
 for i in eachindex(u)
  t=terms(g,i,u,length(g.numerators[i]));push!(corr,summ(t)/g.den);push!(res,summ([prod2(g.den,u[i])...,prod2(-g.den,g.f[i])...,(-t)...])/g.den)
 end
 ri=normc(res);qi=q_info(g);q=qi.q;an=row_norm(g.A);scale=an*normc(u)+normc(g.f);back=scale==0 ? 0. : ri/scale;cs=max(normc(u),normc(g.f),normc(corr));rel=cs==0 ? 0. : ri/cs
 back<=64*length(u)*EPS&&rel<=1e-7||return failure("discrete quadrature residual unresolved")
 cn=normc(corr);vis=cn==0 ? 0. : normc([summ([v,-f,-w]) for (v,f,w) in zip(u,g.f,corr)])/cn
 contraction=qi.contraction;err=ri*metric/an;unresolved=err==0 ? 0 : count(v->abs(v)<=1e6*err,u)
 (;resolved=true,nodes=g.nodes,step=g.h,values=u,correction=corr,residual=res,residualInfinity=ri,backwardResidual=back,relativeResidual=rel,correctionVisibility=vis,correctionVisible=vis<=1e-6,contractionQ=q,contractiveErrorIndicator=contraction ? ri/(1-q) : nothing,conditionMetric=metric,conditionMetricKind=kind,conditionIndicator=ind,absoluteErrorIndicator=err,pointwiseUnresolvedCount=unresolved,parentBackwardError=parent,weakIterations,matrix=g.A,weightedKernel=g.B)
end
function fredholm_trapezoid(kernel,forcing,T=1,lam=1)
 g=read_grid(kernel,forcing,T,lam,false);s=normc(g.f);s==0&&(s=1.)
 all(v->v==0,(v for r in g.numerators for t in r for v in t))&&return diagnostics(g,g.f,1.,"exact-identity",nothing)
 qi=q_info(g);q=qi.q
 if qi.weak
  u=g.f;for _ in 1:3;u=[rhs_prefix(g,i,u,g.N+1) for i in 1:g.N+1];end
  return diagnostics(g,u,(1+q)/(1-q),"weak-contraction-infinity-bound-indicator",nothing,3)
 end
 z=try solve_pivoted_lu(g.A,g.f./s) catch e;e isa ArgumentError||rethrow();return failure("pivoted LU unresolved");end
 u=z.coefficients.*s;diagnostics(g,u,condition(g.A,z.factor),"estimated-infinity-condition",z.backwardError)
end
function volterra_trapezoid(kernel,forcing,T=1,lam=1)
 g=read_grid(kernel,forcing,T,lam,true);u=Float64[];bounds=Float64[];maxBound=0.
 for i in 1:g.N+1
  piv=g.A[i][i];mass=1+abs(g.B[i][i]);abs(piv)>64*EPS*mass||return failure("triangular diagonal unresolved")
  noRow=all(v->v==0,(v for t in g.numerators[i] for v in t));val=noRow ? g.f[i] : rhs_prefix(g,i,u,i-1)/piv
  isfinite(val)&&abs(val)<=1e110||return failure("solution range unresolved");push!(u,val)
  rb=summ([1.;[p for j in 1:i-1 for p in prod2(abs(g.B[i][j]),bounds[j])]])/abs(piv)
  isfinite(rb)&&rb<=1e13||return failure("inverse bound unresolved");push!(bounds,rb);maxBound=max(maxBound,rb)
 end
 diagnostics(g,u,row_norm(g.A)*maxBound,"triangular-infinity-condition-indicator",nothing)
end
end
