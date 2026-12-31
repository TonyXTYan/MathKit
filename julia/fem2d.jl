module Fem2D
include("pivoted_factorizations.jl")
using .PivotedFactorizations: solve_pivoted_lu
export fem2d_assemble,fem2d_solve
const EPS=eps(Float64)
function bounded(x,a,b)
 x isa Real&&!(x isa Bool)&&a<=x<=b||throw(ArgumentError("numeric domain"))
 v=Float64(x);isfinite(v)&&a<=v<=b&&(x==0||v!=0)||throw(ArgumentError("numeric domain"));v
end
function integer(x,a,b)
 x isa Integer&&!(x isa Bool)&&a<=x<=b||throw(ArgumentError("integer domain"));Int(x)
end
function amp(x)
 x=bounded(x,-1e100,1e100);x!=0&&abs(x)<1e-100&&throw(ArgumentError("amplitude under resolution"));x
end
function vec(a,n,check)
 (a isa AbstractVector||a isa Tuple)&&length(a)==n||throw(ArgumentError("vector shape"));[check(x) for x in a]
end
function two(a,b)
 s=a+b;v=s-a;(s,(a-(s-v))+(b-v))
end
function prod2(a,b)
 p=a*b;isfinite(p)||throw(ArgumentError("arithmetic"));(a==0||b==0)&&return (0.,0.)
 split(x)=(c=134217729*x;h=c-(c-x);(h,x-h))
 ah,al=split(a);bh,bl=split(b);(p,al*bl-(((p-ah*bh)-al*bh)-ah*bl))
end
function summ(a)
 e=Float64[]
 for x in a
  q=x;out=Float64[]
  for v in e;q,l=two(q,v);l!=0&&push!(out,l);end
  q!=0&&push!(out,q);e=out
 end
 foldl(+,e;init=0.)
end
normc(a)=maximum(abs,a;init=0.)
row_norm(A)=maximum(summ(abs.(r)) for r in A)
function fem2d_assemble(nx0,ny0,Lx0,Ly0,tensor,source,orientation0=0)
 nx=integer(nx0,2,10);ny=integer(ny0,2,10);Lx=bounded(Lx0,.25,4);Ly=bounded(Ly0,.25,4);orientation=integer(orientation0,0,2)
 a,b,c=vec(tensor,3,x->bounded(x,-8,8));a>=.125&&c>=.125&&summ((prod2(a,c)...,prod2(-b,b)...))>1e-6*a*c||throw(ArgumentError("SPD domain"))
 hx=Lx/nx;hy=Ly/ny;area=hx*hy/2;n=(nx+1)*(ny+1);f=vec(source,n,amp)
 nodes=Vector{Float64}[];free=Int[];triangles=Vector{Int}[];localElements=NamedTuple[];localLoad=Vector{Float64}[];K=[zeros(n) for _ in 1:n];terms=[Float64[] for _ in 1:n]
 for j in 0:ny,i in 0:nx
  push!(nodes,[i*Lx/nx,j*Ly/ny]);0<i<nx&&0<j<ny&&push!(free,j*(nx+1)+i)
 end
 for j in 0:ny-1,i in 0:nx-1
  p=j*(nx+1)+i;q=p+1;r=p+nx+1;s=r+1;flip=orientation==1||(orientation==2&&(i+j)%2==1)
  for ids in (flip ? [[p,q,r],[q,s,r]] : [[p,q,s],[p,s,r]])
   xy=[[v%(nx+1),div(v,nx+1)] for v in ids]
   g=[[(xy[mod1(u+1,3)][2]-xy[mod1(u+2,3)][2])/hx,(xy[mod1(u+2,3)][1]-xy[mod1(u+1,3)][1])/hy] for u in 1:3]
   ke=[zeros(3) for _ in 1:3]
   for u in 1:3,v in u+1:3
    x,y=g[u];z,w=g[v];value=area*summ([a*x*z,b*x*w,b*y*z,c*y*w]);ke[u][v]=ke[v][u]=value
    K[ids[u]+1][ids[v]+1]=K[ids[v]+1][ids[u]+1]=summ([K[ids[u]+1][ids[v]+1],value])
   end
   for u in 1:3;ke[u][u]=-summ(ke[u]);end
   ll=Float64[]
   for i in ids
    t=Float64[p for j in ids for p in prod2(i==j ? 2. : 1.,f[j+1])];append!(terms[i+1],t);push!(ll,area*summ(t)/12)
   end
   push!(triangles,ids);push!(localElements,(nodes=ids,area=area,gradients=g,stiffness=ke));push!(localLoad,ll)
  end
 end
 for i in 1:n;K[i][i]=-summ(K[i]);end
 (;nx,ny,Lx,Ly,n,nodes,free,triangles,localElements,K,area,source=f,load=[area*summ(t)/12 for t in terms],localLoad)
end
function action(K,u)
 [summ(p for j in eachindex(r) if j!=i&&r[j]!=0 for q in two(u[j],-u[i]) for p in prod2(r[j],q)) for (i,r) in enumerate(K)]
end
function affine(g,b)
 a,p,q=vec(b,3,amp);m=max(abs(p),abs(q));d=g.nx*g.ny;l=Float64[];err=Float64[]
 for k in 0:g.n-1
  i=k%(g.nx+1);j=div(k,g.nx+1);t=[prod2(a,d)...,prod2(p,i*g.ny)...,prod2(q,j*g.nx)...]
  v=m==0 ? a : (i in (0,g.nx)&&j in (0,g.ny)) ? summ([a,i==0 ? 0. : p,j==0 ? 0. : q]) : summ(t)/d;push!(l,v)
  push!(err,m==0 ? 0. : abs(summ([prod2(v,d)...,(-t)...]))/d/m)
 end
 l,normc(err)
end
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
source_work(g,u)=g.area*summ(p for ids in g.triangles for i in ids for j in ids for z in prod2(g.source[i+1],u[j+1]) for p in prod2(i==j ? 2. : 1.,z))/12
function stiffness_energy(g,u,tensor)
 a,b,c=Float64.(tensor);t=Float64[]
 for el in g.localElements
  ds=[two(u[i+1],-u[el.nodes[1]+1]) for i in el.nodes]
  x,y=[summ(p for i in 1:3 for v in ds[i] for p in prod2(v,el.gradients[i][j])) for j in 1:2]
  for (m,p,q) in ((a,x,x),(2*b,x,y),(c,y,y)),z in prod2(p,q);append!(t,prod2(m,z));end
 end
 .5*g.area*summ(t)
end
failure(reason)=(resolved=false,reason=reason)
function fem2d_solve(nx,ny,Lx,Ly,tensor,source,boundary=[0,0,0],orientation=0)
 g=fem2d_assemble(nx,ny,Lx,Ly,tensor,source,orientation);K=g.K;free=g.free.+1;load=g.load;l,av=affine(g,boundary)
 av>1e-6&&return failure("affine variation under resolution")
 A=[[K[i][j] for j in free] for i in free];rhs=load[free];s=normc(rhs);s==0&&(s=1.)
 sol=try solve_pivoted_lu(A,rhs./s) catch e;e isa ArgumentError||rethrow();return failure("LU unresolved");end
 ce=condition(A,sol.factor);ci=64*length(free)*EPS*ce;ci<=1e-3||return failure("conditioning unresolved")
 correction=zeros(g.n);correction[free]=sol.coefficients.*s;values=[summ([v,w]) for (v,w) in zip(l,correction)];cn=normc(correction)
 cv=cn==0 ? 0. : normc([summ([v,-w,-c]) for (v,w,c) in zip(values,l,correction)])/cn;cv>1e-6&&return failure("correction under resolution")
 res=[summ([v,-w]) for (v,w) in zip(action(K,values),load)];cr=[summ([v,-w]) for (v,w) in zip(action(K,correction),load)];ri=normc(res[free]);cri=normc(cr[free])
 scale=row_norm(K)*normc([summ([v,-values[1]]) for v in values])+normc(load);nr=scale==0 ? 0. : ri/scale;cs=row_norm(A)*cn+normc(rhs);cresi=cs==0 ? 0. : cri/cs
 nr<=1e-7&&cresi<=64*length(free)*EPS||return failure("weak residual unresolved")
 elastic=stiffness_energy(g,values,tensor);external=source_work(g,values);variation=stiffness_energy(g,correction,tensor);work=source_work(g,correction)
 (;g...,resolved=true,values,affineLift=l,correction,residual=res,residualInfinity=ri,normalizedResidual=nr,correctionResidual=cresi,conditionEstimate=ce,conditionIndicator=ci,affineVisibility=av,correctionVisibility=cv,energy=summ([elastic,-external]),elasticEnergy=elastic,externalWork=external,variationEnergy=variation,work,energyGapPrediction=variation,parentBackwardError=sol.backwardError)
end
end
