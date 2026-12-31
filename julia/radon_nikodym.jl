module RadonNikodym
export finite_radon_nikodym,finite_density_chain,shrinking_interval_spike
const MAX=1000000
function bounded(x,a,b)
 x isa Integer && !(x isa Bool) && a<=x<=b || throw(ArgumentError("bounded integer"))
 Int128(x)
end
function vec(v,n,signed=false)
 v isa AbstractVector && length(v)==n || throw(ArgumentError("matching atom vector"))
 Int128[bounded(x,signed ? -MAX : 0,MAX) for x in v]
end
function measure(v)
 v isa AbstractVector && 1<=length(v)<=64 || throw(ArgumentError("1–64 atoms"))
 vec(v,length(v))
end
q(a,b=Int128(1))=let g=gcd(a,b);(Int128(a÷g),Int128(b÷g)) end
dot(a,b)=sum(a.*b)
function witness(a,b)
 i=findfirst(j->a[j]==0&&b[j]>0,eachindex(a));i===nothing ? nothing : i-1
end
density(a,b)=[x==0 ? nothing : q(y,x) for (x,y) in zip(a,b)]
function finite_radon_nikodym(mu,nu,f)
 mu=measure(mu);n=length(mu);nu=vec(nu,n);f=vec(f,n,true)
 ac=[x>0 ? y : Int128(0) for (x,y) in zip(mu,nu)];sing=[x==0 ? y : Int128(0) for (x,y) in zip(mu,nu)];d=density(mu,nu);w=witness(mu,nu)
 total,ai,si=dot(nu,f),dot(ac,f),dot(sing,f);transfer=Int128(0)
 for (i,r) in enumerate(d)
  r===nothing&&continue;a,b=r;v=a*mu[i]*f[i];v%b==0||throw(ArgumentError("density transfer unresolved"));transfer+=v÷b
 end
 total==ai+si && transfer==ai && nu==ac.+sing || throw(ArgumentError("decomposition certificate failure"))
 (;dimension=n,muTotal=sum(mu),nuTotal=sum(nu),acMasses=ac,singularMasses=sing,acTotal=sum(ac),singularTotal=sum(sing),density=d,absolutelyContinuous=w===nothing,absoluteContinuityWitness=w,
 mutuallySingular=all(iszero,ac),singularSupport=[i-1 for i in eachindex(sing) if sing[i]>0],muNullAtoms=[i-1 for i in eachindex(mu) if mu[i]==0],
 integral=total,acIntegral=ai,singularIntegral=si,densityIntegral=transfer,certificateValid=true)
end
function finite_density_chain(mu,nu,rho)
 mu=measure(mu);n=length(mu);nu=vec(nu,n);rho=vec(rho,n);wn=witness(mu,nu);wr=witness(nu,rho)
 if wn!==nothing||wr!==nothing;return (;dimension=n,status="hypotheses-fail",nuNotDominatedByMu=wn,rhoNotDominatedByNu=wr,certificateValid=false);end
 a,b,c=density(mu,nu),density(nu,rho),density(mu,rho);z=Int[];product=Union{Nothing,Tuple{Int128,Int128}}[]
 for i in eachindex(a)
  if a[i]===nothing;push!(product,nothing)
  elseif b[i]===nothing;push!(z,i-1);push!(product,q(0))
  else;push!(product,q(a[i][1]*b[i][1],a[i][2]*b[i][2]));end
 end
 product==c||throw(ArgumentError("chain certificate failure"))
 (;dimension=n,status="verified",nuNotDominatedByMu=nothing,rhoNotDominatedByNu=nothing,nuOverMu=a,rhoOverNu=b,rhoOverMu=c,product,zeroExtended=z,certificateValid=true)
end
function shrinking_interval_spike(n,xp,xd,ep,ed,blocks)
 n=bounded(n,1,MAX);xp=bounded(xp,0,MAX);xd=bounded(xd,1,MAX);ep=bounded(ep,1,MAX);ed=bounded(ed,1,MAX);blocks=Int(bounded(blocks,1,20));xp<=xd||throw(ArgumentError("point outside [0,1]"))
 intervals=[(;order=Int128(1)<<j,left=q(1,Int128(1)<<(j+1)),right=q(1,Int128(1)<<j),integralLowerBound=q(1,2)) for j in 0:blocks-1]
 (;order=Int(n),point=q(xp,xd),epsilon=q(ep,ed),value=xp>0&&n*xp<xd ? n : Int128(0),supportMeasure=q(1,n),strictSuperlevelMeasure=n*ed>ep ? q(1,n) : q(0),integral=q(1),l1Norm=q(1),l2NormSquared=q(n),essentialSupremum=n,pointwiseZeroFrom=xp==0 ? Int128(1) : (xd+xp-1)÷xp,pointwiseLimit=Int128(0),dyadicIntervals=intervals,dominatorIntegralLowerBound=q(blocks,2),certificateValid=true)
end
end
