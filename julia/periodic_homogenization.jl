module PeriodicHomogenization
export periodic_layered_homogenization
function bounded(x,a,b)
 x isa Integer && !(x isa Bool) && a<=x<=b || throw(ArgumentError("bounded integer"))
 Int128(x)
end
q(a,b=Int128(1))=let g=gcd(a,b);(Int128(a÷g),Int128(b÷g)) end
function periodic_layered_homogenization(widths,conductivities,periods,left,right,forcing)
 widths isa AbstractVector && conductivities isa AbstractVector && 2<=length(widths)<=3 && length(conductivities)==length(widths)||throw(ArgumentError("two or three matched phases"))
 w=Int128[bounded(x,1,16) for x in widths];a=Int128[bounded(x,1,64) for x in conductivities];N=bounded(periods,1,64);u0=bounded(left,-1000,1000);u1=bounded(right,-1000,1000);f=bounded(forcing,-1000,1000);delta=u1-u0
 A=prod(a);v=A.÷a;L=2sum(w)*N;contrast=maximum(v)-minimum(v);s=r=m=Int128(0);raw=[(s,r,m)];descriptors=Tuple{Int,Int,Int,Int,Int128}[]
 for j in 0:Int(N)-1,k in eachindex(w)
  start=s;index=length(raw)-1
  for _ in 1:2
   t=s+w[k];r+=v[k]*(t-s);m+=v[k]*(t*t-s*s);s=t;push!(raw,(s,r,m))
  end
  push!(descriptors,(j,k-1,index,length(raw)-1,a[k]))
  s-start==2w[k]||throw(ArgumentError("layer width certificate failed"))
 end
 R,M=r,m;s==L&&R>0||throw(ArgumentError("resistance certificate failed"))
 Qd=2L*R;Qp=2A*L*L*delta+f*M;Qep=2delta*A*L+f*R;Ud=2A*L*L*R;Ed=2A*L*L*L;Hd=Ed*R
 Bd=Qd*A*N;Bp=(abs(Qp)+3abs(f)*Qd)*contrast;fluxDiff=Qp-L*Qep;fluxBound=2abs(f)*contrast*L*L÷N
 abs(fluxDiff)<=fluxBound||throw(ArgumentError("flux bound failure"))
 maxError=Int128(0);samples=NamedTuple[]
 for (s,r,m) in raw
  un=u0*Ud+Qp*r-f*m*R;en=(u0*L+delta*s)*2A*L*L+f*s*(L-s)*R;error=un*L-en*R;flux=Qp-2f*R*s;primitive=r*L-s*R;moment=m*L-s*s*R
  abs(primitive)<=contrast*L*L÷N&&abs(moment)<=4contrast*L*L*L÷N&&abs(error)<=Bp*L*L÷N||throw(ArgumentError("sample bound failure"))
  maxError=max(maxError,abs(error));push!(samples,(;x=q(s,L),value=q(un,Ud),effectiveValue=q(en,Ed),error=q(error,Hd),flux=q(flux,Qd),resistancePrimitive=q(primitive,A*L*L)))
 end
 samples[1].value==q(u0)&&samples[end].value==q(u1)||throw(ArgumentError("boundary failure"))
 segments=NamedTuple[]
 for (period,phase,start,stop,al) in descriptors
  sl,rl,ml=raw[start+1];sh,rh,mh=raw[stop+1];ql=Qp-2f*R*sl;qh=Qp-2f*R*sh
  qh-ql==-2f*R*(sh-sl)&&rh-rl==A÷al*(sh-sl)&&mh-ml==A÷al*(sh*sh-sl*sl)||throw(ArgumentError("balance failure"))
  push!(segments,NamedTuple{(:period,:phase,:start,:end,:conductivity,:gradientStart,:gradientEnd,:fluxBalanceResidual)}((period,phase,start,stop,Int(al),q(ql,Qd*al),q(qh,Qd*al),q(0))))
 end
 (;periods=Int(N),phaseWidths=Int.(w),conductivities=Int.(a),forcing=Int(f),effectiveConductivity=q(A*L,R),totalResistance=q(R,A*L),firstResistanceMoment=q(M,2A*L*L),reciprocalContrast=q(contrast,A),initialFlux=q(Qp,Qd),effectiveInitialFlux=q(Qep,2R),
  initialFluxDifference=q(fluxDiff,Qd),initialFluxDifferenceBound=q(abs(f)*contrast*L,N*R),uniformErrorBound=q(Bp,Bd),maxSampleError=q(maxError,Hd),samples,segments,certificateValid=true)
end
end
