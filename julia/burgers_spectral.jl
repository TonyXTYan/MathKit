module BurgersSpectral
include("radix2_fft.jl")
using .Radix2FFT: radix2_fft
export spectral_burgers_rhs,spectral_burgers_solve
function realnum(x,a,b)
 x isa Real&&!(x isa Bool)&&a<=x<=b||throw(ArgumentError("numeric domain"));v=Float64(x)
 isfinite(v)&&a<=v<=b&&(x==0||v!=0)||throw(ArgumentError("numeric domain"));v
end
function parameter(x,a,b)
 v=realnum(x,a,b);v!=0&&abs(v)<1e-100&&throw(ArgumentError("nonzero parameter under resolution"));v
end
function integer(x,a,b)
 x isa Integer&&!(x isa Bool)&&a<=x<=b||throw(ArgumentError("integer domain"));Int(x)
end
amplitude(x)=parameter(x,-16,16)
function two(a,b)
 s=a+b;v=s-a;(s,(a-(s-v))+(b-v))
end
function prod2(a,b)
 p=a*b;(a==0||b==0)&&return (0.,0.)
 split(x)=(t=134217729*x;h=t-(t-x);(h,x-h))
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
maxabs(a)=maximum(abs,a;init=0.)
seq(x)=x isa AbstractVector||x isa Tuple
function checked(mean,modes,n,nu)
 mean=parameter(mean,-64,64);nu=parameter(nu,0,1);seq(modes)||throw(ArgumentError("modal shape"));K=integer(length(modes),1,128);n=integer(n,8,1024)
 ispow2(n)&&n>3*K||throw(ArgumentError("dealias grid requires power of two N>3K"))
 c=NTuple{2,Float64}[]
 for p in modes;seq(p)&&length(p)==2||throw(ArgumentError("modal pair"));push!(c,(amplitude(p[1]),amplitude(p[2])));end
 (;mean,c,n,nu,K)
end
coeff(c,k)=k==0||abs(k)>length(c) ? (0.,0.) : k>0 ? c[k] : (c[-k][1],-c[-k][2])
function inverse(c,n)
 s=maxabs(Iterators.flatten(c));s==0&&return (zeros(n),zeros(n),0.,0.)
 b=fill((0.,0.),n)
 for (k,(x,y)) in enumerate(c);b[k+1]=(x/s,y/s);b[n-k+1]=(x/s,-y/s);end
 t=radix2_fft(b,true);([p[1]*s for p in t],[p[1] for p in t],s,maxabs(p[2] for p in t)*s)
end
function direct(c,k)
 re=Float64[];im=Float64[];m=length(c)
 for p in -m:m
  q=k-p;(p==0||q==0||abs(q)>m)&&continue
  a,b=coeff(c,p);x,y=coeff(c,q);append!(re,prod2(a,x));append!(re,prod2(-b,y));append!(im,prod2(a,y));append!(im,prod2(b,x))
 end
 (summ(re),summ(im))
end
function flux(c,normal,scale,n)
 scale==0&&return (fill((0.,0.),length(c)),0)
 F=radix2_fft([(x*x,0.) for x in normal]);conv=NTuple{2,Float64}[];threshold=1e-8*2*length(c);count=0
 for k in 1:length(c)
  x,y=F[k+1];r=F[n-k+1];a=.5*summ([x,r[1]]);b=.5*summ([y,-r[2]]);needA=abs(a)<=threshold;needB=abs(b)<=threshold
  ex=needA||needB ? direct(c,k) : (0.,0.);count+=Int(needA)+Int(needB);push!(conv,(needA ? ex[1] : (a*scale)*scale,needB ? ex[2] : (b*scale)*scale))
 end
 conv,count
end
function energy(c,nu)
 scale=maxabs(Iterators.flatten(c));scale==0&&return (fluctuationEnergy=0.,dissipation=0.,tailFraction=0.,energyUnderflow=false)
 q=[(x/scale,y/scale) for (x,y) in c];sq=[summ((prod2(x,x)...,prod2(y,y)...)) for (x,y) in q];en=summ(sq);dn=summ(t for (k,v) in enumerate(sq) for t in prod2(k*k,v))
 E=(en*scale)*scale;D=((2*nu*dn)*scale)*scale;tail=c[div(2*length(c),3)+1:end];ts=maxabs(Iterators.flatten(tail));ratio=ts/scale;tn=ts==0 ? 0. : summ(t for p in tail for v in p for t in prod2(v/ts,v/ts));tf=(tn/en*ratio)*ratio
 (fluctuationEnergy=E,dissipation=D,tailFraction=tf,energyUnderflow=(E==0||(nu>0&&D==0)||(ts>0&&tf==0)))
end
function energy_derivative(c,d)
 scale=maxabs(Iterators.flatten(c));ds=maxabs(Iterators.flatten(d));(scale==0||ds==0)&&return 0.
 if scale<1e-150||ds<1e-150
  n=summ(v for ((x,y),(a,b)) in zip(c,d) for v in (prod2(x/scale,a/ds)...,prod2(y/scale,b/ds)...));return ((2*n)*scale)*ds
 end
 summ(v for ((x,y),(a,b)) in zip(c,d) for v in (prod2(2*x,a)...,prod2(2*y,b)...))
end
function state(mean,c,n,nu)
 fluct,normal,scale,imag=inverse(c,n);conv,count=flux(c,normal,scale,n);der=NTuple{2,Float64}[]
 for (k,((x,y),(a,b))) in enumerate(zip(c,conv))
  re=[Float64[v for w in prod2(mean,k) for v in prod2(w,y)];collect(prod2(.5*k,b));Float64[v for w in prod2(nu,-k*k) for v in prod2(w,x)]]
  im=[Float64[v for w in prod2(mean,-k) for v in prod2(w,x)];collect(prod2(-.5*k,a));Float64[v for w in prod2(nu,-k*k) for v in prod2(w,y)]]
  push!(der,(summ(re),summ(im)))
 end
 E=energy(c,nu);actual=energy_derivative(c,der)
 (;fftCalls=scale==0 ? 0 : 2,derivative=der,convolution=conv,directComponents=count,fluctuation=fluct,imaginaryResidual=imag,peakFluctuation=maxabs(fluct),E...,energyDerivative=actual,energyBalanceResidual=summ([actual,E.dissipation]))
end
function spectral_burgers_rhs(mean,modes,n,nu=0)
 z=checked(mean,modes,n,nu);state(z.mean,z.c,z.n,z.nu)
end
allowed(c,z,dt,s)=all(x->isfinite(x)&&abs(x)<=16,Iterators.flatten(c))&&s.peakFluctuation<=128&&summ([-.25;[x for v in prod2(dt,z.K) for x in (prod2(v,abs(z.mean))...,prod2(v,s.peakFluctuation)...) ]])<=0&&summ([-.5;[x for v in prod2(dt,z.nu) for x in prod2(v,z.K*z.K)]])<=0
add(c,d,h)=[ntuple(j->summ([p[j],prod2(h,d[i][j])...]),2) for (i,p) in enumerate(c)]
finalstep(c,a,b,d,e,dt)=[ntuple(j->summ([p[j];[w for (k,q) in enumerate((a,b,d,e)) for w in prod2(dt*(k in (2,3) ? 1/3 : 1/6),q[i][j])]]),2) for (i,p) in enumerate(c)]
function samples(mean,fluct)
 values=[summ([mean,v]) for v in fluct];s=maxabs(fluct);vis=s==0 ? 0. : maxabs(summ([v,-mean,-f]) for (v,f) in zip(values,fluct))/s
 (;values,sampleVisibility=vis)
end
frame(k,c,r,dt)=(step=k,time=k*dt,modes=c,fluctuationEnergy=r.fluctuationEnergy,dissipation=r.dissipation,tailFraction=r.tailFraction,energyUnderflow=r.energyUnderflow,energyBalanceResidual=r.energyBalanceResidual,peakFluctuation=r.peakFluctuation)
function spectral_burgers_solve(mean,modes,n,nu,dt,steps,recordEvery=1)
 z=checked(mean,modes,n,nu);mean=z.mean;c=z.c;n=z.n;nu=z.nu;dt=realnum(dt,1e-12,.1);steps=integer(steps,0,512);recordEvery=integer(recordEvery,1,512)
 s=state(mean,c,n,nu);accepted=0;reason=nothing;frames=[frame(0,c,s,dt)];transforms=s.fftCalls;count=s.directComponents
 for i in 1:steps
  if !allowed(c,z,dt,s);reason="practical step/scale limit";break;end
  a=s.derivative;bc=add(c,a,dt/2);b=state(mean,bc,n,nu);transforms+=b.fftCalls;count+=b.directComponents
  if !allowed(bc,z,dt,b);reason="practical stage limit";break;end
  dc=add(c,b.derivative,dt/2);d=state(mean,dc,n,nu);transforms+=d.fftCalls;count+=d.directComponents
  if !allowed(dc,z,dt,d);reason="practical stage limit";break;end
  ec=add(c,d.derivative,dt);e=state(mean,ec,n,nu);transforms+=e.fftCalls;count+=e.directComponents
  if !allowed(ec,z,dt,e);reason="practical stage limit";break;end
  nxt=finalstep(c,a,b.derivative,d.derivative,e.derivative,dt);q=state(mean,nxt,n,nu);transforms+=q.fftCalls;count+=q.directComponents
  if !allowed(nxt,z,dt,q);reason="practical final stage limit";break;end
  c=nxt;s=q;accepted=i
  if accepted%recordEvery==0||accepted==steps;push!(frames,frame(accepted,c,s,dt));end
 end
 frames[end].step!=accepted&&push!(frames,frame(accepted,c,s,dt))
 merge(s,(resolved=accepted==steps,reason=reason,acceptedSteps=accepted,time=accepted*dt,mean=mean,modes=c,frames=frames,samples(mean,s.fluctuation)...,fftCalls=transforms,directComponentsTotal=count))
end
end
