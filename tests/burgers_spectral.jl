using Test
include("../julia/burgers_spectral.jl")
using .BurgersSpectral
arr(s)=parse.(Float64,split(s,","))
pairs(s)=(a=arr(s);[(a[i],a[i+1]) for i in 1:2:length(a)])
flat(a)=collect(Iterators.flatten(a))
normc(a)=maximum(abs,a;init=0.)
near(a,b,s,tol=5e-10)=length(a)==length(b)&&normc(a.-b)<=tol*max(s,1e-300)
@testset "96 exact Fraction and multiprecision RK4 cases" begin
 count=0
 for f in filter(x->startswith(x,"burgers-spectral-"),readdir("tests/fixtures")),line in readlines(joinpath("tests/fixtures",f))
  q=split(line,"|");m=parse(Float64,q[2]);n=parse(Int,q[3]);nu=parse(Float64,q[4]);count+=1
  if q[1]=="R"
   c=pairs(q[5]);conv=arr(q[6]);r=arr(q[7]);E=arr(q[8]);z=spectral_burgers_rhs(m,c,n,nu);@test near(flat(z.convolution),conv,max(normc(conv),normc(flat(c))^2));@test near(flat(z.derivative),r,max(normc(r),normc(flat(c))^2));@test near([z.fluctuationEnergy,z.dissipation],E[1:2],normc(E[1:2]));@test near([z.tailFraction],[E[3]],1.);mass=2*sum(abs(x*a)+abs(y*b) for ((x,y),(a,b)) in zip(c,z.derivative));@test abs(z.energyBalanceResidual)<=5e-10*max(mass,z.dissipation,1e-300)
  else
   dt=parse(Float64,q[5]);steps=parse(Int,q[6]);record=parse(Int,q[7]);c=pairs(q[8]);ex=arr(q[9]);E=arr(q[10]);z=spectral_burgers_solve(m,c,n,nu,dt,steps,record);@test z.resolved;@test z.acceptedSteps==steps;@test z.mean==m;@test near(flat(z.modes),ex,normc(ex));@test near([z.fluctuationEnergy,z.dissipation],E[1:2],normc(E[1:2]));@test near([z.tailFraction],[E[3]],1.);@test z.frames[end].step==steps
  end
 end
 @test count==96
end
@testset "analytic pre-shock and isolated Fourier mode" begin
 K=16;N=64;m=.2;A=.8;dt=.005;steps=50;t=dt*steps;c=[(0.,i==1 ? -A/2 : 0.) for i in 1:K];z=spectral_burgers_solve(m,c,N,0,dt,steps,10);@test z.resolved;@test z.mean==m
 ex=Float64[]
 for i in 0:N-1
  x=2*pi*i/N;y=x-m*t;for _ in 1:12;y-=(y+t*A*sin(y)-x+m*t)/(1+t*A*cos(y));end;push!(ex,m+A*sin(y))
 end
 @test near(z.values,ex,1,2e-7)
 p=[(i==8 ? .1 : 0.,i==8 ? -.2 : 0.) for i in 1:8];v=spectral_burgers_solve(.5,p,32,.2,.005,20,5);phase=-.4;decay=exp(-1.28);@test v.resolved;@test near(collect(v.modes[8]),[decay*(.1*cos(phase)+.2*sin(phase)),decay*(.1*sin(phase)-.2*cos(phase))],.2,5e-7)
end
@testset "atomic refusal and typed guards" begin
 z=spectral_burgers_solve(4,[(0.,0.)],8,0,.0625,3,2);@test z.resolved;@test z.fftCalls==0;@test z.directComponentsTotal==0;@test z.values==fill(4.,8);@test spectral_burgers_solve(4,[(0.,0.)],8,0,nextfloat(.0625),1).acceptedSteps==0
 c=[(0.,.125),(.11366217835321021,.06753778823351747),(-.09460031191349103,-.0520183545683928),(-.03492693727486573,-.12374906207505568)];dt=.09597407264994287;z=spectral_burgers_solve(0,c,16,0,dt,5,5);p=spectral_burgers_solve(0,c,16,0,dt,2,5);@test !z.resolved;@test z.acceptedSteps==2;@test z.modes==p.modes;@test z.frames[end].step==2
 hi=[(i==128 ? .1 : 0.,0.) for i in 1:128]
 for (m,nu) in [(nextfloat(0.),0.),(0.,nextfloat(0.)),(floatmin(Float64),0.),(0.,floatmin(Float64))]
  @test_throws ArgumentError spectral_burgers_rhs(m,hi,512,nu)
 end
 @test near(collect(spectral_burgers_rhs(1e-100,hi,512,1e-100).derivative[end]),[-1.6384e-97,-1.28e-99],1.6384e-97,2e-15)
 @test_throws ArgumentError spectral_burgers_rhs(0,[(1e-101,0.)],8,0)
 @test_throws ArgumentError spectral_burgers_rhs(0,fill((0.,0.),3),8,0)
 for n in (typemax(UInt64),typemin(Int64),true,8.0)
  @test_throws ArgumentError spectral_burgers_rhs(0,[(0.,0.)],n,0)
 end
 @test spectral_burgers_rhs(0,[(0.,0.)],UInt8(8),0).fftCalls==0
 tiny=spectral_burgers_solve(1,[(1e-100,0.)],8,0,.001,Int8(1));@test tiny.resolved;@test tiny.sampleVisibility==1;@test tiny.values==ones(8)
end

@testset "decayed mode preserves representable diagnostics" begin
 c=[(i==16 ? 1e-100 : 0.,0.) for i in 1:16];z=spectral_burgers_solve(0,c,64,1,.001953125,286,286);@test z.resolved;@test z.fluctuationEnergy==0;@test z.energyUnderflow;@test z.tailFraction==1;@test z.dissipation==3.95e-322;@test z.energyDerivative== -z.dissipation;@test z.energyBalanceResidual==0;@test z.frames[end].energyUnderflow;@test abs(z.modes[end][1]/8.811771854856349e-163-1)<2e-12
end
