(* Bounded Brownian/OU source reference; actual Wolfram runtime not available. *)
Get[FileNameJoin[{DirectoryName[$InputFileName],"ContinuousProbability.wl"}]];
BeginPackage["MathKit`OuSde`"];
OuCoefficients::usage="OuCoefficients[k,dt] gives coupled integral coefficients and covariances.";
OuMoments::usage="OuMoments[x,k,theta,sigma,dt] gives exact Gaussian marginal mean/variance.";
BrownianTrace::usage="BrownianTrace[normals,dt,block] gives real fine/coarse trace and QV.";
SeededBrownian::usage="SeededBrownian[seed,n,dt,block] uses the existing normal stream.";
OuCoupledStep::usage="OuCoupledStep[x,k,theta,sigma,dt,z,bridge] uses shared Wiener increment and independent Gaussian bridge coordinate.";
CoupledOuPath::usage="CoupledOuPath[x,k,theta,sigma,dt,z,bridges,block] gives fine/coarse exact and Euler paths.";
SeededOuPath::usage="SeededOuPath[x,k,theta,sigma,dt,seed,n,block] consumes two consecutive normal samples per fine step.";
OuEnsemble::usage="OuEnsemble[x,k,theta,sigma,dt,seed,n,blocks,repetitions] gives paired empirical error and uncertainty diagnostics.";
GbmDriftConversion::usage="GbmDriftConversion[drift,sigma,convention] returns Ito and Stratonovich drift values.";
Begin["`Private`"];
need[q_]:=If[!TrueQ[q],Throw[$Failed,ouFailure]];
stored[x_]:=If[MachineNumberQ[x],SetPrecision[x,Infinity],x];
realnum[x_,lo_,hi_,min_:0]:=Module[{a},need[NumberQ[x]&&TrueQ[stored[Im[x]]==0]&&TrueQ[stored[lo]<=stored[x]<=stored[hi]]&&TrueQ[stored[x]==0||Abs[stored[x]]>=min]];
 a=N[x,MachinePrecision];need[Head[a]===Real&&MachineNumberQ[a]&&TrueQ[stored[lo]<=stored[a]<=stored[hi]]&&TrueQ[stored[a]==0||Abs[stored[a]]>=min]];If[stored[a]==0,0.,a]];
count[n_,lo_,hi_]:=(need[IntegerQ[n]&&lo<=n<=hi];n);
timeval[dt_]:=realnum[dt,0,64,2^-20];rate[k_]:=realnum[k,0,64,2^-40];
state[x_]:=realnum[x,-10^100,10^100,2^-450];
vector[a_,limit_]:=(need[ListQ[a]&&1<=Length[a]<=limit];realnum[#,-8,8,2^-350]& /@ a);
blocksize[b_,n_]:=(count[b,1,n];need[Mod[n,b]==0];b);
esum[a_]:=N[Total[stored /@ a],MachinePrecision];
combine[pairs_]:=N[Total[(stored[#[[1]]]*stored[#[[2]]])& /@ pairs],MachinePrecision];
trace[d_,b_]:=Module[{p,c,cp,q,cq},p=Prepend[N[Accumulate[stored /@ d],MachinePrecision],0.];q=N[Total[(stored /@ d)^2],MachinePrecision];
 c=esum /@ Partition[d,b];cp=p[[Range[1,Length[p],b]]];cq=N[Total[(stored /@ c)^2],MachinePrecision];
 <|"fine"-><|"increments"->d,"path"->p,"quadraticVariation"->q|>,"coarse"-><|"increments"->c,"path"->cp,"quadraticVariation"->cq|>|>];
brownian[z_,dt_,b_]:=Join[<|"time"->dt Length[z],"dt"->dt,"block"->b|>,trace[state[Sqrt[dt] #]& /@ z,b]];
BrownianTrace[normals_,dt0_,b0_]:=Catch[Module[{z=vector[normals,4096],dt=timeval[dt0],b},b=blocksize[b0,Length[z]];need[stored[dt Length[z]]<=64];brownian[z,dt,b]],ouFailure];
normalSamples[seed_,n_]:=Module[{r=MathKit`ContinuousProbability`ContinuousSamples["normal",seed,n]},need[ListQ[r]&&Length[r]==2];r];
SeededBrownian[seed0_,n0_,dt0_,b0_]:=Catch[Module[{seed=count[seed0,0,2^32-1],n=count[n0,1,4096],dt=timeval[dt0],b,r},b=blocksize[b0,n];need[stored[dt n]<=64];r=normalSamples[seed,n];Join[brownian[r[[1]],dt,b],<|"seed"->r[[2]],"normals"->r[[1]]|>]],ouFailure];
(* 100-digit exact stored argument special-function reference evaluates the
   small positive residual before final machine rounding. Unlike direct
   subtraction of already-rounded v and c^2, retains h^2/12 leading term. *)
coeff[k_,dt_]:=Module[{h=k dt,hh,a,r,c,v,s},need[stored[h]<=64];
 If[stored[h]==0,Return[<|"h"->h,"decay"->1.,"relaxation"->0.,"c"->1.,"v"->1.,"s"->0.,"integralVariance"->dt,"covariance"->dt,"conditionalVariance"->0.|>]];
 hh=stored[h];a=Exp[-hh];r=1-a;c=r/hh;v=(1-Exp[-2 hh])/(2 hh);
 s=Sqrt[N[Exp[-hh] (hh Sinh[hh]-2(Cosh[hh]-1))/hh^2,100]];
 need[TrueQ[s>0]];a=N[N[a,100],MachinePrecision];r=N[N[r,100],MachinePrecision];c=N[N[c,100],MachinePrecision];v=N[N[v,100],MachinePrecision];s=N[s,MachinePrecision];
 <|"h"->h,"decay"->a,"relaxation"->r,"c"->c,"v"->v,"s"->s,"integralVariance"->dt v,"covariance"->dt c,"conditionalVariance"->dt s s|>];
OuCoefficients[k_,dt_]:=Catch[coeff[rate[k],timeval[dt]],ouFailure];
params[x_,k_,t_,s_]:={state[x],rate[k],realnum[t,-10^6,10^6,2^-350],realnum[s,0,1000,2^-350]};
exact[x_,t_,s_,a_,i_]:=Module[{r=a["relaxation"]},state[combine[If[stored[a["h"]]<=1/2,{{1.,x},{r,t},{-r,x},{s,i}},{{a["decay"],x},{r,t},{s,i}}]]]];
euler[x_,t_,s_,a_,d_]:=state[combine[{{1.,x},{a["h"],t},{-a["h"],x},{s,d}}]];
moments[x_,k_,t_,s_,dt_]:=Module[{a=coeff[k,dt]},Join[<|"mean"->exact[x,t,0.,a,0.],"variance"->s s a["integralVariance"]|>,a]];
OuMoments[x0_,k0_,t0_,s0_,dt0_]:=Catch[Module[{x,k,t,s},{x,k,t,s}=params[x0,k0,t0,s0];moments[x,k,t,s,timeval[dt0]]],ouFailure];
noise[a_,dt_,z_,b_]:=Module[{rt=Sqrt[dt]}, {state[rt z],state[combine[{{rt a["c"],z},{rt a["s"],b}}]]}];
OuCoupledStep[x0_,k0_,t0_,s0_,dt0_,z0_,b0_]:=Catch[Module[{x,k,t,s,dt=timeval[dt0],z=realnum[z0,-8,8,2^-350],b=realnum[b0,-8,8,2^-350],a,d,i},{x,k,t,s}=params[x0,k0,t0,s0];a=coeff[k,dt];{d,i}=noise[a,dt,z,b];Join[<|"dw"->d,"integral"->i,"exact"->exact[x,t,s,a,i],"euler"->euler[x,t,s,a,d]|>,a]],ouFailure];
pathInputs[x0_,k0_,t0_,s0_,dt0_,n_,b0_]:=Module[{x,k,t,s,dt=timeval[dt0],b=blocksize[b0,n],T},{x,k,t,s}=params[x0,k0,t0,s0];T=dt n;need[stored[T]<=64&&stored[k T]<=64];{x,k,t,s,dt,b}];
path[x_,k_,t_,s_,dt_,z_,bs_,b_]:=Module[{a=coeff[k,dt],ac=coeff[k,dt b],d={},ints={},ep={x},em={x},brown,ce={x},cm={x},ci={},dw,i},
 Do[{dw,i}=noise[a,dt,z[[j]],bs[[j]]];AppendTo[d,dw];AppendTo[ints,i];AppendTo[ep,exact[Last[ep],t,s,a,i]];AppendTo[em,euler[Last[em],t,s,a,dw]],{j,Length[z]}];
 brown=trace[d,b];Do[i=0.;Do[i=state[combine[{{a["decay"],i},{1.,v}}]],{v,ints[[j;;j+b-1]]}];AppendTo[ci,i];AppendTo[ce,exact[Last[ce],t,s,ac,i]];AppendTo[cm,euler[Last[cm],t,s,ac,brown["coarse"]["increments"][[Quotient[j-1,b]+1]]]],{j,1,Length[z],b}];
 <|"time"->dt Length[z],"dt"->dt,"block"->b,"brownian"->brown,"fine"-><|"integrals"->ints,"exact"->ep,"euler"->em|>,"coarse"-><|"integrals"->ci,"exact"->ce,"euler"->cm|>,"exactFinal"->Last[ep],"coarseExactFinal"->Last[ce]|>];
CoupledOuPath[x0_,k0_,t0_,s0_,dt0_,z0_,bs0_,b0_]:=Catch[Module[{x,k,t,s,dt,b,z=vector[z0,1024],bs=vector[bs0,1024]},need[Length[z]==Length[bs]];{x,k,t,s,dt,b}=pathInputs[x0,k0,t0,s0,dt0,Length[z],b0];path[x,k,t,s,dt,z,bs,b]],ouFailure];
paired[seed_,n_]:=Module[{r=normalSamples[seed,2 n]},{r[[1,1;;All;;2]],r[[1,2;;All;;2]],r[[2]]}];
SeededOuPath[x0_,k0_,t0_,s0_,dt0_,seed0_,n0_,b0_]:=Catch[Module[{x,k,t,s,dt,b,z,bs,seed=count[seed0,0,2^32-1],n=count[n0,1,1024]},
 {x,k,t,s,dt,b}=pathInputs[x0,k0,t0,s0,dt0,n,b0];{z,bs,seed}=paired[seed,n];Join[path[x,k,t,s,dt,z,bs,b],<|"seed"->seed,"normals"->z,"bridges"->bs|>]],ouFailure];
(* Exact stored rational mean/variance of returned binary64 errors before final
   rounding: equivalent to centered and scaled implementation elsewhere. *)
stats[xs_]:=Module[{a=stored /@ xs,n=Length[xs],m,q,qb,sv,qv},m=Total[a]/n;q=a^2;qb=Total[q]/n;
 sv=If[n==1,Null,Total[(a-m)^2]/(n-1)];qv=If[n==1,Null,Total[(q-qb)^2]/(n-1)];
 <|"mean"->N[m],"rmse"->N[Sqrt[qb]],"se"->If[sv===Null,Null,N[Sqrt[sv/n]]],"sampleVariance"->If[sv===Null,Null,N[sv]],"rmseSe"->If[qv===Null||qb==0,Null,N[Sqrt[qv/n]/(2 Sqrt[qb])]]|>];
OuEnsemble[x0_,k0_,t0_,s0_,dt0_,seed0_,n0_,blocks0_,reps0_]:=Catch[Module[{x,k,t,s,dt,seed=count[seed0,0,2^32-1],n=count[n0,1,1024],reps=count[reps0,1,512],blocks,errors,ex={},z,bs,f,v,a,levels,unused,q},
 need[2 n reps<=16384&&ListQ[blocks0]&&1<=Length[blocks0]<=8];blocks=blocksize[#,n]& /@ blocks0;need[DuplicateFreeQ[blocks]];
 {x,k,t,s,dt,unused}=pathInputs[x0,k0,t0,s0,dt0,n,First[blocks]];errors=ConstantArray[{},Length[blocks]];
 Do[{z,bs,seed}=paired[seed,n];Do[f=path[x,k,t,s,dt,z,bs,blocks[[j]]];If[j==1,AppendTo[ex,f["exactFinal"]]];AppendTo[errors[[j]],Last[f["coarse"]["euler"]]-f["exactFinal"]],{j,Length[blocks]}],{reps}];
 v=stats[ex];a=moments[x,k,t,s,dt n];levels=Table[q=stats[errors[[j]]];<|"block"->blocks[[j]],"dt"->blocks[[j]] dt,"strongRmse"->q["rmse"],"meanError"->q["mean"],"weakSe"->q["se"],"rmseSe"->q["rmseSe"]|>,{j,Length[blocks]}];
 <|"seed"->seed,"count"->reps,"exactMean"->a["mean"],"exactVariance"->a["variance"],"sampleMean"->v["mean"],"sampleVariance"->v["sampleVariance"],"sampleMeanSe"->v["se"],"levels"->levels|>],ouFailure];
GbmDriftConversion[d0_,s0_,convention_]:=Catch[Module[{d=realnum[d0,-64,64,2^-350],s=realnum[s0,0,8,2^-350],c},need[MemberQ[{"ito","stratonovich"},convention]];c=stored[s]^2/2;
 <|"itoDrift"->If[convention==="ito",d,N[stored[d]+c]],"stratonovichDrift"->If[convention==="stratonovich",d,N[stored[d]-c]],"correction"->N[c]|>],ouFailure];
End[];
EndPackage[];
