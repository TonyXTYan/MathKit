(* Bounded probability, using the existing exact 32-bit seed transition. *)
Get[FileNameJoin[{DirectoryName[$InputFileName],"Probability.wl"}]];
BeginPackage["MathKit`ContinuousProbability`"];
NormalLaw::usage="NormalLaw[z] returns {pdf,cdf,survival}.";
NormalQuantile::usage="NormalQuantile[p,upper:False] inverts a normal lower/upper tail.";
PoissonLaw::usage="PoissonLaw[lambda,k] returns {pmf,cdf,survival} for k≥0.";
PoissonQuantile::usage="PoissonQuantile[lambda,p] gives a bounded integer inverse or $Failed near a numerical boundary.";
OpenUniform::usage="OpenUniform[seed] gives {midpointUniform,nextSeed}.";
ContinuousSamples::usage="ContinuousSamples[kind,seed,n,lambda:0] gives {values,finalSeed}.";
MeanCoverage::usage="MeanCoverage[seed,n,repetitions,confidence:.95] gives standardized estimates and empirical coverage diagnostics.";
Begin["`Private`"];
require[q_]:=If[!TrueQ[q],Throw[$Failed,continuousFailure]];
stored[x_]:=If[MachineNumberQ[x],SetPrecision[x,Infinity],x];
realnum[x_,lo_,hi_]:=Module[{a},require[NumberQ[x]&&TrueQ[stored[Im[x]]==0]&&TrueQ[stored[lo]<=stored[x]<=stored[hi]]];a=N[x,MachinePrecision];require[Head[a]===Real&&MachineNumberQ[a]&&TrueQ[stored[lo]<=stored[a]<=stored[hi]]];a];
count[x_,lo_,hi_]:=(require[IntegerQ[x]&&lo<=x<=hi];x);
prob[p_]:=Module[{a=realnum[p,1*^-300,1]},require[stored[a]<1];a];
rate[x_]:=Module[{a=realnum[x,0,64]},require[stored[a]==0||stored[a]>=1/8];a];
(* Evaluate standard special functions using exact stored binary64 arguments at
   high precision, then round the final result to machine precision. *)
normalLaw[z0_]:=Module[{z=stored[realnum[z0,-38,38]],q,pdf},q=Erfc[Abs[z]/Sqrt[2]]/2;
 pdf=Exp[-z^2/2]/Sqrt[2 Pi];N[N[If[z<0,{pdf,q,1-q},{pdf,1-q,q}],80],MachinePrecision]];
NormalLaw[z_]:=Catch[normalLaw[z],continuousFailure];
normalQuantile[p0_,upper_]:=Module[{p=stored[prob[p0]],z},require[upper===True||upper===False];
 z=-Sqrt[2] InverseErfc[2 p];N[N[If[upper,-z,z],80],MachinePrecision]];
NormalQuantile[p_,upper_:False]:=Catch[normalQuantile[p,upper],continuousFailure];
(* Use the same positive recurrence and compensated sums as other ports, but
   exact stored arithmetic for comparison in the interior-quantile gate. *)
compAdd[{s_,c_},x_]:=Module[{t=s+x},{t,c+If[Abs[s]>=Abs[x],(s-t)+x,(x-t)+s]}];
total[a_]:=a[[1]]+a[[2]];
poissonLaw[l0_,k0_]:=Module[{l=rate[l0],k=count[k0,0,256],term,lower,pmf,tail={0.,0.},cdf,sf},
 If[stored[l]==0,Return[{If[k==0,1.,0.],1.,0.}]];
 term=Exp[-l];lower={term,0.};
 Do[term*=l/i;lower=compAdd[lower,term],{i,1,k}];pmf=term;
 Do[term*=l/i;tail=compAdd[tail,term];If[i>stored[l]&&(stored[term]==0||stored[term]<=2*^-16 stored[total[tail]]),Break[]],{i,k+1,2048}];
 cdf=total[lower];sf=total[tail];If[stored[cdf]<stored[sf],sf=1-cdf,cdf=1-sf];{pmf,cdf,sf}];
PoissonLaw[l_,k_]:=Catch[poissonLaw[l,k],continuousFailure];
poissonQuantile[l0_,p0_]:=Module[{l=rate[l0],p=stored[prob[p0]],lo=-1,hi=256,m,r,target,v},
 If[stored[l]==0,Return[0]];
 While[hi-lo>1,m=Quotient[lo+hi,2];r=poissonLaw[l,m];If[If[p<=1/2,stored[r[[2]]]>=p,stored[r[[3]]]<=1-p],hi=m,lo=m]];
 target=If[p<=1/2,p,1-p];
 Do[If[k>=0,r=poissonLaw[l,k];v=stored[If[p<=1/2,r[[2]],r[[3]]]];require[Abs[v-target]>2*^-12 Max[v,target]]],{k,{hi-1,hi}}];hi];
PoissonQuantile[l_,p_]:=Catch[poissonQuantile[l,p],continuousFailure];
openUniform[seed_]:=Module[{s=MathKit`FiniteProbability`NextSeed[count[seed,0,2^32-1]]},
 require[IntegerQ[s]];{N[(2 s+1)/2^33,MachinePrecision],s}];
OpenUniform[seed_]:=Catch[openUniform[seed],continuousFailure];
samples[kind_,seed_,n_,l0_]:=Module[{s=count[seed,0,2^32-1],nn=count[n,0,16384],l,u,v},
 require[MemberQ[{"normal","poisson"},kind]];l=If[kind==="poisson",rate[l0],realnum[l0,0,0]];
 v=Table[u=openUniform[s];s=u[[2]];If[kind==="normal",normalQuantile[u[[1]],False],poissonQuantile[l,u[[1]]]],{nn}];{v,s}];
ContinuousSamples[kind_,seed_,n_,l_:0]:=Catch[samples[kind,seed,n,l],continuousFailure];
MeanCoverage[seed_,n0_,r0_,confidence0_:.95]:=Catch[Module[{s=count[seed,0,2^32-1],n=count[n0,1,256],r=count[r0,1,4096],
 confidence=realnum[confidence0,.01,.999999],critical,se,d,a,m,hits=0,bias={0.,0.},sq={0.,0.},v,cov},
 require[n*r<=16384];critical=normalQuantile[(1-confidence)/2,True];se=1/Sqrt[N[n]];v=Table[
 d=samples["normal",s,n,0];s=d[[2]];a=Fold[compAdd,{0.,0.},d[[1]]];m=total[a]/n;
 bias=compAdd[bias,m];sq=compAdd[sq,m*m];If[Abs[stored[m]]<=stored[critical*se],hits++];m,{r}];
 cov=N[hits/r];<|"estimates"->v,"seed"->s,"hits"->hits,"coverage"->cov,"mcSe"->Sqrt[cov (1-cov)/r],
 "bias"->total[bias]/r,"rmse"->Sqrt[total[sq]/r],"standardError"->se,"critical"->critical,"halfWidth"->critical*se|>],continuousFailure];
End[];
EndPackage[];
