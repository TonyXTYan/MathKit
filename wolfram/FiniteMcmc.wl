(* Finite-state sampling source reference. Wolfram runtime unavailable. *)
Get[FileNameJoin[{DirectoryName[$InputFileName],"ContinuousProbability.wl"}]];
BeginPackage["MathKit`FiniteMcmc`"];
MhKernel::usage="MhKernel[target,proposal] returns ideal numerical and midpoint-grid MH kernels.";
MhSample::usage="MhSample[target,proposal,start,seed,steps] gives deterministic path and final seed.";
GibbsKernel::usage="GibbsKernel[joint] returns random-scan conditional and kernel reference.";
GibbsSample::usage="GibbsSample[joint,start,seed,steps] gives path, coordinates and final seed.";
RejectionReference::usage="RejectionReference[target,proposal] computes minimal numerical envelope and grid diagnostics.";
RejectionSamples::usage="RejectionSamples[target,proposal,seed,n,budget] returns complete draws or atomic incomplete result.";
ExactKernelCertificate::usage="ExactKernelCertificate[targetTicks,kernelTicks,denominator] checks normalized rows, detailed balance and invariance.";
ExactMhAcceptance::usage="ExactMhAcceptance[integerTarget,integerProposal,i,j] returns reduced rational acceptance pair.";
McmcDiagnostics::usage="McmcDiagnostics[values,burnIn,maxLag,thin:1] gives empirical autocorrelation and truncated ESS.";
Begin["`Private`"];
M=2^32;minMass=2^-400;
need[q_]:=If[!TrueQ[q],Throw[$Failed,mcmcFailure]];
stored[x_]:=If[MachineNumberQ[x],SetPrecision[x,Infinity],x];
realnum[x_,lo_,hi_]:=Module[{v},need[NumberQ[x]&&TrueQ[stored[Im[x]]==0]&&TrueQ[stored[lo]<=stored[x]<=stored[hi]]];v=N[x,MachinePrecision];need[Head[v]===Real&&MachineNumberQ[v]&&TrueQ[stored[lo]<=stored[v]<=stored[hi]]&&TrueQ[stored[x]==0||stored[v]!=0]];v];
count[n_,lo_,hi_]:=(need[IntegerQ[n]&&lo<=n<=hi];n);
weights[a_,n_:Null]:=(need[ListQ[a]&&1<=Length[a]<=32&&(n===Null||Length[a]==n)];realnum[#,0,$MaxMachineNumber]& /@ a);
esum[a_]:=N[Total[stored /@ a],MachinePrecision];
threshold[p_]:=Clip[Ceiling[stored[p] M-1/2],{0,M}];
nearGrid[p_]:=Module[{t=stored[p] M-1/2},Abs[t-Round[t]]<=2/10^6];
dist[w_]:=Module[{s=Range[0,Length[w]-1],p,cdf,edges,counts},p=MathKit`FiniteProbability`FinitePMF[s,w];cdf=MathKit`FiniteProbability`FiniteCDF[s,w];need[ListQ[p]&&ListQ[cdf]&&AllTrue[p,stored[#]==0||stored[#]>=minMass&]];
 edges=threshold /@ cdf;counts=Differences[Prepend[edges,0]];<|"p"->p,"edges"->edges,"counts"->counts,"near"->Count[nearGrid /@ cdf,True]|>];
choose[edges_,seed_]:=Module[{i=FirstPosition[edges,_?(#>seed&),Missing[]]},need[ListQ[i]];First[i]];
classification[p_,K_]:=Module[{s=Flatten[Position[stored /@ p,_?(#>0&),{1}]],r},r=MathKit`FiniteProbability`ClassifyMarkov[K[[s,s]]];need[ListQ[r]&&Length[r]==3];AssociationThread[{"irreducible","period","aperiodic"}->r]];
residuals[p_,K_]:=Module[{ps=stored /@ p,ks=Map[stored,K,{2}],n=Length[p],db,st,row},
 db=Max[Flatten[Table[Abs[ps[[i]] ks[[i,j]]-ps[[j]] ks[[j,i]]],{i,n},{j,n}]]];
 st=Max[Table[Abs[Total[ps ks[[All,i]]]-ps[[i]]],{i,n}]];
 row=Max[Abs[Total[#]-1]& /@ ks];<|"detailedBalanceResidual"->N[db],"stationarityResidual"->N[st],"rowResidual"->N[row]|>];
inspect[p_,K_,G_]:=Module[{n=Length[p],le=0,lh=0,a,g},
 Do[If[stored[p[[i]]]>0&&stored[K[[i,j]]]>0&&stored[G[[i,j]]]==0,If[i==j,lh++,le++]],{i,n},{j,n}];
 a=residuals[p,K];g=residuals[p,G];need[Max[Values[a]]<=10^-12];
 <|"target"->p,"support"->(Flatten[Position[stored /@ p,_?(#>0&),{1}]]-1),"kernel"->K,"gridKernel"->G,
 "idealClass"->classification[p,K],"gridClass"->classification[p,G],"idealResiduals"->a,"gridResiduals"->g,"lostEdges"->le,"lostHolds"->lh|>];
mh[target_,proposal_]:=Module[{w=weights[target],n,p,rows,Q,A,K,G,ac,nb=0,lp=0,la=0,lr=0,ng=0,rej,gr,q,f,rev,delta,rejected,qp,ap,public},
 n=Length[w];p=dist[w]["p"];need[ListQ[proposal]&&Length[proposal]==n];rows=dist[weights[#,n]]& /@ proposal;Q=Lookup[rows,"p"];A=K=G=ConstantArray[0.,{n,n}];ac=ConstantArray[0,{n,n}];
 Do[A[[i,i]]=1.;ac[[i,i]]=M;If[stored[p[[i]]]==0,K[[i,i]]=G[[i,i]]=1.;Continue[]];
 rej={Q[[i,i]]};gr={N[rows[[i]]["counts"][[i]]/M]};If[stored[Q[[i,i]]]>0&&rows[[i]]["counts"][[i]]==0,lp++];
 Do[q=Q[[i,j]];If[i==j||stored[q]==0,Continue[]];If[rows[[i]]["counts"][[j]]==0,lp++];
 f=stored[p[[i]]] stored[q];rev=stored[p[[j]]] stored[Q[[j,i]]];delta=f-rev;
 If[rev>0&&Abs[delta]<=2/10^14 Max[f,rev]&&i<j,nb++];
 If[delta<=0,A[[i,j]]=1.;K[[i,j]]=q;rejected=0.,A[[i,j]]=N[rev/f];K[[i,j]]=N[Min[stored[q],rev/stored[p[[i]]]]];rejected=N[delta/stored[p[[i]]]]];
 AppendTo[rej,rejected];ac[[i,j]]=threshold[A[[i,j]]];If[nearGrid[A[[i,j]]],ng++];qp=rows[[i]]["counts"][[j]]/M;ap=ac[[i,j]]/M;G[[i,j]]=N[qp ap];AppendTo[gr,N[qp(1-ap)]];If[stored[A[[i,j]]]>0&&ac[[i,j]]==0,la++];If[stored[rejected]>0&&ac[[i,j]]==M,lr++],{j,n}];
 K[[i,i]]=Min[1.,esum[rej]];G[[i,i]]=esum[gr],{i,n}];
 public=Join[inspect[p,K,G],<|"proposal"->Q,"proposalGridCounts"->Lookup[rows,"counts"],"acceptance"->A,"acceptGridCounts"->ac,"nearBalancePairs"->nb,"lostProposalBins"->lp,"lostAcceptanceBins"->la,"lostRejectionBins"->lr,"nearProposalGridBoundaries"->Total[Lookup[rows,"near"]],"nearAcceptanceGridBoundaries"->ng|>];
 {rows,public}];
MhKernel[t_,q_]:=Catch[mh[t,q][[2]],mcmcFailure];
open[seed_]:=Module[{u=MathKit`ContinuousProbability`OpenUniform[seed]},need[ListQ[u]&&Length[u]==2];u[[2]]];
visits[p_,states_]:=Module[{v=Table[Count[states,i],{i,0,Length[p]-1}]},<|"visits"->v,"unvisitedPositiveStates"->Select[Range[0,Length[p]-1],stored[p[[#+1]]]>0&&v[[#+1]]==0&]|>];
MhSample[target_,proposal_,start0_,seed0_,steps0_]:=Catch[Module[{r=mh[target,proposal],p,rows,ac,start,seed=count[seed0,0,M-1],steps=count[steps0,0,8192],states,proposals={},accepted={},acceptCount=0,moveCount=0,u,j,ok},
 rows=r[[1]];p=r[[2]]["target"];ac=r[[2]]["acceptGridCounts"];start=count[start0,0,Length[p]-1]+1;need[stored[p[[start]]]>0];states={start-1};
 Do[u=open[seed];j=choose[rows[[start]]["edges"],u];seed=open[u];ok=seed<ac[[start,j]];AppendTo[proposals,j-1];AppendTo[accepted,ok];If[ok,acceptCount++;If[j!=start,moveCount++];start=j];AppendTo[states,start-1],{steps}];
 Join[<|"states"->states,"proposals"->proposals,"accepted"->accepted,"acceptCount"->acceptCount,"moveCount"->moveCount,"seed"->seed|>,visits[p,states]]],mcmcFailure];
conditional[w_]:=If[AnyTrue[w,stored[#]>0&],dist[w],Null];
gibbs[joint_]:=Module[{m,n,W,p,rows,cols,K,G,lost=0,near=0,a,public},need[ListQ[joint]&&1<=Length[joint]<=8&&ListQ[First[joint]]];m=Length[joint];n=count[Length[First[joint]],1,8];need[m n<=32];W=weights[#,n]& /@ joint;p=dist[Flatten[W]]["p"];rows=conditional /@ W;cols=conditional /@ Transpose[W];K=G=ConstantArray[0.,{m n,m n}];
 Do[If[r=!=Null,near+=r["near"];lost+=Total[MapThread[Boole[stored[#1]>0&&#2==0]&,{r["p"],r["counts"]}]]],{r,Join[rows,cols]}];
 Do[a=(i-1)n+j;If[stored[p[[a]]]==0,K[[a,a]]=G[[a,a]]=1.;Continue[]];
 Do[K[[a,(u-1)n+j]]+=.5 cols[[j]]["p"][[u]];G[[a,(u-1)n+j]]+=N[cols[[j]]["counts"][[u]]/(2 M)],{u,m}];
 Do[K[[a,(i-1)n+v]]+=.5 rows[[i]]["p"][[v]];G[[a,(i-1)n+v]]+=N[rows[[i]]["counts"][[v]]/(2 M)],{v,n}],{i,m},{j,n}];
 public=Join[inspect[p,K,G],<|"shape"->{m,n},"conditionalY"->(If[#===Null,Null,#["p"]]& /@ rows),"conditionalX"->(If[#===Null,Null,#["p"]]& /@ cols),
 "conditionalYGridCounts"->(If[#===Null,Null,#["counts"]]& /@ rows),"conditionalXGridCounts"->(If[#===Null,Null,#["counts"]]& /@ cols),"lostConditionalBins"->lost,"nearConditionalGridBoundaries"->near|>];{rows,cols,public}];
GibbsKernel[joint_]:=Catch[gibbs[joint][[3]],mcmcFailure];
GibbsSample[joint_,start0_,seed0_,steps0_]:=Catch[Module[{r=gibbs[joint],rows,cols,p,n,start,seed=count[seed0,0,M-1],steps=count[steps0,0,8192],states,updates={},moveCount=0,i,j,u,next},
 {rows,cols}=r[[1;;2]];p=r[[3]]["target"];n=r[[3]]["shape"][[2]];start=count[start0,0,Length[p]-1];need[stored[p[[start+1]]]>0];states={start};
 Do[{i,j}=QuotientRemainder[start,n];u=open[seed];seed=open[u];If[u<M/2,AppendTo[updates,0];i=choose[cols[[j+1]]["edges"],seed]-1,AppendTo[updates,1];j=choose[rows[[i+1]]["edges"],seed]-1];next=i n+j;If[next!=start,moveCount++];start=next;AppendTo[states,start],{steps}];
 Join[<|"states"->states,"coordinates"->(QuotientRemainder[#,n]& /@ states),"updates"->updates,"moveCount"->moveCount,"seed"->seed|>,visits[p,states]]],mcmcFailure];
rejection[target_,proposal_]:=Module[{w=weights[target],p,q,ratios,env,a,ac,grid,lost},p=dist[w]["p"];q=dist[weights[proposal,Length[w]]];need[And@@MapThread[stored[#1]==0||stored[#2]>0&,{p,q["p"]}]];
 ratios=MapThread[If[stored[#1]==0,0.,N[stored[#1]/stored[#2]]]&,{p,q["p"]}];env=Max[ratios];a=N[(stored /@ ratios)/stored[env]];ac=threshold /@ a;grid=N[Total[q["counts"] ac]/M^2];lost=Total[MapThread[Boole[stored[#1]>0&&(#2==0||#3==0)]&,{p,q["counts"],ac}]];
 {q,ac,<|"target"->p,"proposal"->q["p"],"proposalGridCounts"->q["counts"],"envelope"->env,"idealAcceptance"->1/env,"acceptance"->a,"acceptGridCounts"->ac,"gridAcceptance"->grid,"lostTargetBins"->lost,"nearProposalGridBoundaries"->q["near"],"nearAcceptanceGridBoundaries"->Count[nearGrid /@ a,True]|>}];
RejectionReference[t_,q_]:=Catch[rejection[t,q][[3]],mcmcFailure];
RejectionSamples[t_,q_,seed0_,n0_,budget0_]:=Catch[Module[{r=rejection[t,q],seed=count[seed0,0,M-1],n=count[n0,0,8192],budget=count[budget0,0,8192],initial,attempts=0,values={},u,j,complete},initial=seed;
 While[Length[values]<n&&attempts<budget,u=open[seed];j=choose[r[[1]]["edges"],u];seed=open[u];attempts++;If[seed<r[[2,j]],AppendTo[values,j-1]]];complete=Length[values]==n;
 <|"complete"->complete,"values"->If[complete,values,{}],"seed"->If[complete,seed,initial],"attempts"->attempts,"acceptedBeforeExhaustion"->Length[values]|>],mcmcFailure];
ints[a_,n_,hi_]:=(need[ListQ[a]&&Length[a]==n];count[#,0,hi]& /@ a);
ExactKernelCertificate[target_,kernel_,denominator_]:=Catch[Module[{n,p,d,K,b,v},need[ListQ[target]];n=count[Length[target],1,32];p=ints[target,n,2^20];d=count[denominator,1,2^24];need[AnyTrue[p,#>0&]&&ListQ[kernel]&&Length[kernel]==n];K=ints[#,n,d]& /@ kernel;need[AllTrue[K,Total[#]==d&]];
 b=Max[Flatten[Table[Abs[p[[i]] K[[i,j]]-p[[j]] K[[j,i]]],{i,n},{j,n}]]];v=Max[Table[Abs[Total[p K[[All,i]]]-p[[i]] d],{i,n}]];
 <|"detailedBalance"->(b==0),"invariant"->(v==0),"maxBalanceNumerator"->b,"maxInvarianceNumerator"->v|>],mcmcFailure];
ExactMhAcceptance[target_,proposal_,i0_,j0_]:=Catch[Module[{n,w,q,R,i,j,num,den,g},need[ListQ[target]];n=count[Length[target],1,32];w=ints[target,n,4096];need[ListQ[proposal]&&Length[proposal]==n];q=ints[#,n,4096]& /@ proposal;R=Total /@ q;need[AllTrue[R,#>0&]];
 i=count[i0,0,n-1]+1;j=count[j0,0,n-1]+1;need[w[[i]]>0];If[q[[i,j]]==0||w[[j]]==0,Return[{0,1}]];num=w[[j]] q[[j,i]] R[[i]];den=w[[i]] q[[i,j]] R[[j]];If[num>=den,Return[{1,1}]];g=GCD[num,den];{num/g,den/g}],mcmcFailure];
McmcDiagnostics[values_,burn0_,lag0_,thin0_:1]:=Catch[Module[{Nn,a,burn,thin,x,n,lag,m,d,den,rho,tau=1,used=0,exhausted=True,pair},
 need[ListQ[values]];Nn=count[Length[values],2,8193];a=realnum[#,-10^6,10^6]& /@ values;need[AllTrue[a,stored[#]==0||Abs[stored[#]]>=2^-200&]];
 burn=count[burn0,0,Nn-2];thin=count[thin0,1,Nn];x=stored /@ a[[burn+1;;All;;thin]];n=count[Length[x],2,8193];lag=count[lag0,0,Min[256,n-1]];
 m=Total[x]/n;d=x-m;den=Total[d^2];If[den==0,Return[<|"burnIn"->burn,"thin"->thin,"count"->n,"mean"->N[m],"variance"->0.,"autocorrelation"->ConstantArray[Null,lag+1],"tau"->Null,"ess"->Null,"usedLags"->0,"windowExhausted"->False,"negativeCorrelation"->False,"constant"->True|>]];
 rho=Table[Total[d[[1;;n-i]] d[[1+i;;n]]]/den,{i,0,lag}];
 Do[pair=rho[[i+1]]+rho[[i+2]];If[pair<=0,exhausted=False;Break[]];tau+=2 pair;used=i+1,{i,1,lag-1,2}];
 <|"burnIn"->burn,"thin"->thin,"count"->n,"mean"->N[m],"variance"->N[den/(n-1)],"autocorrelation"->N[rho],"tau"->If[lag<2,Null,N[tau]],"ess"->If[lag<2,Null,N[n/tau]],"usedLags"->used,"windowExhausted"->exhausted,"negativeCorrelation"->AnyTrue[rho,#<0&],"constant"->False|>],mcmcFailure];
End[];
EndPackage[];
