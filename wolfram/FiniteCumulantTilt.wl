BeginPackage["FiniteCumulantTilt`"];
FiniteCumulant::usage="FiniteCumulant[values,weights,theta] general bounded finite support cumulant/tilt.";
FiniteTiltForMean::usage="FiniteTiltForMean[values,weights,target] bounded numerical inverse tilt and convex dual.";
Begin["`Private`"];
tag=Unique["TiltError"];eps=2.^-52;minTheta=1.*^-140;
fail[s_]:=Throw[Failure["TiltDomain",<|"MessageTemplate"->s|>],tag];
bounded[x_,a_,b_]:=If[IntegerQ[x]&&a<=x<=b,x,fail["bounded integer"]];
exact[x_]:=If[IntegerQ[x],x,SetPrecision[x,Infinity]];
same[x_,y_]:=exact[x]===exact[y];
real[x_,a_,b_]:=Module[{y},If[!(IntegerQ[x]||(MachineNumberQ[x]&&Head[x]===Real))||!TrueQ[exact[a]<=exact[x]<=exact[b]],fail["bounded finite real"]];y=N[x,MachinePrecision];If[!TrueQ[exact[a]<=exact[y]<=exact[b]],fail["bounded finite real"]];y];
csum[xs_]:=Module[{s=0.,c=0.,t},Do[t=s+v;c+=If[Abs[s]>=Abs[v],(s-t)+v,(v-t)+s];s=t,{v,xs}];s+c];
prepare[values_,weights_]:=Module[{m=<||>,x,w,xs,ws,total,num,mean,g,span,limit,z},
 If[!ListQ[values]||!ListQ[weights]||Length[values]!=Length[weights]||!(1<=Length[values]<=64),fail["1..64 support entries"]];
 Do[x=bounded[values[[j]],-1000,1000];w=bounded[weights[[j]],0,1000000];If[w!=0,AssociateTo[m,x->(Lookup[m,x,0]+w)]],{j,Length[values]}];
 If[Length[m]==0,fail["positive total weight"]];xs=Sort[Keys[m]];ws=Lookup[m,xs];total=Total[ws];num=xs.ws;mean=N[num/total,MachinePrecision];g=GCD[num,total];span=N[Last[xs]-First[xs],MachinePrecision];limit=If[same[span,0.],64.,Min[64.,500./span]];z=N[(xs total-num)/total,MachinePrecision];
 <|"xs"->xs,"ws"->ws,"total"->total,"num"->num,"mean"->mean,"span"->span,"limit"->limit,"rational"->{Quotient[num,g],Quotient[total,g]},"z"->z|>];
(* Stable machine series rather than relying on unavailable expm1/log1p symbols. *)
expm1[u_]:=Module[{term=u,s=u},If[Abs[u]>.5,Return[Exp[u]-1.]];If[Abs[u]<eps/4,Return[u]];Do[term*=u/k;s+=term,{k,2,28}];s];
log1p[u_]:=Module[{term=u,s=u},If[Abs[u]>.5,Return[Log[1.+u]]];If[Abs[u]<eps/4,Return[u]];Do[term*=-u;s+=term/k,{k,2,80}];s];
expResidual[u_]:=Module[{term=u*u/2.,s},If[Abs[u]>.5,Return[expm1[u]-u]];If[Abs[u]<eps/4,Return[term]];s=term;Do[term*=u/k;s+=term,{k,3,28}];s];
klFactor[u_]:=Module[{term=u*u/2.,s},If[Abs[u]>.5,Return[Exp[u] u-expm1[u]]];If[Abs[u]<eps/4,Return[term]];s=term;Do[term*=u/k;s+=(k-1) term,{k,3,28}];s];
evaluate[p_,theta0_]:=Module[{theta=real[theta0,-p["limit"],p["limit"]],xs=p["xs"],ws=p["ws"],total=p["total"],num=p["num"],mean=p["mean"],z=p["z"],anchor,anchorBase,d,t,m,normalized,den,probabilities,anchorOffset,variance,delta,centered,shift,logs,lognorm,cgf,tilted,rate,logprobs},
 If[!same[theta,0.]&&exact[Abs[theta]]<exact[minTheta],fail["nonzero tilt under-resolution"]];
 anchor=If[exact[theta]>=0,Last[xs],First[xs]];anchorBase=N[(anchor total-num)/total,MachinePrecision];d=xs-anchor;t=theta z;m=theta anchorBase;
 normalized=ws Exp[theta d];den=csum[normalized];probabilities=normalized/den;anchorOffset=csum[normalized d]/den;variance=csum[normalized (d-anchorOffset)^2]/den;
 If[m<=32.,delta=csum[ws (expResidual/@t)]/total;centered=log1p[delta];shift=csum[ws z (expm1/@t)]/total/(1.+delta);logs=t-centered,
 lognorm=Log[den/total];centered=m+lognorm;shift=anchorBase+anchorOffset;logs=theta d-lognorm];
 cgf=theta mean+centered;tilted=If[!same[theta,0.]&&Abs[anchorOffset]<.25 p["span"],anchor+anchorOffset,mean+shift];
 rate=csum[ws (klFactor/@logs)]/total;logprobs=Table[If[probabilities[[j]]>=.5,-log1p[csum[Delete[normalized,j]]/normalized[[j]]],Log[N[ws[[j]]/total,MachinePrecision]]+logs[[j]]],{j,Length[ws]}];
 If[!(And@@Map[NumberQ,Join[{centered,cgf,shift,tilted,variance,rate},probabilities,logprobs]])||Min[centered,variance,rate]<0,fail["numerical tilt unresolved"]];
 <|"support"->xs,"weights"->ws,"baseMean"->mean,"baseMeanRational"->p["rational"],"theta"->theta,"thetaLimit"->p["limit"],"centeredCgf"->centered,"cgf"->cgf,"cgfRelativeResolved"->TrueQ[Abs[cgf]>1024 eps (Abs[theta mean]+centered)],"mean"->tilted,"meanShift"->shift,"meanRelativeResolved"->TrueQ[Abs[tilted]>1024 eps (Abs[mean]+Abs[shift])],"variance"->variance,"rate"->rate,"probabilities"->probabilities,"logProbabilities"->logprobs,"anchor"->anchor,"anchorOffset"->anchorOffset|>];
FiniteCumulant[values_,weights_,theta_]:=Catch[evaluate[prepare[values,weights],theta],tag];
FiniteTiltForMean[values_,weights_,target0_]:=Catch[Module[{p=prepare[values,weights],target=real[target0,-1000.,1000.],lx,hx,tol,shift,empty,w,near,diff,lo,hi,dl,du,best=Null,err=Infinity,iterations=0,mid,state,residual},
 lx=First[p["xs"]];hx=Last[p["xs"]];tol=128 eps Max[1,p["span"]];shift=N[exact[target]-p["num"]/p["total"],MachinePrecision];
 empty[status_]:=<|"status"->status,"target"->target,"theta"->Null,"rate"->Null,"meanResidual"->Null,"meanTolerance"->tol,"bracket"->Null|>;
 If[exact[target]<lx||exact[target]>hx,Return[empty["outside-support"]]];
 If[exact[target]===p["num"]/p["total"],Return[Join[empty["base-mean"],<|"theta"->0.,"rate"->0.,"meanResidual"->0.,"bracket"->{0.,0.},"state"->evaluate[p,0.]|>]]];
 If[exact[target]===lx||exact[target]===hx,w=If[exact[target]===lx,First[p["ws"]],Last[p["ws"]]];
 Return[Join[empty["endpoint"],<|"direction"->If[exact[target]===lx,-1,1],"rate"->log1p[N[(p["total"]-w)/w,MachinePrecision]],"meanResidual"->0.|>]]];
 If[Abs[shift]<=tol||Min[target-lx,hx-target]<=tol,Return[empty["unresolved-target"]]];
 near=Abs[shift]>.25 p["span"];diff[s_]:=If[near,s["anchorOffset"]-(target-s["anchor"]),s["meanShift"]-shift];
 {lo,hi}=If[shift>0,{0.,p["limit"]},{-p["limit"],0.}];dl=diff[evaluate[p,lo]];du=diff[evaluate[p,hi]];
 If[dl>tol||du< -tol,Return[empty["tilt-limit"]]];If[Abs[dl]<=tol||Abs[du]<=tol,Return[empty["unresolved-target"]]];
 Do[iterations=k;mid=lo+(hi-lo)/2.;If[same[mid,lo]||same[mid,hi],Break[]];state=evaluate[p,mid];residual=diff[state];
 If[Abs[residual]<err,best=state;err=Abs[residual]];If[same[residual,0.],lo=hi=mid;Break[]];If[residual<0,lo=mid,hi=mid];If[hi-lo<=8 eps Max[Abs[lo],Abs[hi]],Break[]],{k,160}];
 If[best===Null||err>tol,Return[empty["unresolved-target"]]];
 Join[empty["resolved"],<|"theta"->best["theta"],"rate"->best["rate"],"meanResidual"->err,"bracket"->{Min[lo,best["theta"]],Max[hi,best["theta"]]},"iterations"->iterations,"state"->best|>]],tag];
End[];EndPackage[];
