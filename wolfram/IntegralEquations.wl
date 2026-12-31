(* Source-only second-kind trapezoid Nyström and causal triangular solve. *)
Get[FileNameJoin[{DirectoryName[$InputFileName],"PivotedFactorizations.wl"}]];
ClearAll[fredholmTrapezoid,volterraTrapezoid,ieStored,ieNeed,ieReal,ieAmp,ieNorm,ieRowNorm,ieRead,ieTerms,ieFailure,ieFactorSolve,ieCondition,ieDiagnostics];
ieStored[x_]:=If[Head[x]===Real,SetPrecision[x,Infinity],x];
ieNeed[q_]:=If[!TrueQ[q],Throw[$Failed,"integralEquations"]];
ieReal[x_,a_,b_]:=Module[{v},ieNeed[MemberQ[{Integer,Rational,Real},Head[x]]&&TrueQ[ieStored[a]<=ieStored[x]<=ieStored[b]]];v=N[x,MachinePrecision];ieNeed[MachineNumberQ[v]&&Head[v]===Real&&TrueQ[ieStored[a]<=ieStored[v]<=ieStored[b]]&&TrueQ[ieStored[x]==0||ieStored[v]!=0]];v];
ieAmp[x_,lim_]:=Module[{v=ieReal[x,-lim,lim]},ieNeed[ieStored[v]==0||Abs[ieStored[v]]>=ieStored[1.*^-100]];v];
ieNorm[v_]:=Max[0,Sequence@@(Abs[ieStored[#]]& /@ v)];
ieRowNorm[A_]:=Max[Total[Abs[ieStored[#]]& /@ #]& /@ A];
ieRead[kernel_,forcing_,tt0_,lam0_,causal_]:=Module[{tt=ieReal[tt0,1/16,16],lam=ieAmp[lam0,64],nn,f,kk,den,h,nums,bb,aa,nodes},
 ieNeed[ListQ[kernel]&&ListQ[forcing]&&Length[kernel]==Length[forcing]];nn=Length[forcing]-1;ieNeed[2<=nn<=If[causal,256,64]];f=ieAmp[#,1.*^100]& /@ forcing;ieNeed[And@@Table[ListQ[kernel[[i]]]&&Length[kernel[[i]]]==If[causal,i,nn+1],{i,nn+1}]];
 kk=Map[ieStored[ieAmp[#,64]]&,kernel,{2}];den=2 nn;h=N[ieStored[tt]/nn];nums=Table[If[causal&&i==1,0,ieStored[lam]ieStored[tt]kk[[i,j]]If[j==1||j==If[causal,i,nn+1],1,2]],{i,nn+1},{j,If[causal,i,nn+1]}];
 bb=N[nums/den];aa=Table[N[(If[i==j,den,0]-nums[[i,j]])/den],{i,nn+1},{j,Length[nums[[i]]]}];nodes=N[Table[i ieStored[tt]/nn,{i,0,nn}]];
 <|"N"->nn,"T"->tt,"lambda"->lam,"f"->f,"den"->den,"h"->h,"numerators"->nums,"B"->bb,"A"->aa,"nodes"->nodes|>];
ieTerms[g_,i_,u_,stop_]:=Total[Table[g["numerators"][[i,j]]ieStored[u[[j]]],{j,stop}]];
ieFailure[q_]:=<|"resolved"->False,"reason"->q|>;
ieFactorSolve[f_,b_]:=Module[{n=Length[b],y={},x},Do[AppendTo[y,N[ieStored[b[[f["permutation"][[i]]+1]]]-Total[(ieStored /@ Take[f["L"][[i]],i-1])(ieStored /@ y)]]],{i,n}];x=ConstantArray[0.,n];Do[x[[i]]=N[(ieStored[y[[i]]]-Total[(ieStored /@ Drop[f["U"][[i]],i])(ieStored /@ Drop[x,i])])/ieStored[f["U"][[i,i]]]],{i,n,1,-1}];x];
ieCondition[A_,f_]:=Module[{n=Length[A],cols},cols=Table[ieFactorSolve[f,N[UnitVector[n,j]]],{j,n}];N[ieRowNorm[Map[N[ieStored[#]/ieStored[f["scale"]]]&,A,{2}]]ieRowNorm[Transpose[cols]]]];
ieDiagnostics[g_,u_,metric_,kind_,parent_,weakIterations_:0]:=Module[{ind,corr,res,xx,ri,q,an,scale,back,cs,rel,cn,vis,contraction,err,unresolved},
 If[!AllTrue[u,NumberQ[#]&&Abs[ieStored[#]]<=10^110&],Return[ieFailure["solution range unresolved"]]];ind=N[64 Length[u] 2^-52 ieStored[metric]];If[!TrueQ[ieStored[ind]<=10^-3],Return[ieFailure["conditioning unresolved"]]];
 xx=Table[ieTerms[g,i,u,Length[g["numerators"][[i]]]],{i,Length[u]}];corr=N[xx/g["den"]];res=N[(g["den"]((ieStored /@ u)-(ieStored /@ g["f"]))-xx)/g["den"]];ri=ieNorm[res];q=Max[Total[Abs[#]]& /@ g["numerators"]]/g["den"];an=ieRowNorm[g["A"]];scale=an ieNorm[u]+ieNorm[g["f"]];back=If[scale==0,0.,N[ri/scale]];cs=Max[ieNorm[u],ieNorm[g["f"]],ieNorm[corr]];rel=If[cs==0,0.,N[ri/cs]];
 If[!TrueQ[ieStored[back]<=64 Length[u]2^-52&&ieStored[rel]<=10^-7],Return[ieFailure["discrete quadrature residual unresolved"]]];
 cn=ieNorm[corr];vis=If[cn==0,0.,N[ieNorm[(ieStored /@ u)-(ieStored /@ g["f"])-(ieStored /@ corr)]/cn]];contraction=q<1-64 Length[u]2^-52;err=N[ri ieStored[metric]/an];unresolved=If[ieStored[err]==0,0,Count[u,_?(Abs[ieStored[#]]<=10^6 ieStored[err]&)]];
 <|"resolved"->True,"nodes"->g["nodes"],"step"->g["h"],"values"->u,"correction"->corr,"residual"->res,"residualInfinity"->N[ri],"backwardResidual"->back,"relativeResidual"->rel,"correctionVisibility"->vis,"correctionVisible"->TrueQ[ieStored[vis]<=10^-6],"contractionQ"->N[q],"contractiveErrorIndicator"->If[contraction,N[ri/(1-q)],Null],"conditionMetric"->metric,"conditionMetricKind"->kind,"conditionIndicator"->ind,"absoluteErrorIndicator"->err,"pointwiseUnresolvedCount"->unresolved,"parentBackwardError"->parent,"weakIterations"->weakIterations,"matrix"->g["A"],"weightedKernel"->g["B"]|>];
fredholmTrapezoid[kernel_,forcing_,tt_:1,lam_:1]:=Catch[Module[{g=ieRead[kernel,forcing,tt,lam,False],s,z,u,metric,q},s=ieNorm[g["f"]];If[s==0,s=1];If[AllTrue[Flatten[g["numerators"]],#==0&],Return[ieDiagnostics[g,g["f"],1.,"exact-identity",Null]]];
 q=Max[Total[Abs[#]]& /@ g["numerators"]]/g["den"];If[q<=2^-32,u=g["f"];Do[u=Table[N[ieStored[g["f"][[i]]]+ieTerms[g,i,u,g["N"]+1]/g["den"]],{i,g["N"]+1}],{3}];Return[ieDiagnostics[g,u,N[(1+q)/(1-q)],"weak-contraction-infinity-bound-indicator",Null,3]]];
 z=SolvePivotedLU[g["A"],N[(ieStored /@ g["f"])/s]];If[!AssociationQ[z],Return[ieFailure["pivoted LU unresolved"]]];u=N[s(ieStored /@ z["coefficients"])];metric=ieCondition[g["A"],z["factor"]];ieDiagnostics[g,u,metric,"estimated-infinity-condition",z["backwardError"]]],"integralEquations"];
volterraTrapezoid[kernel_,forcing_,tt_:1,lam_:1]:=Catch[Module[{g=ieRead[kernel,forcing,tt,lam,True],u={},bounds={},maxBound=0,piv,mass,noRow,val,rb,metric},
 Do[piv=ieStored[g["A"][[i,i]]];mass=1+Abs[ieStored[g["B"][[i,i]]]];If[!TrueQ[Abs[piv]>64 2^-52 mass],Throw[ieFailure["triangular diagonal unresolved"],"integralEquations"]];
 noRow=AllTrue[g["numerators"][[i]],#==0&];val=If[noRow,g["f"][[i]],N[(g["den"]ieStored[g["f"][[i]]]+ieTerms[g,i,u,i-1])/g["den"]/piv]];
 If[!NumberQ[val]||!TrueQ[Abs[ieStored[val]]<=10^110],Throw[ieFailure["solution range unresolved"],"integralEquations"]];AppendTo[u,val];rb=N[(1+Total[Table[Abs[ieStored[g["B"][[i,j]]]]ieStored[bounds[[j]]],{j,i-1}]])/Abs[piv]];If[!NumberQ[rb]||!TrueQ[ieStored[rb]<=10^13],Throw[ieFailure["inverse bound unresolved"],"integralEquations"]];AppendTo[bounds,rb];maxBound=Max[maxBound,ieStored[rb]],{i,g["N"]+1}];
 metric=N[ieRowNorm[g["A"]]maxBound];ieDiagnostics[g,u,metric,"triangular-infinity-condition-indicator",Null]],"integralEquations"];
