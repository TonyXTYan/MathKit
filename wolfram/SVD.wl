(* Bounded one-sided Jacobi SVD and related real numerical references. *)
BeginPackage["MathKit`SVD`"];
SmallSVD::usage="SmallSVD[a,rankTolerance] returns retained U, full V and singular values.";
TruncatedSVD::usage="TruncatedSVD[a,k,rankTolerance] reconstructs the retained rank-k matrix.";
SmallPrincipalComponents::usage="SmallPrincipalComponents[samples,k,rankTolerance] returns centered PCA.";
LeastSquaresFit::usage="LeastSquaresFit[a,b,rankTolerance] uses the retained singular subspace.";
LeastSquaresStep::usage="LeastSquaresStep[a,b,beta,learningRate] takes a checked gradient step.";
Begin["`Private`"];
require[q_] := If[!TrueQ[q],Throw[$Failed,invalid]];
finiteQ[x_] := NumberQ[x]&&TrueQ[Im[x]==0];
finite[x_] := (require[finiteQ[x]];x);
(* Public magnitude/scale and rank/safe-step predicates are discrete, not
   approximate comparison tolerances. Compare the stored binary values. *)
value[x_] := Module[{v=N[x],limit=stored[1.*^100]},
 require[finiteQ[v]&&TrueQ[Abs[stored[x]]<=limit]&&TrueQ[Abs[stored[v]]<=limit]];v];
vector[x_,n_] := (require[ListQ[x]&&Length[x]==n];value/@x);
matrix[a_] := Module[{m,n},require[ListQ[a]&&1<=Length[a]<=128&&ListQ[First[a]]];
 m=Length[a];n=Length[First[a]];require[1<=n<=8&&n<=m];vector[#,n]&/@a];
tol[t_] := Module[{v=N[t],lo=stored[1.*^-12],hi=stored[1.*^-2]},
 require[finiteQ[v]&&TrueQ[lo<=stored[t]<=hi]&&TrueQ[lo<=stored[v]<=hi]];v];
count[k_,n_] := require[IntegerQ[k]&&0<=k<=n];
ksum[v_] := Module[{s=0.,c=0.,t},Do[t=s+x;c=c+If[Abs[s]>=Abs[x],(s-t)+x,(x-t)+s];s=t,{x,v}];finite[s+c]];
stored[x_] := If[InexactNumberQ[x],SetPrecision[x,Infinity],x];
rounded[x_] := finite[N[x,MachinePrecision]];
criticalProduct[a_,b_] := Module[{p=stored[a] stored[b]},
 require[p==0||Abs[p]>=2^-968];p];
preciseDot[a_,b_] := Total[MapThread[criticalProduct,{a,b}]];
expandedDot[a_,b_] := rounded[preciseDot[a,b]];
covarianceEntry[u_,v_,su_,sv_,m_] := rounded[(m preciseDot[u,v]-criticalProduct[su,sv])/(m (m-1))];
anchor[col_] := Module[{lo=Min[stored/@col],hi=Max[stored/@col]},
 If[(lo>0&&lo>=hi/2)||(hi<0&&-hi>=-lo/2),First[col],0.]];

dot[a_,b_] := ksum[MapThread[Times,{a,b}]];
norm[x_] := Module[{m},If[Length[x]==0,Return[0.]];m=Max[Abs[x]];If[m==0,0.,m Sqrt[Total[(x/m)^2]]]];
maxabs[a_] := Max[Abs[Flatten[a]]];
orth[c_] := If[Length[c]==0,0.,Max[Flatten[Table[Abs[dot[c[[i]],c[[j]]]-Boole[i==j]],{i,Length[c]},{j,i}]]]];
decompose[a_,rt_] := Module[{m,n,scale,b,v,frob,tiny,sweeps=-1,changed,alpha,beta,gamma,tau,t,cc,ss,u,w,
 ordered,singular,rank,left={},right={},i,k,sign,errors,residual,full},
 {m,n}=Dimensions[a];scale=maxabs[a];require[stored[scale]==0||stored[scale]>=stored[1.*^-100]];
 b=Transpose[If[stored[scale]==0,ConstantArray[0.,{m,n}],a/scale]];v=N[IdentityMatrix[n]];
 frob=norm[Flatten[b]];tiny=10.^-14 frob;
 Do[changed=False;
  Do[alpha=dot[b[[p]],b[[p]]];beta=dot[b[[q]],b[[q]]];gamma=dot[b[[p]],b[[q]]];
   If[Sqrt[alpha]<=tiny||Sqrt[beta]<=tiny||Abs[gamma]<=10.^-14 Sqrt[alpha] Sqrt[beta],Continue[]];
   tau=(beta-alpha)/(2 gamma);t=If[tau<0,-1.,1.]/(Abs[tau]+norm[{1.,tau}]);cc=1/norm[{1.,t}];ss=cc t;
   u=b[[p]];w=b[[q]];b[[p]]=cc u-ss w;b[[q]]=ss u+cc w;
   u=v[[p]];w=v[[q]];v[[p]]=cc u-ss w;v[[q]]=ss u+cc w;changed=True,
   {p,1,n},{q,p+1,n}];
  If[!changed,sweeps=sweep;Break[]],{sweep,0,63}];
 require[sweeps>=0];
 ordered=SortBy[Table[{i,norm[b[[i]]]},{i,n}],{(-#[[2]])&,First}];
 singular=finite[#[[2]] scale]&/@ordered;rank=Count[ordered,q_/;TrueQ[stored[q[[2]]]>stored[rt ordered[[1,2]]]]];
 Do[i=q[[1]];k=First[FirstPosition[Abs[v[[i]]],Max[Abs[v[[i]]]]]];sign=If[v[[i,k]]<0,-1.,1.];
  AppendTo[right,sign v[[i]]];If[Length[left]<rank,AppendTo[left,sign b[[i]]/q[[2]]]],{q,ordered}];
 errors=Flatten[Table[a[[i,j]]-ksum[Table[left[[k,i]] singular[[k]] right[[k,j]],{k,rank}]],{i,m},{j,n}]];
 residual=norm[errors];full=norm[Flatten[a]];
 <|"singularValues"->singular,"rank"->rank,"rankThreshold"->rt First[singular],"conditionEstimate"->If[rank==0,Null,First[singular]/singular[[rank]]],
 "left"->Table[Table[left[[k,i]],{k,rank}],{i,m}],"right"->Transpose[right],"sweeps"->sweeps,
 "residualNorm"->finite[residual],"relativeResidual"->If[full==0,0.,residual/full],
 "orthogonalityError"->Max[orth[left],orth[right]]|>];
SmallSVD[a_,rankTolerance_:10.^-12] := Catch[decompose[matrix[a],tol[rankTolerance]],invalid];
reconstruct[s_,m_,n_,k_] := Table[ksum[Table[s["left"][[i,p]] s["singularValues"][[p]] s["right"][[j,p]],{p,k}]],{i,m},{j,n}];
TruncatedSVD[a_,k_,rankTolerance_:10.^-12] := Catch[Module[{x=matrix[a],m,n,s,used,approx,residual,full},
 {m,n}=Dimensions[x];count[k,n];s=decompose[x,tol[rankTolerance]];used=Min[k,s["rank"]];
 approx=reconstruct[s,m,n,used];residual=norm[Flatten[x-approx]];full=norm[Flatten[x]];
 <|"matrix"->approx,"rank"->s["rank"],"componentsUsed"->used,"singularValues"->s["singularValues"],
 "residualNorm"->residual,"relativeResidual"->If[full==0,0.,residual/full],"tailEnergy"->ksum[Drop[s["singularValues"],used]^2]|>],invalid];
SmallPrincipalComponents[a_,k_,rankTolerance_:10.^-12] := Catch[Module[{x=matrix[a],m,n,ref,offsets,oc,totals,delta,mean,centred,s,used,covariance,variance,total,scores,projected,recon},
 {m,n}=Dimensions[x];count[k,n];require[m>=2];ref=anchor/@Transpose[x];
 offsets=(#-ref)&/@x;oc=Transpose[offsets];totals=Total[stored/@#]&/@oc;
 delta=rounded[#/m]&/@totals;mean=MapThread[rounded[stored[#1]+stored[#2]]&,{ref,delta}];
 centred=(#-delta)&/@offsets;s=decompose[centred,tol[rankTolerance]];used=Min[k,s["rank"]];
 covariance=Table[covarianceEntry[oc[[i]],oc[[j]],totals[[i]],totals[[j]],m],{i,n},{j,n}];
 variance=s["singularValues"]^2/(m-1);total=ksum[variance];
 scores=Table[expandedDot[centred[[i]],s["right"][[All,j]]],{i,m},{j,used}];
 projected=Table[expandedDot[scores[[i]],Take[s["right"][[j]],used]],{i,m},{j,n}];
 recon=If[used==n,x,Table[rounded[stored[ref[[j]]]+stored[delta[[j]]]+stored[projected[[i,j]]]],{i,m},{j,n}]];
 <|"mean"->mean,"covariance"->covariance,"explainedVariance"->variance,
 "explainedVarianceRatio"->If[total==0,ConstantArray[0.,n],variance/total],"components"->s["right"],
 "rank"->s["rank"],"componentsUsed"->used,"scores"->scores,"reconstructed"->recon,
 "residualNorm"->norm[Flatten[centred-projected]],"zeroVariance"->(maxabs[centred]==0),"orthogonalityError"->s["orthogonalityError"]|>],invalid];
LeastSquaresFit[a_,b_,rankTolerance_:10.^-12] := Catch[Module[{x=matrix[a],y,s,weights,coeff,fits,fitted,residualExact,residual},
 y=vector[b,Length[x]];s=decompose[x,tol[rankTolerance]];
 weights=Table[rounded[preciseDot[s["left"][[All,k]],y]/stored[s["singularValues"][[k]]]],{k,s["rank"]}];
 coeff=Table[expandedDot[weights,Take[r,s["rank"]]],{r,s["right"]}];
 fits=preciseDot[#,coeff]&/@x;fitted=rounded/@fits;residualExact=(stored/@y)-fits;residual=rounded/@residualExact;
 <|"coefficients"->coeff,"fitted"->fitted,"residual"->residual,"residualNorm"->norm[residual],
 "normalResidual"->(expandedDot[#,residualExact]&/@Transpose[x]),"rank"->s["rank"],"singularValues"->s["singularValues"]|>],invalid];
LeastSquaresStep[a_,b_,beta_,learningRate_] := Catch[Module[{x=matrix[a],m,n,y,w,eta,residualExact,residual,gradient,next,new,curvature,safe,scale},
 {m,n}=Dimensions[x];y=vector[b,m];w=vector[beta,n];scale=maxabs[x];require[stored[scale]==0||stored[scale]>=stored[1.*^-100]];
 eta=finite[N[learningRate]];require[stored[eta]>=0];residualExact=(preciseDot[#,w]&/@x)-(stored/@y);residual=rounded/@residualExact;
 gradient=rounded[preciseDot[#,residualExact]/m]&/@Transpose[x];
 next=MapThread[rounded[stored[#1]-criticalProduct[eta,#2]]&,{w,gradient}];new=rounded/@((preciseDot[#,next]&/@x)-(stored/@y));curvature=ksum[Flatten[x]^2]/m;
 safe=If[stored[curvature]==0,Null,finite[1/curvature]];
 <|"gradient"->gradient,"next"->next,"loss"->dot[residual,residual]/(2 m),"nextLoss"->dot[new,new]/(2 m),
 "safeMaxRate"->safe,"safeStep"->(safe===Null||TrueQ[stored[eta]<=stored[safe]])|>],invalid];
End[];EndPackage[];
