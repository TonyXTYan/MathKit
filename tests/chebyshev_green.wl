Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","ChebyshevGreen.wl"}]];
rows=Flatten[(Select[Import[#,"Lines"],!StringStartsQ[#,"#"]&]& /@ Sort[FileNames["chebyshev-green-*.tsv",FileNameJoin[{DirectoryName[$InputFileName],"fixtures"}]]]),1];
rows=StringSplit[#,"\t"]& /@ rows;
num[s_String]:=If[StringMatchQ[s,RegularExpression["[+-]?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?"]],
 Module[{parts=StringSplit[ToLowerCase[s],"e"],mant,sgn=1,dec,digits,ex,v},mant=First[parts];ex=If[Length[parts]==2,ToExpression[Last[parts]],0];
 If[StringStartsQ[mant,"-"],sgn=-1;mant=StringDrop[mant,1]];If[StringStartsQ[mant,"+"],mant=StringDrop[mant,1]];
 dec=StringSplit[mant,"."];digits=StringJoin[dec];v=sgn FromDigits[digits] 10^(ex-If[Length[dec]==2,StringLength[Last[dec]],0]);If[Abs[v]<2^-1075,0.,N[v,MachinePrecision]]],$Failed];
integer[s_String]:=If[StringMatchQ[s,RegularExpression["[0-9]+"]],FromDigits[s],$Failed];
vec[s_]:=num /@ StringSplit[s,","];
mat[s_]:=vec /@ StringSplit[s,";"];
normscale[v_]:=Module[{q=Max[Abs[cgStored[#]]& /@ v]},If[q==0,1,q]];
near[x_,y_,s_:1,t_:2/10^10]:=NumberQ[x]&&NumberQ[y]&&Abs[cgStored[x]/cgStored[s]-cgStored[y]/cgStored[s]]<=cgStored[t] Max[1,Abs[cgStored[y]/cgStored[s]]];
relative[x_,y_]:=NumberQ[x]&&NumberQ[y]&&If[cgStored[y]==0,cgStored[x]==0,Abs[cgStored[x]-cgStored[y]]<=Max[8 2^-1074,2/10^11 Abs[cgStored[y]]]];
cmp[a_,b_,s_,t_]:=ListQ[a]&&ListQ[b]&&Length[a]==Length[b]&&And@@MapThread[near[#1,#2,s,t]&,{a,b}];
rowTest[z_]:=Module[{t=First[z],a=Rest[z],g,r,q,n,k,l,u,layer},
 Switch[t,
 "M",g=chebyshevLobatto[integer[a[[1]]]];AssociationQ[g]&&cmp[g["nodes"],vec[a[[2]]],1,2/10^15]&&And@@MapThread[cmp[#1,#2,1,2/10^11]&,{g["D"],mat[a[[3]]]}]&&And@@MapThread[cmp[#1,#2,1,2/10^11]&,{g["D2"],mat[a[[4]]]}],
 "D",r=chebyshevDifferentiate[vec[a[[3]]],integer[a[[2]]]];q=vec[a[[4]]];AssociationQ[r]&&cmp[r["derivative"],q,normscale[q],2/10^9],
 "B",n=integer[a[[1]]];k=num[a[[2]]];l=num[a[[3]]];u=num[a[[4]]];r=chebyshevDirichletBvp[vec[a[[5]]],l,u,k];q=vec[a[[6]]];If[!AssociationQ[r]||!r["resolved"],Return[False]];
 layer=If[cgStored[k]==0,Null,Count[r["nodes"][[2;;n]],_?(1+cgStored[#]<=1/cgStored[k]&)]];
 cmp[r["values"],q,normscale[q],2/10^9]&&First[r["values"]]===l&&Last[r["values"]]===u&&cgStored[r["conditionEstimate"]]>=1-10^-12&&cgStored[r["conditionIndicator"]]<=10^-3&&cgStored[r["backwardResidual"]]<=64(n+1)2^-52&&cgStored[r["equationResidual"]]<=10^-7&&cgStored[r["correctionVisibility"]]<=10^-6&&cgStored[r["boundaryLiftVisibility"]]<=10^-6&&cgStored[r["parentBackwardError"]]<=64(n-1)2^-52&&r["boundaryLayerNodes"]===layer&&r["boundaryLayerWarning"]===(cgStored[k]>1&&layer<4),
 "G",relative[dirichletGreen@@(num /@ a[[1;;3]]),num[a[[4]]]],
 "J",r=greenDerivativeJump@@(num /@ a[[1;;2]]);q=vec[a[[3]]];AssociationQ[r]&&relative[r["leftDerivative"],q[[1]]]&&relative[r["rightDerivative"],q[[2]]]&&near[r["jump"],-1,1,2/10^15],
 "L",relative[dirichletHomogeneousLift@@(num /@ a[[1;;4]]),num[a[[5]]]],
 _,False]];
tests=Join[{VerificationTest[Length[rows],282]},Table[VerificationTest[rowTest[rows[[i]]],True,TestID->"fixture-"<>ToString[i]],{i,Length[rows]}],{
 VerificationTest[Module[{r=chebyshevDirichletBvp[{0,0,0},1,1,64]},r["resolved"]&&r["boundaryLayerWarning"]&&cgStored[r["equationResidual"]]<10^-12&&cgStored[r["values"][[2]]]>10^-4],True],
 VerificationTest[relative[dirichletHomogeneousLift[0,1,1,64],3.207621781097276*^-28],True],
 VerificationTest[Module[{r=chebyshevDirichletBvp[ConstantArray[0,65],1,1,64]},r["resolved"]&&Abs[cgStored[r["values"][[33]]]-cgStored[dirichletHomogeneousLift[0,1,1,64]]]<10^-10],True],
 VerificationTest[cmp[chebyshevDifferentiate[{10^16,10^16+2,10^16+4},1]["derivative"],{2,2,2},1,10^-14],True],
 VerificationTest[cmp[chebyshevDifferentiate[{10^16,10^16+2,10^16+4},2]["derivative"],{0,0,0},1,10^-14],True],
 VerificationTest[relative[dirichletHomogeneousLift[1.*^-20,-1.*^100,1.*^100,1],8.509181282393215*^79],True],
 VerificationTest[relative[dirichletHomogeneousLift[1.*^-300,-1.*^100,1.*^100,2^-200],1.*^-200],True],
 VerificationTest[relative[dirichletHomogeneousLift[-1+2^-52,0,1,64],7.31065873834045*^-70],True],
 VerificationTest[dirichletHomogeneousLift[.8071355071014369,1.*^100,-1.3538931752919413*^55,64],$Failed],
 VerificationTest[chebyshevDirichletBvp[{0,1,0},1.*^100,1.*^100,0]["resolved"],False],
 VerificationTest[chebyshevDirichletBvp[ConstantArray[0,5],10^16,10^16+2,0]["resolved"],False],
 VerificationTest[chebyshevDirichletBvp[{0,0,0},-1.*^100,1.*^100,0]["values"],{-1.*^100,0.,1.*^100}],
 VerificationTest[chebyshevLobatto[1],$Failed],VerificationTest[chebyshevLobatto[65],$Failed],
 VerificationTest[chebyshevDifferentiate[{1,2,3},3],$Failed],VerificationTest[chebyshevDirichletBvp[{0,0,0},0,0,65],$Failed],
 VerificationTest[chebyshevDirichletBvp[{0,1.*^-101,0},0,0,0],$Failed],VerificationTest[dirichletGreen[1.0001,0,1],$Failed],
 VerificationTest[dirichletGreen[0,0,2^-201],$Failed],VerificationTest[greenDerivativeJump[1,1],$Failed]
 }];
report=TestReport[tests];Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
