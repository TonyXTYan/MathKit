Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","NumericalGP.wl"}]];
rows=Flatten[(Select[Import[#,"Lines"],!StringStartsQ[#,"#"]&]& /@ Sort[FileNames["numerical-gp-*.tsv",FileNameJoin[{DirectoryName[$InputFileName],"fixtures"}]]]),1];
rows=StringSplit[#,"\t"]& /@ rows;
num[s_String]:=If[StringMatchQ[s,RegularExpression["[+-]?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?"]],
 Module[{parts=StringSplit[ToLowerCase[s],"e"],mant,sgn=1,dec,digits,ex,v},mant=First[parts];ex=If[Length[parts]==2,ToExpression[Last[parts]],0];
 If[StringStartsQ[mant,"-"],sgn=-1;mant=StringDrop[mant,1]];If[StringStartsQ[mant,"+"],mant=StringDrop[mant,1]];
 dec=StringSplit[mant,"."];digits=StringJoin[dec];v=sgn FromDigits[digits] 10^(ex-If[Length[dec]==2,StringLength[Last[dec]],0]);
 If[Abs[v]<2^-1075,0.,N[v,MachinePrecision]]],$Failed];
vec[s_]:=num /@ StringSplit[s,","];
mat[s_]:=vec /@ StringSplit[s,";"];
near[x_,y_,s_:1.,tol_:3.*^-8]:=NumberQ[x]&&NumberQ[y]&&Abs[gpStored[x]/gpStored[s]-gpStored[y]/gpStored[s]]<=gpStored[tol] Max[1,Abs[gpStored[y]/gpStored[s]]];
kn[x_,y_]:=If[gpStored[y]==0,gpStored[x]==0,Abs[gpStored[x]-gpStored[y]]<=Max[8 2^-1074,2/10^11 Abs[gpStored[y]]]];
cmp[a_,b_,s_,tol_]:=ListQ[a]&&ListQ[b]&&Length[a]==Length[b]&&And@@MapThread[near[#1,#2,s,tol]&,{a,b}];
rowTest[z_]:=Module[{t=First[z],a=Rest[z],kind,l,v,s,r,q,y,tol,train},kind=a[[1]];l=num[a[[2]]];v=num[a[[3]]];s=Sqrt[v];
 Switch[t,
 "K",r=covarianceKernel[mat[a[[4]]],mat[a[[5]]],kind,l,v];q=mat[a[[6]]];ListQ[r]&&Length[r]==Length[q]&&And@@MapThread[(Length[#1]==Length[#2]&&And@@MapThread[kn,{#1,#2}])&,{r,q}],
 "G",r=gaussianProcessCondition[mat[a[[5]]],vec[a[[6]]],mat[a[[7]]],kind,l,v,num[a[[4]]]];AssociationQ[r]&&!r["resolved"],
 "C",train=mat[a[[5]]];y=vec[a[[6]]];r=gaussianProcessCondition[train,y,mat[a[[7]]],kind,l,v,num[a[[4]]]];tol=Max[3.*^-8,2.*^-12 Max[Abs[y]]/s];q=mat[a[[9]]];AssociationQ[r]&&r["resolved"]&&cmp[r["mean"],vec[a[[8]]],s,tol]&&And@@MapThread[cmp[#1,#2,v,2.*^-10]&,{r["latentCovariance"],q}]&&
 And@@Table[If[gpStored[q[[i,i]]]>0,Abs[gpStored[r["latentVariance"][[i]]]/gpStored[q[[i,i]]]-1]<=2/10^5,gpStored[r["latentVariance"][[i]]]==0],{i,Length[q]}]&&cmp[r["observationVariance"],vec[a[[10]]],v,2.*^-10]&&near[r["logMarginalLikelihood"],num[a[[11]]],1.,2.*^-7]&&gpStored[r["minPivotRelative"]]>0&&Max[gpStored /@ Lookup[r,{"reconstructionResidual","solveResidual"}]]<=64 Length[train] 2^-52&&Max[gpStored /@ Lookup[r,{"conditionIndicator","meanSensitivity","likelihoodSensitivity","varianceSensitivity"}]]<=10^-3,
 "P",r=gaussianPriorDraw[mat[a[[4]]],kind,l,v,vec[a[[5]]]];AssociationQ[r]&&r["resolved"]&&cmp[r["draw"],vec[a[[6]]],s,3.*^-8],
 "S",r=gaussianPosteriorDraw[mat[a[[5]]],vec[a[[6]]],mat[a[[7]]],kind,l,v,num[a[[4]]],vec[a[[8]]]];AssociationQ[r]&&r["resolved"]&&cmp[r["draw"],vec[a[[9]]],s,3.*^-8],
 _,False]];
tests=Join[{VerificationTest[Length[rows],285]},Table[VerificationTest[rowTest[rows[[i]]],True,TestID->"fixture-"<>ToString[i]],{i,Length[rows]}],{
 VerificationTest[And@@Table[!gaussianProcessCondition[{{0},{0}},{y,-y},{{1}},"rbf",1,1,2^-40]["resolved"],{y,{1,10^6}}],True],
 VerificationTest[Module[{r=gaussianProcessCondition[{{0},{0}},{10^6,-10^6},{{1}},"rbf",1,1,1.*^-4]},r["resolved"]&&Abs[gpStored[First[r["mean"]]]]<10^-5],True],
 VerificationTest[kn[covarianceKernel[{{0}},{{40}},"rbf",1,1.*^100][[1,1]],3.667874584177687*^-248],True],
 VerificationTest[kn[covarianceKernel[{{0}},{{800}},"matern12",1,1.*^100][[1,1]],3.667874584177687*^-248],True],
 VerificationTest[gaussianProcessCondition[{{0}},{1},{{40}},"rbf",1,1.*^100,1.*^99]["resolved"],False],
 VerificationTest[gaussianPriorDraw[{{0},{0}},"rbf",1,1,{0,1}]["resolved"],False],
 VerificationTest[gaussianPosteriorDraw[{{0}},{1},{{0},{0}},"rbf",1,1,.1,{0,1}]["resolved"],False],
 VerificationTest[Lookup[gaussianProcessCondition[{{0}},{0},{{0}},"linear",1,1,1],{"mean","latentVariance","observationVariance"}],{{0.},{0.},{1.}}],
 VerificationTest[gaussianPriorDraw[{{0}},"linear",1,1,{0}]["resolved"],False],
 VerificationTest[covarianceKernel[{{0}},{{0,1}},"rbf",1,1],$Failed],
 VerificationTest[covarianceKernel[{{2^-201}},{{1}},"linear",1,1],$Failed],
 VerificationTest[gaussianProcessCondition[{{0}},{1},{{0}},"rbf",1,1,0],$Failed],
 VerificationTest[gaussianProcessCondition[{{0}},{1},{{0}},"rbf",1,1,2^-41],$Failed],
 VerificationTest[gaussianProcessCondition[{{0}},{2^-201},{{0}},"rbf",1,1,1],$Failed],
 VerificationTest[gaussianProcessCondition[{{True}},{1},{{0}},"rbf",1,1,1],$Failed],
 VerificationTest[gaussianPosteriorDraw[{{0},{0}},{1,-1},{{1}},"rbf",1,1,2^-40,{}],$Failed]
 }];
report=TestReport[tests];Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
