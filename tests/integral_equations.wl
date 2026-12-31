Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","IntegralEquations.wl"}]];
rows=StringSplit[#,"|"]& /@ Flatten[Import[#,"Lines"]& /@ Sort[FileNames["integral-equations-*.tsv",FileNameJoin[{DirectoryName[$InputFileName],"fixtures"}]]]];
num[s_String]:=If[StringMatchQ[s,RegularExpression["[+-]?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?"]],
 Module[{parts=StringSplit[ToLowerCase[s],"e"],mant,sgn=1,dec,digits,ex,v},mant=First[parts];ex=If[Length[parts]==2,ToExpression[Last[parts]],0];If[StringStartsQ[mant,"-"],sgn=-1;mant=StringDrop[mant,1]];If[StringStartsQ[mant,"+"],mant=StringDrop[mant,1]];dec=StringSplit[mant,"."];digits=StringJoin[dec];v=sgn FromDigits[digits] 10^(ex-If[Length[dec]==2,StringLength[Last[dec]],0]);N[v,MachinePrecision]],$Failed];
vec[s_]:=num /@ StringSplit[s,","];
mat[s_]:=vec /@ StringSplit[s,";"];
near[a_,b_,s_,tol_:5 10^-10]:=ListQ[a]&&ListQ[b]&&Length[a]==Length[b]&&Max[Abs[(ieStored /@ a)-(ieStored /@ b)]]<=tol Max[s,10^-300];
rowTest[q_]:=Module[{causal=q[[1]]==="V",tt=num[q[[2]]],lam=num[q[[3]]],K=mat[q[[4]]],f=vec[q[[5]]],u=vec[q[[6]]],c=vec[q[[7]]],qc=vec[q[[8]]],diag=vec[q[[9]]],z},z=If[causal,volterraTrapezoid[K,f,tt,lam],fredholmTrapezoid[K,f,tt,lam]];If[!AssociationQ[z]||!TrueQ[z["resolved"]],Return[False]];
 near[z["values"],u,ieNorm[u]]&&near[z["correction"],c,ieNorm[c]]&&near[{z["contractionQ"]},{qc[[1]]},Abs[ieStored[qc[[1]]]]]&&near[Table[z["matrix"][[i,i]],{i,Length[f]}],diag,ieNorm[diag]]&&ieStored[z["conditionMetric"]]>=ieStored[qc[[2]]](1-10^-8)&&ieStored[z["backwardResidual"]]<=64 Length[f]2^-52&&((z["contractiveErrorIndicator"]=!=Null)===(ieStored[qc[[1]]]<1-64 Length[f]2^-52))];
tests=Join[{VerificationTest[Length[rows],74]},Table[VerificationTest[rowTest[rows[[i]]],True,TestID->"fixture-"<>ToString[i]],{i,Length[rows]}],{
 VerificationTest[Module[{f={1.*^99,1.*^-100,-1.*^99,0.},z},z=fredholmTrapezoid[ConstantArray[1,{4,4}],f,1,0];z["values"]===f&&z["residualInfinity"]===0.],True],
 VerificationTest[Module[{f={1.*^99,1.*^-100,-1.*^99,0.},z},z=volterraTrapezoid[Table[ConstantArray[1,i],{i,4}],f,1,0];z["values"]===f&&z["residualInfinity"]===0.],True],
 VerificationTest[Module[{z=fredholmTrapezoid[ConstantArray[1.*^-100,{5,5}],ConstantArray[1.*^100,5],1,1.*^-100]},z["resolved"]&&z["weakIterations"]==3&&!z["correctionVisible"]&&near[z["correction"],ConstantArray[1.*^-100,5],1.*^-100,2 10^-15]],True],
 VerificationTest[Module[{k=ConstantArray[0,{3,3}]},k[[1,1]]=2^-30;fredholmTrapezoid[k,{1,1,1}]["weakIterations"]],3],
 VerificationTest[Module[{k=ConstantArray[0,{3,3}]},k[[1,1]]=2^-30+2^-82;fredholmTrapezoid[k,{1,1,1}]["weakIterations"]],0],
 VerificationTest[Module[{k=ConstantArray[0,{3,3}],z},k[[1,1]]=2^-30;k[[1,2]]=1.*^-100;z=fredholmTrapezoid[k,{1,1,1}];AssociationQ[z]&&!z["resolved"]],True],
 VerificationTest[fredholmTrapezoid[ConstantArray[1,{5,5}],ConstantArray[1,5],1,1]["resolved"],False],
 VerificationTest[Module[{k=Table[ConstantArray[0,i],{i,5}]},k[[3,3]]=8;volterraTrapezoid[k,ConstantArray[1,5]]["resolved"]],False],
 VerificationTest[fredholmTrapezoid[ConstantArray[1,{3,3}],{1,1,1},1,1.*^-101],$Failed]
}];
report=TestReport[tests];Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
