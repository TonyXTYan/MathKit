Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","OuSde.wl"}]];
rows=Flatten[Table[Select[Import[FileNameJoin[{DirectoryName[$InputFileName],"ou-reference-fixtures-"<>ToString[i]<>".tsv"}],"Lines"],!StringStartsQ[#,"#"]&],{i,5}]];
rows=StringSplit[#,"\t"]& /@ rows;
num[s_String]:=If[s==="null",Null,If[StringMatchQ[s,RegularExpression["[+-]?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?"]],ToExpression[StringReplace[s,{"e"->"*^","E"->"*^"}]],$Failed]];
vec[s_String]:=num /@ StringSplit[s,","];
stored[x_]:=If[MachineNumberQ[x],SetPrecision[x,Infinity],x];
near[a_,b_,rel_:False]:=If[b===Null,a===Null,NumberQ[a]&&NumberQ[b]&&TrueQ[Abs[stored[a]-stored[b]]<=2/10^11 Max[If[rel,10^-300,1],Abs[stored[b]]]]];
cmp[a_,b_,rel_:False]:=ListQ[a]&&ListQ[b]&&Length[a]==Length[b]&&And@@MapThread[near[#1,#2,rel]&,{a,b}];
co[a_]:=Lookup[a,{"h","decay","relaxation","c","v","s","integralVariance","covariance","conditionalVariance"}];
fb[r_]:={r["fine"]["increments"],r["fine"]["path"],{r["fine"]["quadraticVariation"]},r["coarse"]["increments"],r["coarse"]["path"],{r["coarse"]["quadraticVariation"]}};
fp[r_]:=Join[fb[r["brownian"]],{r["fine"]["integrals"],r["fine"]["exact"],r["fine"]["euler"],r["coarse"]["integrals"],r["coarse"]["exact"],r["coarse"]["euler"]}];
allrefs[a_,b_]:=Length[a]==Length[b]&&And@@MapThread[cmp,{a,vec /@ b}];
rowTest[a_]:=Module[{t=First[a],v=Rest[a],r,e,keys},
 Switch[t,
 "C",r=MathKit`OuSde`OuCoefficients@@(num /@ v[[1;;2]]);AssociationQ[r]&&cmp[co[r],vec[v[[3]]],True],
 "M",r=MathKit`OuSde`OuMoments@@(num /@ v[[1;;5]]);AssociationQ[r]&&near[r["mean"],num[v[[6]]]]&&near[r["variance"],num[v[[7]]],True],
 "S",r=MathKit`OuSde`OuCoupledStep@@(num /@ v[[1;;7]]);e=vec[v[[8]]];AssociationQ[r]&&near[r["dw"],e[[1]],True]&&near[r["integral"],e[[2]],True]&&near[r["exact"],e[[3]],0<Abs[e[[3]]]<10^-6]&&near[r["euler"],e[[4]]],
 "B",r=MathKit`OuSde`BrownianTrace[vec[v[[1]]],num[v[[2]]],num[v[[3]]]];AssociationQ[r]&&allrefs[fb[r],v[[4;;]]],
 "R",r=MathKit`OuSde`SeededBrownian@@(num /@ v[[1;;4]]);AssociationQ[r]&&r["seed"]===num[v[[5]]]&&cmp[r["normals"],vec[v[[6]]]]&&allrefs[fb[r],v[[7;;]]],
 "P",r=MathKit`OuSde`CoupledOuPath@@Join[num /@ v[[1;;5]],{vec[v[[7]]],vec[v[[8]]],num[v[[6]]]}];AssociationQ[r]&&allrefs[fp[r],v[[9;;]]],
 "T",r=MathKit`OuSde`SeededOuPath@@(num /@ v[[1;;8]]);AssociationQ[r]&&r["seed"]===num[v[[9]]]&&cmp[r["normals"],vec[v[[10]]]]&&cmp[r["bridges"],vec[v[[11]]]]&&allrefs[fp[r],v[[12;;]]],
 "E",r=MathKit`OuSde`OuEnsemble@@Join[num /@ v[[1;;7]],{vec[v[[8]]],num[v[[9]]]}];e=vec[v[[12]]];keys={"block","dt","strongRmse","meanError","weakSe","rmseSe"};
 AssociationQ[r]&&r["seed"]===num[v[[10]]]&&cmp[Lookup[r,{"exactMean","exactVariance","sampleMean","sampleVariance","sampleMeanSe"}],vec[v[[11]]]]&&
 And@@Flatten[Table[If[i==6&&e[[6(j-1)+i]]===Null&&r["levels"][[j]]["strongRmse"]<2*^-13&&r["levels"][[j]][keys[[i]]]=!=Null,TrueQ[r["levels"][[j]][keys[[i]]]<2*^-13],near[r["levels"][[j]][keys[[i]]],e[[6(j-1)+i]]]],{j,Length[r["levels"]]},{i,6}]],
 "G",r=MathKit`OuSde`GbmDriftConversion[num[v[[1]]],num[v[[2]]],v[[3]]];AssociationQ[r]&&cmp[Lookup[r,{"itoDrift","stratonovichDrift","correction"}],vec[v[[4]]],True],
 _,False]];
tests=Join[Table[VerificationTest[rowTest[rows[[i]]],True,TestID->"fixture-"<>ToString[i]],{i,Length[rows]}],{
 VerificationTest[MathKit`OuSde`OuCoefficients[-1,1],$Failed],
 VerificationTest[MathKit`OuSde`OuCoefficients[64,2],$Failed],
 VerificationTest[MathKit`OuSde`OuCoefficients[1,2^-21],$Failed],
 VerificationTest[MathKit`OuSde`BrownianTrace[{1,2,3},1,2],$Failed],
 VerificationTest[MathKit`OuSde`CoupledOuPath[0,1,0,1,.1,{1},{1,2},1],$Failed],
 VerificationTest[MathKit`OuSde`OuEnsemble[0,1,0,1,.01,42,64,{1},512],$Failed],
 VerificationTest[MathKit`OuSde`OuEnsemble[0,1,0,1,.01,42,4,{1,1},1],$Failed],
 VerificationTest[MathKit`OuSde`OuCoefficients[2^-40,2^-20]["s"]>0,True],
 VerificationTest[MathKit`OuSde`OuEnsemble[2,0,3,0,0,42,4,{1,4},2]["sampleVariance"],0.],
 VerificationTest[MathKit`OuSde`OuEnsemble[.1,0,0,0,0,42,1,{1},3]["sampleMean"],.1],
 VerificationTest[MathKit`OuSde`GbmDriftConversion[1,1,"bad"],$Failed]
 }];
report=TestReport[tests];Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
