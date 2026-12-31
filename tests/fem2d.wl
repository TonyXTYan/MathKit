Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","Fem2D.wl"}]];
rows=StringSplit[#,"|"]& /@ Flatten[Import[#,"Lines"]& /@ Sort[FileNames["fem2d-*.tsv",FileNameJoin[{DirectoryName[$InputFileName],"fixtures"}]]]];
num[s_String]:=If[StringMatchQ[s,RegularExpression["[+-]?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?"]],
 Module[{parts=StringSplit[ToLowerCase[s],"e"],mant,sgn=1,dec,digits,ex,v},mant=First[parts];ex=If[Length[parts]==2,ToExpression[Last[parts]],0];
 If[StringStartsQ[mant,"-"],sgn=-1;mant=StringDrop[mant,1]];If[StringStartsQ[mant,"+"],mant=StringDrop[mant,1]];
 dec=StringSplit[mant,"."];digits=StringJoin[dec];v=sgn FromDigits[digits] 10^(ex-If[Length[dec]==2,StringLength[Last[dec]],0]);N[v,MachinePrecision]],$Failed];
vec[s_]:=num /@ StringSplit[s,","];
near[a_,b_,s_]:=ListQ[a]&&ListQ[b]&&Length[a]==Length[b]&&Max[Abs[(f2Stored /@ a)-(f2Stored /@ b)]]<=5 10^-10 Max[s,10^-200];
rowTest[q_]:=Module[{nx,ny,lx,ly,d,t,src,bc,b,u,w,r,diag,k0,b0,en,z},
 {nx,ny,d}=FromDigits /@ q[[{1,2,5}]];{lx,ly}=num /@ q[[3;;4]];{t,src,bc,b,u,w,r,diag,k0,b0,en}=vec /@ q[[6;;16]];
 z=fem2dSolve[nx,ny,lx,ly,t,src,bc,d];If[!AssociationQ[z]||!TrueQ[z["resolved"]],Return[False]];
 near[z["load"],b,f2Norm[b]]&&near[z["values"],u,f2Norm[u]]&&near[z["correction"],w,f2Norm[w]]&&near[z["residual"],r,Max[f2Norm[r],f2Norm[b],f2Norm[u]]]&&near[Diagonal[z["K"]],diag,f2Norm[diag]]&&near[Flatten[z["localElements"][[1]]["stiffness"]],k0,f2Norm[k0]]&&near[z["localLoad"][[1]],b0,Max[f2Norm[b0],f2Norm[b]]]&&near[Lookup[z,{"energy","elasticEnergy","externalWork","variationEnergy","work"}],en,f2Norm[en]]&&z["energyGapPrediction"]===z["variationEnergy"]];
tests=Join[{VerificationTest[Length[rows],72]},Table[VerificationTest[rowTest[rows[[i]]],True,TestID->"fixture-"<>ToString[i]],{i,Length[rows]}],{
 VerificationTest[Module[{z=fem2dSolve[2,2,1,1,{1,0,1},{-8,8,-8,0,0,0,0,0,0},{1.*^100,0,0}]},z["energy"]===0.&&z["externalWork"]===0.&&z["energyGapPrediction"]===0.],True],
 VerificationTest[Module[{z=fem2dSolve[2,3,1,2,{1,0,1},ConstantArray[0,12],{1.*^99,0,0}]},z["values"]===ConstantArray[1.*^99,12]&&z["energy"]===0.],True],
 VerificationTest[fem2dAssemble[2,2,1,1,{1,1,1},ConstantArray[1,9]],$Failed],
 VerificationTest[fem2dAssemble[11,2,1,1,{1,0,1},{}],$Failed],
 VerificationTest[fem2dSolve[2,2,1,1,{1,0,1},ConstantArray[1,9],{1.*^100,0,0}]["resolved"],False]
}];
report=TestReport[tests];Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
