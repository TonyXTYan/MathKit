Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","Digits.wl"}]];
root=FileNameJoin[{DirectoryName[$InputFileName],".."}];
models=Association@Table[k->MathKit`Digits`ParseDigitModel[Import[FileNameJoin[{root,"data","digits",k<>".tsv"}],"Text"]],{k,{"mlp","linear"}}];
rows=Flatten[Table[Select[Import[FileNameJoin[{DirectoryName[$InputFileName],"digit-depth-fixtures-"<>ToString[i]<>".tsv"}],"Lines"],!StringStartsQ[#,"#"]&],{i,4}]];
rows=StringSplit[#,"\t"]& /@ rows;
num[s_String]:=If[StringMatchQ[s,RegularExpression["[+-]?[0-9]+(\\.[0-9]+)?([eE][+-]?[0-9]+)?"]],ToExpression[StringReplace[s,{"e"->"*^","E"->"*^"}]],$Failed];
vec[s_String]:=num /@ StringSplit[s,","];
stored[x_]:=If[MachineNumberQ[x],SetPrecision[x,Infinity],x];
near[a_,b_,tiny_:False]:=NumberQ[a]&&NumberQ[b]&&TrueQ[Abs[stored[a]-stored[b]]<=Max[If[tiny,5/10^323,2/10^12],Abs[stored[b]]/10^10]];
cmp[a_,b_,tiny_:False]:=ListQ[a]&&ListQ[b]&&Length[a]==Length[b]&&And@@MapThread[near[#1,#2,tiny]&,{a,b}];
unpack[d_,v_]:=Module[{out={},j=1,w,b},Do[w={};b={};Do[AppendTo[b,v[[j]]];AppendTo[w,v[[j+1;;j+d[[i]]]]];j+=1+d[[i]],{d[[i+1]]}];AppendTo[out,<|"weights"->w,"bias"->b|>],{i,Length[d]-1}];out];
flat[m_]:=Flatten[Table[MapThread[Prepend[#1,#2]&,{l["weights"],l["bias"]}],{l,m}]];
rowTest[a_]:=Module[{t=First[a],v=Rest[a],f,g,m,x,y,ov,tiny},
 If[t==="F",ov=If[v[[3]]==="-",Null,vec[v[[3]]]];f=MathKit`Digits`DigitForward[models[v[[1]]],vec[v[[2]]],ov];AssociationQ[f]&&
 And@@Table[cmp[Flatten[Lookup[f["layers"],{"preActivation","activation","usedActivation"}[[i]]]],vec[v[[i+3]]]],{i,3}]&&
 cmp[f["logits"],vec[v[[7]]]]&&cmp[f["probabilities"],vec[v[[8]]],True]&&cmp[f["logProbabilities"],vec[v[[9]]]]&&f["prediction"]===num[v[[10]]],
 m=unpack[vec[v[[1]]],vec[v[[2]]]];x=vec /@ StringSplit[v[[3]],";"];y=vec[v[[4]]];g=MathKit`Digits`DigitBatchGradient[m,x,y];tiny=0<num[v[[6]]]<10^-15;AssociationQ[g]&&cmp[flat[g["gradients"]],vec[v[[5]]],tiny]&&near[g["meanLoss"],num[v[[6]]],tiny]&&g["correct"]===num[v[[7]]]&&g["kinks"]===num[v[[8]]]&&g["count"]===Length[x]]];
m=models["mlp"];e=MathKit`Digits`DigitEditorCreate[m];e1=MathKit`Digits`DigitEdit[e,0,19,63,2.];e2=MathKit`Digits`DigitEdit[e1,1,9,Null,-2.];e3=MathKit`Digits`DigitResetLayer[e2,0];
tests=Join[Table[VerificationTest[rowTest[rows[[i]]],True,TestID->"fixture-"<>ToString[i]],{i,Length[rows]}],{
 VerificationTest[e["current"]===m,True],
 VerificationTest[e3["current"][[1]]===m[[1]],True],
 VerificationTest[MathKit`Digits`DigitUndo[e3]["current"]===e2["current"],True],
 VerificationTest[MathKit`Digits`DigitRedo[MathKit`Digits`DigitUndo[e3]]["current"]===e3["current"],True],
 VerificationTest[MathKit`Digits`DigitResetAll[e3]["current"]===m,True],
 VerificationTest[MathKit`Digits`DigitEdit[e,0,0,0,21],$Failed],
 VerificationTest[MathKit`Digits`DigitForward[m,ConstantArray[1.,64],{20,0}],$Failed],
 VerificationTest[MathKit`Digits`NormalizeDigitPixels[ConstantArray[16,64]],ConstantArray[1.,64]],
 VerificationTest[MathKit`Digits`DigitModel[{}],$Failed],
 VerificationTest[MathKit`Digits`ParseDigitModel["2\t2\n0.000000000000\tbad"],$Failed]
 }];
report=TestReport[tests];Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
