Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","ComplexSchmidt.wl"}]];
(* Fixture parser accepts only numeric literals from committed deterministic oracle. *)
num[x_String]:=If[StringMatchQ[x,RegularExpression["[-+]?[0-9]+(\\.[0-9]+)?([eE][-+]?[0-9]+)?"]],ToExpression[StringReplace[x,{"e"->"*^","E"->"*^"}]],$Failed];
vec[x_]:=num/@StringSplit[x,","];
close[a_,b_]:=Length[a]==Length[b]&&And@@MapThread[Abs[#1-#2]<=5 10^-12 Max[1,Abs[#2]]&,{a,b}];
lines=Flatten[Table[Import[FileNameJoin[{DirectoryName[$InputFileName],"linear-algebra","complex-schmidt-fixtures-"<>ToString[k]<>".txt"}],"Lines"],{k,3}]];
tests=Table[Module[{f=StringSplit[line,"|"],n,a,x},
 n=num[f[[1]]];a=Partition[Partition[vec[f[[2]]],2],n];x=ComplexSchmidt[a];
 VerificationTest[{
 Flatten[x["gramA"]],Flatten[x["gramB"]],x["normSquared"],x["determinantNumerator"],x["minorSquareSum"],x["discriminant"],x["rank"],x["repeatedSpectrum"],x["purity"],
 close[x["probabilities"],vec[f[[11]]]],close[{x["entropyNats"]},{num[f[[12]]]}],
 close[Flatten[x["left"]],vec[f[[13]]]],close[Flatten[x["right"][[1]]],vec[f[[14]]]],
 If[f[[15]]=="-",x["right"][[2]]===Null,close[Flatten[x["right"][[2]]],vec[f[[15]]]]],
 close[Flatten[x["rankOne"]],vec[f[[16]]]],close[Flatten[x["reconstructed"]],N[vec[f[[2]]]/Sqrt[num[f[[5]]]]]],x["certificateValid"]&&x["fullResidualSquared"]<=10^-24},
 {vec[f[[3]]],vec[f[[4]]],num[f[[5]]],num[f[[6]]],num[f[[6]]],num[f[[7]]],num[f[[8]]],f[[9]]=="1",f[[10]],True,True,True,True,True,True,True,True}]],{line,lines}];
report=TestReport[Join[tests,{VerificationTest[ComplexSchmidt[{{{0,0}},{{0,0}}}],$Failed],
 VerificationTest[ComplexSchmidt[{{{17,0}},{{1,0}}}],$Failed],VerificationTest[ComplexSchmidt[{{{1.,0}},{{1,0}}}],$Failed]}]];
Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
