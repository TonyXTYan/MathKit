Get[FileNameJoin[{DirectoryName[$InputFileName],"..","wolfram","IntegralHomologySmith.wl"}]];
ints[s_]:=If[s=="-",{},Map[If[StringMatchQ[#,RegularExpression["-?[0-9]+"]],If[StringStartsQ[#,"-"],-FromDigits[StringDrop[#,1]],FromDigits[#]],Abort[]]&,StringSplit[s,","]]];
num[s_]:=First[ints[s]];
check[line_]:=Module[{f=StringSplit[line,"|"],v},
 Switch[f[[1]],"s",v=SmithNormalFormBounded[num[f[[2]]],num[f[[3]]],ints[f[[4]]]];AssociationQ[v]&&v["diagonal"]===ints[f[[5]]]&&v["certificateValid"]===True,
 "x",FailureQ[SmithNormalFormBounded[num[f[[2]]],num[f[[3]]],ints[f[[4]]]]],
 "h",v=IntegralChainHomology[num[f[[2]]],num[f[[3]]],num[f[[4]]],ints[f[[5]]],ints[f[[6]]]];AssociationQ[v]&&{v["rankLower"],v["rankUpper"],v["freeRank"]}===(num/@f[[7;;9]])&&v["torsion"]===ints[f[[10]]]&&v["certificateValid"]===True,_,False]];
rows=StringSplit[Import[FileNameJoin[{DirectoryName[$InputFileName],"fixtures","integral-homology-smith.tsv"}],"Text"],"\n"];
report=TestReport[Join[Map[VerificationTest[check[#],True]&,rows],{
 VerificationTest[SmithNormalFormBounded[2,2,{2,0,0,3}]["diagonal"],{1,6}],
 VerificationTest[IntegralChainHomology[0,1,1,{}, {2}]["torsion"],{2}],
 VerificationTest[IntegralChainHomology[0,3,0,{}, {}]["freeRank"],3],
 VerificationTest[FailureQ[IntegralChainHomology[1,1,1,{1},{1}]],True]
}]];
Print[report];Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
