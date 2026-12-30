Get["wolfram/FiniteRadon.wl"];
parseInt[s_] := If[StringMatchQ[s,RegularExpression["-?[0-9]+"]],ToExpression[s],$Failed];
parseArray[s_] := parseInt /@ StringSplit[s,","];
parseReal[s_] := If[StringMatchQ[s,RegularExpression["[+-]?[0-9]+(?:\\.[0-9]*)?(?:[eE][+-]?[0-9]+)?"]],ToExpression[StringReplace[s,{"e"->"*^","E"->"*^"}]],$Failed];
fixturePass[line_] := Module[{q=StringSplit[line,"|"],p,d,g,c},
 p=parseInt[q[[2]]];
 Switch[q[[1]],
 "fa",d=parseArray[q[[3]]];TrueQ[RadonForward[p,parseArray[q[[4]]],d]==Partition[parseArray[q[[6]]],p]&&RadonAdjoint[p,Partition[parseArray[q[[5]]],p],d]==parseArray[q[[7]]]],
 "slice",TrueQ[RadonSlice[p,parseArray[q[[3]]],parseInt[q[[4]]],parseInt[q[[5]]]]===<|"frequency"->parseArray[q[[6]]],"projectionBuckets"->parseArray[q[[7]]],"imageBuckets"->parseArray[q[[7]]]|>],
 "rec",TrueQ[RadonReconstruct[p,Partition[parseArray[q[[4]]],p],parseInt[q[[3]]]]===<|"numerators"->parseArray[q[[5]]],"denominator"->parseInt[q[[6]]],"normalResidual"->parseArray[q[[8]]],"backprojection"->parseArray[q[[7]]]|>],
 "disk",g=RadonDisk[p,parseInt[q[[3]]],parseInt[q[[4]]]];c=parseReal[q[[6]]];TrueQ[g["chordSquared"]==parseArray[q[[5]]]&&Abs[g["chord"]-c]<=2*^-14 Max[c,10^-300]],
 _,False]];
files=FileNames["finite-radon-*.txt","tests/fixtures"];lines=Flatten[Import[#,"Lines"]& /@ files];
report=TestReport[{
 VerificationTest[Length[lines],156],
 VerificationTest[AllTrue[lines,fixturePass],True],
 VerificationTest[RadonForward[4,{0},{0}],$Failed],
 VerificationTest[RadonForward[2,{0,0,0,0},{0,0}],$Failed],
 VerificationTest[RadonAdjoint[2,{{0,1000001}},{0}],$Failed],
 VerificationTest[RadonReconstruct[2,{{0,0}},0],$Failed],
 VerificationTest[RadonSlice[2,{0,0,0,0},0,2],$Failed],
 VerificationTest[RadonDisk[0,0,1],$Failed],
 VerificationTest[RadonDisk[9,-9,1]["chordSquared"],{0,1}]
}];
Print[report]; Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
