Get["wolfram/DeltaScattering.wl"];
parseInt[s_] := If[StringMatchQ[s,RegularExpression["-?[0-9]+"]],ToExpression[s],$Failed];
parseArray[s_] := parseInt /@ StringSplit[s,","];
fixturePass[line_] := Module[{p=StringSplit[line,"|"],r,t,m,ps,pole,got},
 r=parseArray[p[[4]]];t=parseArray[p[[5]]];m=Partition[Partition[parseArray[p[[6]]],3],2];ps=StringSplit[p[[11]],";"];
 pole=If[p[[11]]==="none",Null,<|"poleImag"->parseArray[ps[[1]]],"bound"->(Length[ps]==3),
 "boundEnergy"->If[Length[ps]==3,parseArray[ps[[2]]],Null],"boundNormSquared"->If[Length[ps]==3,parseArray[ps[[3]]],Null]|>];
 got=DeltaScattering@@(parseInt /@ p[[1;;3]]);
 TrueQ[got===<|"reflection"->r,"transmission"->t,"scattering"->{{r,t},{t,r}},"transfer"->m,
 "flux"->parseArray[p[[7]]],"greenFree"->parseArray[p[[8]]],"greenOrigin"->parseArray[p[[9]]],
 "greenCorrection"->parseArray[p[[10]]],"pole"->pole|> && DeltaPole[parseInt[p[[2]]],parseInt[p[[3]]]]===pole]];
lines=Import["tests/fixtures/delta-scattering.txt","Lines"];
report=TestReport[{
 VerificationTest[Length[lines],138],
 VerificationTest[AllTrue[lines,fixturePass],True],
 VerificationTest[DeltaScattering[0,1,1],$Failed],
 VerificationTest[DeltaScattering[1,0,0],$Failed],
 VerificationTest[DeltaScattering[1.,1,1],$Failed],
 VerificationTest[DeltaScattering[10001,1,1],$Failed],
 VerificationTest[DeltaPole[0,1],Null],
 VerificationTest[DeltaScattering[1,0,1]["greenCorrection"],{0,0,8}]
}];
Print[report]; Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
