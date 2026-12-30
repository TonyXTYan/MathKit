Get["wolfram/Integrable.wl"];
parseInt[s_] := If[StringMatchQ[s,RegularExpression["-?[0-9]+"]],ToExpression[s],$Failed];
parseArray[s_] := parseInt /@ StringSplit[s,","];
keys={"u","ux","uxx","uxxx","ut","nonlinear","residual","speed","mass","l2","hamiltonian"};
fixturePass[line_] := Module[{p=StringSplit[line,"|"],a,b,s,n,g},
 If[p[[1]]==="toda",
 a=parseArray[p[[2]]];b=parseArray[p[[3]]];s=parseInt[p[[4]]];n=Length[b];g=TodaLax[a,b,s];
 TrueQ[g===<|"L"->Partition[parseArray[p[[5]]],n],"B"->Partition[parseArray[p[[6]]],n],
 "Ldot"->Partition[parseArray[p[[7]]],n],"aDot"->parseArray[p[[8]]],"bDot"->parseArray[p[[9]]],
 "scale"->s,"derivativeScale"->s^2,"moments"->Partition[parseArray[p[[10]]],5],"determinant"->parseArray[p[[11]]]|>],
 TrueQ[(KdvSoliton@@(parseInt /@ p[[2;;4]]))===AssociationThread[keys,Partition[parseArray[p[[5]]],2]]]]];
lines=Import["tests/fixtures/integrable.txt","Lines"];
report=TestReport[{
 VerificationTest[Length[lines],125],
 VerificationTest[AllTrue[lines,fixturePass],True],
 VerificationTest[TodaLax[{}, {0},1],$Failed],
 VerificationTest[TodaLax[{101},{0,0},1],$Failed],
 VerificationTest[TodaLax[{0},{0,0},0],$Failed],
 VerificationTest[KdvSoliton[1,2,1],$Failed],
 VerificationTest[KdvSoliton[1,0,0],$Failed],
 VerificationTest[KdvSoliton[1,1,1]["u"],{0,1}],
 VerificationTest[TodaLax[{0},{0,1},1]["determinant"],{0,1,0,1}]
}];
Print[report]; Exit[If[TrueQ[report["ReportSucceeded"]],0,1]];
